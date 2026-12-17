"""Comparing the analyses of one composed EGG plot, file by file (#110).

The panel is closed when the results open and asks the service for the
comparison only when the reader expands it.  It states the hypothesis of each
included file separately, names the fields on which those hypotheses differ,
and lists the compounds the files disagree about with every side shown and a
way back to the point on the plot.

No analysis is elected and no count spans two of them: the selection figures
belong to each file's own summary panel, never to the composition.
"""
import json

import flet as ft

from biomolexplorer.admet_comparison import COORDINATE, HYPOTHESIS, KINDS
from .localization import verbatim
from .processing import save_file

MUTED = '#64748B'
WARN = '#B45309'
UNKNOWN = 'não registrado'
MISSING_REPORT = ('Relatório de métodos indisponível para este arquivo: a hipótese que produziu '
                  'suas classes não pode ser declarada aqui.')
OVERLAP = ('Um composto pode divergir em coordenada e em classe ao mesmo tempo, então as contagens '
           'por tipo se sobrepõem e não são somadas.')
NO_GLOBAL = ('A composição não tem denominador único nem taxa de seleção: cada arquivo traz a sua, '
             'com a sua hipótese, no resumo correspondente.')
NEVER_RESOLVED = ('Registros discordantes permanecem separados no gráfico. Nenhum arquivo é eleito '
                  'vencedor e nenhuma divergência é resolvida automaticamente.')
KIND_LABELS = {COORDINATE: 'Coordenada (TPSA/WLOGP)', 'BBB': 'Classe BBB', 'HIA': 'Classe HIA'}
FIELD_LABELS = {'admet_profile': 'Perfil de triagem', 'admet_mode': 'Modo de saída',
                'prediction_backend': 'Origem das predições', 'bbb_target': 'Alvo BBB',
                'hia_target': 'Alvo HIA', 'rule_set': 'Conjunto de regras',
                'max_rule_violations': 'Violações permitidas', 'alert_policy': 'Política de alertas',
                'alert_catalogs': 'Catálogos de alertas'}


def note(text, color=MUTED, size=11):
    return ft.Text(text, size=size, color=color)


def heading(text, size=15):
    return ft.Text(text, size=size, weight=ft.FontWeight.W_600)


def shown(value):
    """One configuration value as text, with the unrecorded kept distinguishable."""
    if value is None:
        return UNKNOWN
    if isinstance(value, bool):
        return 'true' if value else 'false'
    if isinstance(value, (list, tuple)):
        return ', '.join(str(item) for item in value) if value else UNKNOWN
    return str(value)


def cell(value, data=True):
    """A data cell is kept as written; a label cell is translated like any label.

    File names, compound ids and coordinates are data and must survive a change
    of language untouched.  The class marks, the configuration values and the
    "not recorded" mark are this panel's own vocabulary, so they belong to the
    language the reader chose.
    """
    text = ft.Text(str(value))
    return ft.DataCell(verbatim(text) if data else text)


def table(columns, rows, labels=()):
    """``labels`` names the columns that hold our vocabulary, not the data."""
    return ft.DataTable(columns=[ft.DataColumn(ft.Text(name)) for name in columns],
                        rows=[ft.DataRow(cells=[cell(value, index not in labels)
                                                for index, value in enumerate(row)])
                              for row in rows],
                        heading_row_height=38, data_row_max_height=40, column_spacing=24)


def translator_of(page):
    """The session's translator, or plain text when none is installed."""
    translator = getattr(page, 'translator', None)
    return translator if translator else (lambda value: value)


def joined(labels, translate):
    """Our labels, translated before being joined.

    Joined into one sentence they land inside an interpolation slot, which is
    preserved as written because it usually carries a file name or an id.  The
    labels are ours, so each is translated here, before the join.
    """
    return ', '.join(translate(label) for label in labels)


def divergence_block(divergence, selected=None, translate=None):
    """The whole disagreement, shown on the card of one of its points.

    Selecting a point of a divergent compound would otherwise show one side of
    the disagreement as if it were the compound's record.  ``selected`` is the
    id of the point being shown, so the reader sees which row is on screen.
    """
    from biomolexplorer.admet_comparison import classify
    translate = translate or (lambda value: value)
    records = divergence['records']
    kinds = classify(records)
    rows = [heading('Este composto recebeu registros discordantes', size=13),
            note('Os arquivos incluídos discordam em: '
                 + joined([KIND_LABELS.get(kind, kind) for kind in kinds], translate),
                 color=WARN, size=12),
            table(['Arquivos', 'TPSA', 'WLOGP', 'BBB', 'HIA', 'Ponto exibido'],
                  [[' | '.join(record['sets']), f"{record['x']:.5g}", f"{record['y']:.5g}",
                    record['BBB'] or UNKNOWN, record['HIA'] or UNKNOWN,
                    'Sim' if record['node'] == selected else 'Não']
                   for record in records], labels={3, 4, 5}),
            note(NEVER_RESOLVED, color=WARN)]
    return rows


class ADMETComparisonPanel:
    """One collapsible comparison of the analyses the reader has composed."""

    def __init__(self, parent, filenames, subset, subset_label=''):
        self.parent = parent
        self.ui = parent.ui
        self.filenames = list(filenames)
        self.subset = subset
        self.subset_label = subset_label
        self.comparison = None
        self.body = ft.Column([], spacing=14)
        self.tile = ft.ExpansionTile(
            title=ft.Text('Comparação entre as análises'),
            subtitle=ft.Text('Hipótese de cada arquivo, compostos em comum e divergências', size=12, color=MUTED),
            controls=[ft.Container(self.body, padding=20)], on_change=self.toggle)

    def build(self):
        return self.tile

    def valid(self):
        return self.parent.valid() and self.parent.included == self.filenames

    async def toggle(self, event):
        if str(getattr(event, 'data', '')).lower() != 'true' or self.comparison is not None:
            return
        await self.ui.guard(self.load)

    async def load(self):
        if not self.valid():
            return
        self.body.controls = [note('Comparando as análises…', size=12)]
        self.ui.page.update()
        try:
            result = await self.ui.call(self.parent.service.admet_comparison, self.parent.token,
                                        self.parent.project_id, self.parent.run_id,
                                        self.parent.stage['id'], self.filenames, self.subset)
        except Exception:
            if self.valid():
                self.body.controls = [note('Não foi possível comparar estas análises.', color=WARN, size=12)]
                self.ui.page.update()
            raise
        if not self.valid():
            return
        self.comparison = result
        self.render()
        self.ui.page.update()

    def hypotheses(self):
        """Each included file with the hypothesis it recorded, and nothing merged."""
        blocks = [heading('Hipótese de cada arquivo incluído')]
        for entry in self.comparison['files']:
            rows = [verbatim(ft.Text(entry['label'], size=13, weight=ft.FontWeight.W_600))]
            hypothesis = entry['hypothesis']
            if not hypothesis['available']:
                rows.append(note(MISSING_REPORT, color=WARN))
            else:
                configuration = hypothesis['configuration']
                rows.append(table(['Campo', 'Valor'],
                                  [[FIELD_LABELS.get(key, key), shown(configuration.get(key))]
                                   for key in HYPOTHESIS if key in configuration], labels={0, 1}))
                # A pattern, not a row of fragments: the sentence is translated
                # and the recorded provider and version are put back as written.
                rows.append(note('Origem das predições: ' + shown(hypothesis['provider'])
                                 + ' · Versão: ' + shown(hypothesis['version'])))
                rows.append(note('Avaliados: ' + shown(hypothesis['evaluated'])
                                 + ' · Selecionados: ' + shown(hypothesis['selected'])
                                 + ' · No arquivo de saída: ' + shown(hypothesis['output'])))
            blocks.append(ft.Column(rows, spacing=6))
        differing = self.comparison['differing']
        if differing['fields']:
            translate = translator_of(self.ui.page)
            blocks.append(note('Os arquivos incluídos aplicaram hipóteses diferentes em: '
                               + joined([FIELD_LABELS.get(field, field) for field in differing['fields']], translate)
                               + '. Comparar classes entre eles compara perguntas diferentes.', color=WARN, size=12))
        if differing['unknown']:
            blocks.append(note('Sem relatório, e portanto sem hipótese declarada: '
                               + ', '.join(differing['unknown']), color=WARN))
        blocks.append(note(NO_GLOBAL))
        return blocks

    def counts(self):
        totals = self.comparison['counts']
        blocks = [heading('Compostos em comum e divergências'),
                  note('Arquivos incluídos: ' + str(totals['files'])
                       + ' · Pontos no gráfico: ' + str(self.comparison['points']), size=12),
                  note('Compostos descritos igualmente por mais de um arquivo: ' + str(totals['agreed'])
                       + ' · Compostos com registros discordantes: ' + str(totals['divergent']), size=12),
                  table(['Tipo de divergência', 'Compostos'],
                        [[KIND_LABELS[kind], totals[kind]] for kind in KINDS]
                        + [['Mais de um tipo no mesmo composto', totals['combined']]], labels={0}),
                  note(OVERLAP), note(NEVER_RESOLVED, color=WARN)]
        if self.subset_label:
            # The filter is named from a fixed set of ours, not by the reader.
            blocks.append(ft.Row([note('Filtro aplicado ao gráfico: '), note(self.subset_label)],
                                 spacing=0, wrap=True))
        return blocks

    def point_button(self, record):
        """From the list back to the point this record became on the plot."""
        async def open_point(event, node=record['node']):
            viewer = self.parent.child
            if viewer is not None and node in getattr(viewer, 'nodes', {}):
                await viewer.select(node)
        return verbatim(ft.TextButton(record['node'], on_click=open_point,
                                      tooltip=' | '.join(record['sets'])), 'content', 'tooltip')

    def divergences(self):
        blocks = [heading('Registros discordantes, lado a lado')]
        if not self.comparison['divergent']:
            blocks.append(note('Nenhum composto recebeu registros discordantes entre os arquivos incluídos.'))
            return blocks
        for entry in self.comparison['divergent']:
            rows = [ft.Row([verbatim(ft.Text(str(entry['id']), size=13, weight=ft.FontWeight.W_600)),
                            note(' · ' + joined([KIND_LABELS.get(kind, kind) for kind in entry['kinds']],
                                                translator_of(self.ui.page)))],
                           spacing=0, wrap=True),
                    table(['Arquivos', 'TPSA', 'WLOGP', 'BBB', 'HIA'],
                          [[' | '.join(record['sets']), f"{record['x']:.5g}", f"{record['y']:.5g}",
                            record['BBB'] or UNKNOWN, record['HIA'] or UNKNOWN]
                           for record in entry['records']], labels={3, 4}),
                    ft.Row([self.point_button(record) for record in entry['records']], wrap=True, spacing=4)]
            blocks.append(ft.Column(rows, spacing=6))
        truncated = self.comparison['truncated']['divergent']
        if truncated:
            blocks.append(note(str(truncated) + ' compostos discordantes não listados. '
                               'Baixe a comparação para obter todos.', color=WARN))
        return blocks

    def agreements(self):
        agreed = self.comparison['agreed']
        if not agreed:
            return [note('Nenhum composto aparece com os mesmos valores e classes em mais de um arquivo.')]
        blocks = [ft.ExpansionTile(
            title=ft.Text('Compostos descritos igualmente (' + str(self.comparison['counts']['agreed']) + ')', size=13),
            controls=[ft.Container(verbatim(ft.Text(', '.join(str(name) for name in agreed), size=12, selectable=True)),
                                   padding=16)])]
        truncated = self.comparison['truncated']['agreed']
        if truncated:
            blocks.append(note(str(truncated) + ' compostos em comum não listados.', color=WARN))
        return blocks

    def export(self):
        async def download(event):
            async def save():
                if not self.valid() or self.comparison is None:
                    return
                data = json.dumps(self.comparison, ensure_ascii=False, indent=2).encode()
                name = await self.ui.call(self.parent.service.composition_export_name, self.parent.token,
                                          self.parent.project_id, self.parent.run_id, self.parent.stage['id'],
                                          self.filenames, result_type='Comparison', extension='json',
                                          qualifier=self.subset)
                if self.valid():
                    await save_file(self.ui, file_name=name, src_bytes=data)
            await self.ui.guard(save)
        return ft.Button('Baixar comparação', icon=ft.Icons.DOWNLOAD, on_click=download)

    def render(self):
        self.body.controls = [*self.hypotheses(), *self.counts(), *self.agreements(),
                              *self.divergences(), self.export()]
