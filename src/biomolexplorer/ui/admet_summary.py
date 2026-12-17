"""The counts of one ADMET analysis, beside its plot (#108).

The panel is closed when the results open and asks the service for its counts
only when the reader expands it, so a large library never delays the EGG plot.
What it shows apart, because they are four different numbers, is the rows of
the table, the points of the plot, the compounds the hypothesis selected and
the rows that carry no class at all.
"""
import json

import flet as ft

from biomolexplorer.admet_summary import UNAVAILABLE
from .localization import verbatim

MUTED = '#64748B'
WARN = '#B45309'
NOTE = ('O número de pontos do gráfico não é o denominador do relatório: linhas sem TPSA ou '
        'WLOGP finitos não entram no gráfico, e aparecem abaixo como linhas não plotáveis.')
PARTIAL = ('Contagens apenas do arquivo aberto. A tabela avaliada deste lote não está disponível, '
           'então o denominador é o deste arquivo, não o da análise inteira.')
UNKNOWN = 'Não avaliado'


def cell(value):
    return ft.DataCell(verbatim(ft.Text(str(value))))


def table(columns, rows):
    return ft.DataTable(columns=[ft.DataColumn(ft.Text(name)) for name in columns],
                        rows=[ft.DataRow(cells=[cell(value) for value in row]) for row in rows],
                        heading_row_height=38, data_row_max_height=40, column_spacing=28)


def rounded(value, digits=2):
    return UNKNOWN if value is None else f'{value:.{digits}f}'


def label(value):
    return UNKNOWN if value == UNAVAILABLE else value


class ADMETSummaryPanel:
    """One collapsible summary of the analysis the reader has open."""

    def __init__(self, parent, filename, subset_label='', label=''):
        self.parent = parent
        self.ui = parent.ui
        self.filename = filename
        self.subset_label = subset_label
        self.label = label
        self.summary = None
        self.body = ft.Column([], spacing=14)
        # In a composition the title names the file, because each included file
        # has its own denominator and its own hypothesis (#110).
        title = ft.Text('Resumo da análise') if not label else \
            verbatim(ft.Text('Resumo da análise · ' + str(label)))
        self.tile = ft.ExpansionTile(title=title,
                                     subtitle=ft.Text('Linhas, pontos, classes, critérios e alertas', size=12, color=MUTED),
                                     controls=[ft.Container(self.body, padding=20)], on_change=self.toggle)

    def build(self):
        return self.tile

    def valid(self):
        # A composition shows one panel per included file, each with its own
        # denominator and hypothesis (#110), so membership is what counts.
        return self.parent.valid() and self in (getattr(self.parent, 'summary_panels', None) or [])

    async def toggle(self, e):
        """Count on the first expansion only; collapsing keeps what was read."""
        if self.summary is not None or str(getattr(e, 'data', '')).lower() != 'true':
            return
        await self.ui.guard(self.load)

    async def load(self):
        if not self.valid() or self.summary is not None:
            return
        self.body.controls = [ft.Row([ft.ProgressRing(width=18, height=18, stroke_width=2),
                                      ft.Text('Calculando o resumo…', size=13, color=MUTED)], spacing=12)]
        self.ui.page.update()
        try:
            summary = await self.ui.call(self.parent.service.admet_summary, self.ui.token,
                                         self.parent.project_id, self.parent.run_id,
                                         self.parent.stage['id'], self.filename)
        except Exception:
            if self.valid():
                self.body.controls = [ft.Text('Não foi possível calcular o resumo desta análise.', color='#B91C1C')]
                self.ui.page.update()
            raise
        if not self.valid():
            return
        self.summary = summary
        self.body.controls = self.sections(summary)
        self.ui.page.update()

    def sections(self, summary):
        counts = summary['counts']
        source = summary['source']
        # Not verbatim: the pattern of this sentence captures the label and puts
        # it back untranslated, so the sentence translates and the name does not.
        controls = [ft.Text('Contado em: ' + source['label'], size=13)]
        if not source['whole_batch']:
            controls.append(ft.Text(PARTIAL, size=12, color=WARN))
        controls += [
            ft.Text(f"Linhas da tabela: {counts['rows']} · Pontos no gráfico EGG: {counts['plottable']}"
                    f" · Linhas não plotáveis: {counts['not_plottable']}", size=13, weight=ft.FontWeight.W_500),
            ft.Text(f"Atendem à hipótese: {counts['selected']} · Não atendem: {counts['rejected']}"
                    f" · Sem informação de seleção: {counts['selection_unavailable']}", size=13),
            ft.Text(NOTE, size=12, color=MUTED)]
        if self.subset_label:
            controls.append(ft.Text('Filtro aplicado ao gráfico: ' + self.subset_label, size=12, color=MUTED))
        controls += self.classes(summary) + self.criteria(summary) + self.alerts(summary) + self.descriptors(summary)
        controls.append(ft.Row([ft.Button('Baixar resumo', icon=ft.Icons.DOWNLOAD, on_click=self.download)]))
        return controls

    def classes(self, summary):
        rows = [(label(cell['BBB']), label(cell['HIA']), cell['count']) for cell in summary['matrix']]
        if not rows:
            return []
        return [ft.Text('Classes BBB × HIA', size=15, weight=ft.FontWeight.W_600),
                ft.Text('As partições BBB± e HIA± são independentes; uma classe ausente não é a classe negativa.',
                        size=12, color=MUTED),
                table(['BBB', 'HIA', 'Compostos'], rows)]

    def criteria(self, summary):
        if not summary['criteria']:
            return []
        rows = [(item['name'], item['count']) for item in summary['criteria']]
        controls = [ft.Text('Motivos de rejeição por critério', size=15, weight=ft.FontWeight.W_600),
                    table(['Critério', 'Compostos'], rows)]
        if summary['truncated']['reasons']:
            controls.append(ft.Text(f"{summary['truncated']['reasons']} motivos detalhados não listados.",
                                    size=12, color=MUTED))
        return controls

    def alerts(self, summary):
        alerts = summary['alerts']
        if not alerts['catalogs']:
            return []
        rows = [(item['name'], item['count']) for item in alerts['catalogs']]
        return [ft.Text('Alertas estruturais', size=15, weight=ft.FontWeight.W_600),
                ft.Text(f"Compostos com pelo menos um alerta: {alerts['compounds']}. "
                        'Um alerta é sinal para revisão, não prova de toxicidade.', size=12, color=MUTED),
                table(['Catálogo', 'Compostos'], rows)]

    def descriptors(self, summary):
        rows = [(name, report['count'], report['missing'], rounded(report['minimum']),
                 rounded(report['maximum']), rounded(report['mean']), rounded(report['deviation']))
                for name, report in summary['descriptors'].items() if report['count']]
        if not rows:
            return []
        controls = [ft.Text('Distribuição dos descritores', size=15, weight=ft.FontWeight.W_600),
                    table(['Descritor', 'Válidos', 'Ausentes', 'Mínimo', 'Máximo', 'Média', 'Desvio padrão'], rows)]
        if summary['absent_columns']:
            controls.append(ft.Text('Colunas ausentes neste arquivo: ' + ', '.join(summary['absent_columns']),
                                    size=12, color=MUTED))
        return controls

    async def download(self, e):
        """The counts, their source, the filter, the methods and the limitations."""
        async def save():
            if not self.valid() or self.summary is None:
                return
            from .processing import save_file
            payload = dict(self.summary, displayed_filter=self.subset_label or None)
            data = json.dumps(payload, ensure_ascii=False, indent=2).encode()
            name = await self.ui.call(self.parent.service.export_name, self.ui.token, self.parent.project_id,
                                      self.parent.run_id, self.parent.stage['id'], self.summary['source']['path'],
                                      result_type='Summary', extension='json')
            if self.valid():
                await save_file(self.ui, file_name=name, src_bytes=data)
        await self.ui.guard(save)
