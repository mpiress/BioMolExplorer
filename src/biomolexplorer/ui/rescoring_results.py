"""Rescored poses as the block's own result table, with its files beside it.

The block exists to put a second reading beside the first without replacing it,
so the two readings are on the same line: the engine that produced the pose and
its own score, then the metrics GNINA computed from the very same coordinates.
A table that showed only the network's numbers would read as a reclassification,
which is exactly what this block does not do.
"""
from pathlib import Path

import flet as ft
from .feedback import close_dialog, error_message
from .runtime_messages import session_language
from .localization import verbatim

SCORED = '#166534'
FAILED = '#B91C1C'
MUTED = '#64748B'
PAGE = 25
# The metric, its unit and what it is, for the per-pose panel. The descriptions
# come from the engine's own declaration so that one wording serves the report,
# the consensus and this table.
DETAILS = (
    ('CNNscore','CNNscore',''),
    ('CNNaffinity','CNNaffinity',''),
    ('minimizedAffinity','minimizedAffinity','kcal/mol'),
    ('CNNvariance','CNNvariance',''),
    ('intramolecular_energy','Energia intramolecular','kcal/mol'),
)
COLUMNS = (
    ('Pose',False,'Identificador da pose, do motor que a produziu ou do nome do arquivo.'),
    ('Alvo',False,'Receptor preparado contra o qual a pose foi pontuada.'),
    ('Composto',False,'Composto da pose; o identificador do ligante é usado quando não há código do composto.'),
    ('Motor de origem',False,'Motor que produziu a pose: Vina, DOCK6 ou consenso. Esta reavaliação não a produziu nem a moveu.'),
    ('Score de origem',True,'Número que o motor de origem escreveu, preservado sem transformação. A reavaliação acrescenta uma leitura, não substitui esta.'),
    ('CNNscore',True,'Qualidade da pose prevista pela rede convolucional. Maior é melhor.'),
    ('CNNaffinity',True,'Afinidade de ligação prevista pela rede convolucional. Maior é melhor.'),
    ('minimizedAffinity',True,'Escore empírico de docking do GNINA, em kcal/mol. Menor é melhor.'),
    ('Situação',False,'Pontuada quando o motor devolveu as métricas desta pose. Uma falha permanece na tabela com a mensagem do motor.'),
    ('Ações',False,'Métricas completas da pose, abertura do complexo receptor–pose em 3D e resíduos em contato.'),
)
ENGINE_LABELS = {'vina':'Vina','dock6':'DOCK6','gnina':'GNINA','consensus':'Consenso'}


def quantity(value, digits=4):
    if value is None or value == '':
        return '—'
    if isinstance(value,(int,float)):
        return str(value) if isinstance(value,int) else f'{value:.{digits}g}'
    return str(value)


def engine_label(name):
    return ENGINE_LABELS.get((name or '').casefold(),name or '—')


def suffix(path):
    """The format a scene reads a layer as, from the file it was published in."""
    return Path(path).suffix[1:].lower()


def direction(value):
    """Which end of the metric a reader should look at, in words."""
    return 'maior primeiro' if value == 'descending' else 'menor primeiro'


def card(label, value, color=None):
    return ft.Container(ft.Column([ft.Text(label,size=12,color=MUTED),
        ft.Text(str(value),size=22,weight=ft.FontWeight.W_600,color=color)],spacing=4),
        padding=14,col={'xs':6,'sm':3})


class GninaRescoringTable:
    """Paged rescoring table; the block's files stay collapsed beneath it."""

    def __init__(self, results, report, files=None):
        self.results = results
        self.ui = results.ui
        self.report = report
        self.files = files
        self.active = True
        self.offset = 0
        self.filter = 'all'
        self.count = ft.Text(size=13,color=MUTED)
        self.table = ft.DataTable(columns=[])
        self.pager = ft.Row(spacing=8)
        self.choice = ft.Dropdown(label='Poses exibidas',value='all',width=260,
            options=[ft.DropdownOption(key='all',text='Todas as poses'),
                     ft.DropdownOption(key='scored',text='Somente pontuadas'),
                     ft.DropdownOption(key='failed',text='Somente falhas')],on_select=self.change_filter)
        self.redraw()

    def valid(self):
        return self.active and self.results.valid()

    def close(self):
        self.active = False
        if self.files is not None:
            self.files.active = False

    def rows(self):
        rows = self.report['rows']
        if self.filter == 'scored':
            return [row for row in rows if row['status'] == 'scored']
        if self.filter == 'failed':
            return [row for row in rows if row['status'] == 'failed']
        return rows

    async def change_filter(self, event):
        async def action():
            if not self.valid():
                return
            self.filter = self.choice.value or 'all'
            self.offset = 0
            self.redraw()
            self.ui.page.update()
        await self.ui.guard(action)

    def move(self, direction):
        rows = self.rows()
        self.offset = max(0,min(max(0,len(rows)-1),self.offset+direction*PAGE))
        self.redraw()
        self.ui.page.update()

    def redraw(self):
        rows = self.rows()
        self.table.columns = [ft.DataColumn(ft.Text(label),numeric=numeric,tooltip=help_text)
                              for label,numeric,help_text in COLUMNS]
        self.table.rows = []
        for row in rows[self.offset:self.offset+PAGE]:
            scored = row['status'] == 'scored'
            actions = [ft.IconButton(ft.Icons.INFO_OUTLINE,tooltip='Métricas desta pose e como foram obtidas',
                                     on_click=self.detail_handler(row))]
            if row['pose_path'] and row['receptor_path']:
                actions.append(ft.IconButton(ft.Icons.VIEW_IN_AR,tooltip='Abrir o complexo receptor–pose em 3D',
                                             on_click=self.complex_handler(row)))
                actions.append(ft.IconButton(ft.Icons.SCIENCE_OUTLINED,tooltip='Resíduos próximos à pose avaliada',
                                             on_click=self.contacts_handler(row)))
            elif row['pose_path']:
                actions.append(ft.IconButton(ft.Icons.VISIBILITY_OUTLINED,tooltip='Abrir a pose em 3D',
                                             on_click=self.pose_handler(row)))
            self.table.rows.append(ft.DataRow(color='#FEF2F2' if not scored else None,cells=[
                ft.DataCell(verbatim(ft.Text(row['pose_id'] or '—',selectable=True))),
                ft.DataCell(verbatim(ft.Text(row['receptor_id'] or '—',selectable=True))),
                ft.DataCell(verbatim(ft.Text(row['compound_id'] or '—',selectable=True))),
                ft.DataCell(verbatim(ft.Text(engine_label(row['source_engine'])))),
                ft.DataCell(ft.Text(quantity(row['source_score']))),
                ft.DataCell(ft.Text(quantity(row['CNNscore']))),
                ft.DataCell(ft.Text(quantity(row['CNNaffinity']))),
                ft.DataCell(ft.Text(quantity(row['minimizedAffinity']))),
                ft.DataCell(ft.Row([ft.Icon(ft.Icons.CHECK_CIRCLE if scored else ft.Icons.ERROR_OUTLINE,
                        color=SCORED if scored else FAILED,size=18),
                    ft.Text('Pontuada' if scored else 'Falha',color=SCORED if scored else FAILED)],spacing=6)),
                ft.DataCell(ft.Row(actions,spacing=2))]))
        counts = self.report['counts']
        shown = f'{min(len(rows),self.offset+PAGE)-min(self.offset,len(rows))} de {len(rows)}'
        self.count.value = (f"{counts['total']} poses reavaliadas · {counts['scored']} pontuadas · {counts['failed']} com falha"
                            + (f' · exibindo {shown}' if len(rows) > PAGE else ''))
        self.pager.controls = [ft.TextButton('Anterior',on_click=lambda e:self.move(-1),disabled=self.offset <= 0),
            ft.TextButton('Próxima',on_click=lambda e:self.move(1),disabled=self.offset+PAGE >= len(rows))] if len(rows) > PAGE else []

    def scene_name(self, row):
        return ' · '.join(filter(None,[row['compound_id'],row['receptor_id'],
                                       engine_label(row['source_engine']),'GNINA'])) or row['pose_id']

    def layers(self, row):
        """Receptor and the conformation this report scored, in its own frame.

        ``conformer_index`` is carried only where the file holds more than one
        conformation. Elsewhere it would replace the viewer's own choice with a
        number the wrapper reports for every row alike, including the files it
        never counted.
        """
        pose = {'role':'pose','path':row['pose_path'],'format':suffix(row['pose_path'])}
        if (row['conformers_in_file'] or 1) > 1 and row['conformer_index']:
            pose['conformer'] = row['conformer_index']
        return [{'role':'receptor','path':row['receptor_path'],'format':suffix(row['receptor_path'])},pose]

    def detail_handler(self, row):
        async def handler(event):
            await self.ui.guard(lambda:self.detail(row))
        return handler

    def complex_handler(self, row):
        async def action():
            if not self.valid():
                return
            await self.ui.preview_complex(self.results.project_id,self.layers(row),self.scene_name(row))

        async def handler(event):
            await self.ui.guard(action)
        return handler

    def contacts_handler(self, row):
        async def action():
            from .docking_scene import residue_dialog
            if not self.valid():
                return
            spec = dict(name=self.scene_name(row),layers=self.layers(row),reference_kind=None)
            await residue_dialog(self.ui,self.results.project_id,lambda:spec,self.valid,
                                 lambda:self.ui.preview_complex(self.results.project_id,
                                                                self.layers(row),self.scene_name(row)),
                                 naming_context={'operation':'gnina_rescoring'})

        async def handler(event):
            await self.ui.guard(action)
        return handler

    def pose_handler(self, row):
        async def handler(event):
            await self.ui.guard(lambda:self.ui.preview_artifact(self.results.project_id,row['pose_path']))
        return handler

    async def detail(self, row):
        if not self.valid():
            return
        scored = row['status'] == 'scored'
        metrics = [ft.Row([ft.Text(label,expand=True,size=13,
                tooltip=(self.report['metrics'].get(key) or {}).get('description')),
            verbatim(ft.Text(quantity(row.get(key))+(' '+unit if unit and row.get(key) is not None else ''),size=13))],spacing=12)
            for key,label,unit in DETAILS if row.get(key) is not None]
        contents = [ft.Row([ft.Icon(ft.Icons.CHECK_CIRCLE if scored else ft.Icons.ERROR_OUTLINE,
                color=SCORED if scored else FAILED),
            ft.Text('Pose pontuada' if scored else 'Pose não pontuada',size=18,
                    color=SCORED if scored else FAILED)],spacing=8),
            verbatim(ft.Text(' · '.join(filter(None,[row['pose_id'],row['receptor_id'],row['compound_id']])),
                             size=13,color=MUTED,selectable=True))]
        if row['error']:
            # Our sentence around the failure follows the reader's language;
            # what the tool printed inside it is carried across untouched.
            contents.append(error_message(ft.Text(color=FAILED,size=12,selectable=True),
                                          row['error'],session_language(self.ui)))
        contents.append(ft.Text('Leitura do motor de origem',size=15,weight=ft.FontWeight.W_600))
        contents.append(ft.Row([ft.Text('Motor que produziu a pose',expand=True,size=13),
            verbatim(ft.Text(engine_label(row['source_engine']),size=13))],spacing=12))
        contents.append(ft.Row([ft.Text('Score desse motor',expand=True,size=13),
            verbatim(ft.Text(quantity(row['source_score']),size=13))],spacing=12))
        if metrics:
            contents.append(ft.Text('Métricas do GNINA',size=15,weight=ft.FontWeight.W_600))
            contents.extend(metrics)
        if row['ranking_metric']:
            contents.append(verbatim(ft.Text(
                f"Métrica que ordenou a tabela: {row['ranking_metric']} · {direction(row['ranking_direction'])}",
                size=12,color=MUTED)))
        if (row['conformers_in_file'] or 0) > 1:
            contents.append(ft.Text(f"Arquivo com {row['conformers_in_file']} conformações: a de número "
                                    f"{row['conformer_index']} foi a avaliada, e é a que o 3D abre.",
                                    size=12,color=MUTED))
        if row['pose_coordinates'] == 'original':
            contents.append(ft.Text('Coordenadas originais: esta reavaliação pontuou a pose onde ela estava, sem mover nenhum átomo.',
                                    size=12,color=MUTED))
        provenance = [('Versão do GNINA',row['gnina_version']),('Modo da rede',row['cnn_scoring']),
                      ('Modelo da rede',row['cnn_model']),('Processamento',row['hardware']),
                      ('Método',row['method']),('Receptor associado por',row['resolved_by']),
                      ('Tabela de origem',row['source_table'])]
        contents.append(ft.ExpansionTile(title=ft.Text('Como esta linha foi obtida'),controls=[
            ft.Container(ft.Column([ft.Row([ft.Text(label,expand=True,size=13),
                verbatim(ft.Text(str(value),size=13,selectable=True))],spacing=12)
                for label,value in provenance if value],spacing=6),padding=16)]))
        dialog = ft.AlertDialog(title=ft.Text('Reavaliação da pose com GNINA'),
            content=ft.Container(ft.Column(contents,spacing=10,scroll=ft.ScrollMode.AUTO),
                width=min(760,max(280,(self.ui.page.width or 1000)-80)),height=min(560,max(300,(self.ui.page.height or 900)-260))),
            actions=[ft.TextButton('Fechar',on_click=lambda e:close_dialog(self.ui.page,dialog))])
        self.ui.page.show_dialog(dialog)

    def summary_panel(self):
        summary = self.report['summary']
        counts = self.report['counts']
        cards = [card('Poses reavaliadas',counts['total']),
                 card('Poses pontuadas',counts['scored'],SCORED),
                 card('Poses com falha',counts['failed'],FAILED),
                 card('Sem receptor associado',counts['without_receptor'])]
        controls = [ft.ResponsiveRow(cards,run_spacing=4),
            ft.Text('O score do motor de origem permanece na tabela sem transformação. Esta reavaliação acrescenta uma segunda leitura das mesmas coordenadas; ela não reordena a campanha que produziu as poses.',
                    size=13,color=MUTED)]
        metric = summary.get('ranking_metric')
        if metric:
            controls.append(verbatim(ft.Text(
                f"Ordenado por {metric} · {direction(summary.get('ranking_direction'))}",size=13)))
        engines = summary.get('source_engines') or {}
        if engines:
            controls.append(verbatim(ft.Text('Poses por motor de origem: '
                +' · '.join(f'{engine_label(name)} {total}' for name,total in sorted(engines.items())),size=13)))
        if counts['without_receptor']:
            controls.append(ft.Text(f"{counts['without_receptor']} pose(s) sem receptor associado: o complexo em 3D e os resíduos em contato não podem ser abertos nelas.",
                                    size=13,color='#B45309'))
        if summary.get('conformational_search') is False:
            controls.append(ft.Text('Sem busca conformacional: nenhuma pose nova foi gerada, e por isso não há caixa, semente nem exaustividade neste bloco.',
                                    size=12,color=MUTED))
        if self.report['truncated']:
            controls.append(ft.Text('Relatório muito extenso: as primeiras poses são exibidas. Baixe o relatório completo nos arquivos deste bloco.',
                                    size=12,color='#B45309'))
        return ft.Column(controls,spacing=10)

    def build(self):
        controls = [self.summary_panel(),ft.Row([self.choice,ft.Container(self.count,expand=True)],
                                                vertical_alignment=ft.CrossAxisAlignment.CENTER),
                    ft.Row([self.table],scroll=ft.ScrollMode.AUTO),self.pager]
        if self.files is not None:
            controls.append(ft.ExpansionTile(title=ft.Text('Arquivos deste bloco'),
                subtitle=ft.Text('Relatório, poses reavaliadas e receptores para download ou remoção',size=12,color=MUTED),
                controls=[ft.Container(self.files.build(),padding=20)]))
        return ft.Column(controls,spacing=16)
