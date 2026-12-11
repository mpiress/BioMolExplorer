"""Chemical overview of the connected components of a network (#97).

The table reads the profile of #96: from the cached service view when the
graph is a saved result, otherwise calculated locally from the open model.
It links each component to the network and to its structures.
"""
import asyncio
import base64
import re
import threading
from types import SimpleNamespace

import flet as ft

from biomolexplorer.component_profiles import ProfileCancelled,component_mcs,profile
from .feedback import close_dialog
from .localization import verbatim
from .molecular_cards import badge,image_panel
from .processing import processing
from .table_sort import TableSort

METHOD=('Scaffold Bemis–Murcko mais frequente de cada componente, comparado sem estereoquímica. '
    'Suporte: compostos com o scaffold ÷ compostos com SMILES válido. Predominante: suporte acima de 50% '
    'em componentes com 3 ou mais compostos. Empates são todos listados; acíclicos entram no denominador; '
    'sais e misturas contam pelo maior fragmento. O MCS é outra pergunta: o fragmento presente em todos os compostos.')
DISCLAIMER='Scaffolds e MCS descrevem estrutura. Não indicam atividade biológica.'
STATUS={'complete':'Completo','partial':'Estruturas faltando','missing_structures':'Sem estruturas','not_applicable':'Composto isolado'}
MCS_TIMEOUT=10
MCS_LIMIT=500


async def with_progress(ui,title,description,function,*args,current=lambda:True):
    """Run ``function(*args,progress,cancelled)`` with progress and an interrupt button.

    Returns None when the reader interrupted it or left the view.
    """
    cancelled=threading.Event();state={}
    def progress(completed,total):state['value']=(completed,total)
    def cancel(e=None):cancelled.set()
    async with processing(ui,title,description,on_cancel=cancel) as feedback:
        # The call inherits this processing scope, and with it the cancel button.
        task=asyncio.create_task(ui.call(function,*args,progress,cancelled))
        try:
            while not (await asyncio.wait({task},timeout=.5))[0]:
                if not current():cancelled.set()
                if feedback and 'value' in state:
                    feedback.description='Compostos analisados: '+str(state['value'][0])+' de '+str(state['value'][1])+'.'
                    await feedback.start()
            return await task
        except ProfileCancelled:return None
        finally:cancelled.set()


def support_text(group):
    top=group['top_scaffolds']
    if not top:return '—'
    return f'{top[0]["count"]}/{group["n_valid"]} ({top[0]["support"]:.0%})'


class ComponentTable:
    PAGE_SIZE=25

    def __init__(self,explorer):
        self.explorer=explorer;self.view=explorer.view
        self.data=None;self.offset=0;self.highlighted=None
        self.sorting=TableSort('n',False)
        self.isolated=ft.Switch(label='Incluir compostos isolados',value=False,on_change=self.search)
        self.query=ft.TextField(label='Buscar componente, composto ou scaffold',expand=True,on_submit=self.search)
        self.caption=ft.Text(size=12);self.body=ft.Column(spacing=4)
        self.load_button=ft.Button('Calcular perfil dos componentes',icon=ft.Icons.SCIENCE_OUTLINED,on_click=self.calculate)

    def current(self):
        view=self.view
        return view.active and view.ui.token==view.token

    def compute(self,progress,cancelled):
        context=self.view.data.get('dashboard_context') or {}
        if context:
            from biomolexplorer.result_files import ResultFiles
            return ResultFiles(self.view.ui.store).graph_profile(self.view.token,context['project_id'],context['run_id'],context['stage_id'],context['path'],
                progress,cancelled)
        return profile(self.view.data,progress,cancelled)

    async def calculate(self,e=None):
        async def action():
            if not self.current():return
            data=await with_progress(self.view.ui,'Calculando perfil dos componentes…',
                'Identificando os scaffolds de cada grupo de compostos. Aguarde um instante.',self.compute,current=self.current)
            if data is None or not self.current():return
            self.data=data;self.offset=0;self.refresh();self.view.ui.page.update()
        await self.view.ui.guard(action)

    def rows(self):
        groups=self.data['groups']
        if self.view.mode=='mcc':groups=groups[:1]
        elif not self.isolated.value:groups=[g for g in groups if g['n']>1]
        query=(self.query.value or '').strip().casefold()
        if re.fullmatch(r'c?\d+',query):
            # "C12" or "12" names a component; it is not a fragment of a SMILES.
            groups=[g for g in groups if g['id']==int(query.lstrip('c'))]
        elif query:
            groups=[g for g in groups if any(query in member.casefold() for member in g['members'])
                or any(query in item['smiles'].casefold() for item in g['top_scaffolds'])]
        rows=[dict(id=g['id'],n=g['n'],edges=g['edges'],density=g['density'],
            scaffold=' | '.join(item['smiles'] for item in g['top_scaffolds']),
            support=g['top_scaffolds'][0]['support'] if g['top_scaffolds'] else None,
            missing=g['n_invalid']+g['n_missing'],acyclic=g['n_acyclic'],mixtures=g['n_mixtures'],status=g['status'],group=g)
            for g in groups]
        return self.sorting.order(rows,numeric={'id','n','edges','density','support','missing','acyclic','mixtures'})

    def refresh(self):
        if self.data is None:
            self.caption.value='O perfil ainda não foi calculado para esta rede.'
            self.body.controls=[self.load_button];return
        rows=self.rows();total=len(rows)
        if self.highlighted is not None:
            position=next((i for i,row in enumerate(rows) if row['id']==self.highlighted),None)
            if position is not None:self.offset=position//self.PAGE_SIZE*self.PAGE_SIZE
        self.offset=min(self.offset,max(0,(total-1)//self.PAGE_SIZE*self.PAGE_SIZE))
        pages=max(1,(total+self.PAGE_SIZE-1)//self.PAGE_SIZE)
        totals=self.data['totals']
        scope='MCC / LCC · componente 1' if self.view.mode=='mcc' else 'Full Graph'
        page=self.offset//self.PAGE_SIZE+1;components=totals['components']
        self.caption.value=f'{scope} — {total} componentes na tabela · {components} na rede · página {page} / {pages}'
        fields=['id','n','edges','density','scaffold','support','missing','acyclic','mixtures','status',None]
        labels=['Componente','Compostos','Arestas','Densidade','Scaffold mais frequente','Suporte','Sem estrutura','Acíclicos','Misturas','Situação','Ações']
        table=ft.DataTable(columns=[ft.DataColumn(ft.Text(label)) for label in labels],rows=[],column_spacing=14,horizontal_margin=8)
        self.sorting.bind(table,fields,self.search,{'id','n','edges','density','support','missing','acyclic','mixtures'})
        for row in rows[self.offset:self.offset+self.PAGE_SIZE]:
            group=row['group'];top=group['top_scaffolds']
            async def show(e,component=row['id']):await self.show_in_network(component)
            async def structures(e,component=row['id']):await self.structures(component)
            async def mcs(e,component=row['id']):await self.mcs(component)
            support=support_text(group)
            if top and top[0]['predominant']:support+=' · predominante'
            if len(top)>1:support+=f' · {len(top)} empatados'
            actions=ft.Row([ft.TextButton('Ver na rede',on_click=show),
                ft.TextButton('Estruturas',on_click=structures,disabled=not top),
                ft.TextButton('MCS',on_click=mcs,disabled=group['n']<2)],spacing=0)
            def text(value,width=None):
                return verbatim(ft.Text(value,size=12,max_lines=2,overflow=ft.TextOverflow.ELLIPSIS,tooltip=value,width=width))
            cells=[verbatim(ft.Text('C'+str(row['id']),weight=ft.FontWeight.W_600)),text(str(row['n'])),text(str(row['edges'])),
                text('—' if row['density'] is None else f'{row["density"]:.3g}'),text(row['scaffold'],220) if row['scaffold'] else ft.Text('acíclicos' if group['n_acyclic'] else '—',size=12),
                ft.Text(support,size=12),text(str(row['missing'])),text(str(row['acyclic'])),text(str(row['mixtures'])),
                ft.Text(STATUS.get(row['status'],row['status']),size=12),actions]
            table.rows.append(ft.DataRow(cells=[ft.DataCell(cell) for cell in cells],
                color='#EFF6FF' if row['id']==self.highlighted else None))
        self.body.controls=[ft.Row([table],scroll=ft.ScrollMode.AUTO)] if rows else [ft.Text('Nenhum componente corresponde aos filtros.')]

    def search(self,e=None):
        self.offset=0;self.highlighted=None;self.refresh();self.view.ui.page.update()

    def page(self,direction):
        self.highlighted=None
        self.offset=max(0,self.offset+direction*self.PAGE_SIZE);self.refresh();self.view.ui.page.update()

    async def selected_component(self,e=None):
        """Bring the component of the compound selected in the network to the table."""
        view=self.view
        if view.selected is None:view.ui.notify('Selecione um composto na rede.');return
        if self.data is None:await self.calculate()
        if self.data is None:return
        component=next((g['id'] for g in self.data['groups'] if view.selected in g['members']),None)
        if component is None:return
        if component!=1 and view.mode=='mcc':view.ui.notify('O composto selecionado está fora do MCC.');return
        if self.data['groups'][component-1]['n']<2:self.isolated.value=True
        self.query.value='';self.highlighted=component;self.refresh();view.ui.page.update()

    async def show_in_network(self,component):
        explorer=self.explorer;view=self.view
        if view.mode!='mcc':
            explorer.clear_filters()
            explorer.component_page=(component-1)//50;explorer.refresh_choices()
            view.component_choice.value=str(component)
            await view.change_component(SimpleNamespace(control=SimpleNamespace(value=str(component))))
        if hasattr(explorer,'tabs'):
            explorer.tabs.selected_index=0;explorer.switch_tab()

    def dialog(self,title,controls):
        page=self.view.ui.page
        dialog=ft.AlertDialog(title=ft.Text(title),content=ft.Container(width=max(260,min(640,(getattr(page,'width',None) or 900)-80)),
            content=ft.Column(controls,spacing=12,scroll=ft.ScrollMode.AUTO,tight=True)),
            actions=[ft.TextButton('Fechar',on_click=lambda e:close_dialog(page,dialog))])
        page.show_dialog(dialog);return dialog

    async def structures(self,component):
        from biomolexplorer.visualizations import molecule_image
        group=self.data['groups'][component-1]
        async def action():
            images=[await self.view.ui.call(molecule_image,item['smiles']) for item in group['top_scaffolds']]
            if not self.current():return
            controls=[verbatim(ft.Text(f'C{component} · {group["n"]} compostos · {group["n_valid"]} com SMILES válido',size=12))]
            for item,image in zip(group['top_scaffolds'],images):
                controls+=[image_panel(image,170),verbatim(ft.Text(item['smiles'],size=12,selectable=True)),
                    ft.Row([badge('Suporte',f'{item["count"]}/{group["n_valid"]} ({item["support"]:.0%})'),
                        *([badge('Predominante','sim',system=True)] if item['predominant'] else [])],wrap=True)]
            controls.append(ft.Text(DISCLAIMER,size=12,color='#64748B'))
            self.dialog('Scaffolds mais frequentes',controls)
        await self.view.ui.guard(action)

    def mcs_result(self,component,cancelled):
        context=self.view.data.get('dashboard_context') or {}
        if context:
            from biomolexplorer.result_files import ResultFiles
            return ResultFiles(self.view.ui.store).graph_component_mcs(self.view.token,context['project_id'],context['run_id'],
                context['stage_id'],context['path'],component,MCS_TIMEOUT,MCS_LIMIT,cancelled)
        return component_mcs(self.view.data,component,MCS_TIMEOUT,MCS_LIMIT,cancelled)

    async def mcs(self,component):
        async def action():
            if not self.current():return
            cancelled=threading.Event()
            async with processing(self.view.ui,'Calculando MCS do componente…',
                    'Procurando o fragmento presente em todos os compostos. Aguarde um instante.',on_cancel=lambda e:cancelled.set()):
                try:result=await self.view.ui.call(self.mcs_result,component,cancelled)
                except ProfileCancelled:return
            if not self.current():return
            controls=[verbatim(ft.Text(f'C{component} · {result["compounds"]} compostos',size=12))]
            if result.get('image'):
                controls+=[image_panel(base64.b64decode(result['image']),170),verbatim(ft.Text(result['smiles'],size=12,selectable=True)),
                    ft.Row([badge('Átomos',result['atoms']),badge('Cobertura',f'{result["coverage"]:.0%}')],wrap=True)]
            controls+=[ft.Text(result.get('notice',''),size=12),
                ft.Text(f'Critérios: anéis completos, anéis só com anéis, tempo máximo de {MCS_TIMEOUT} s, até {MCS_LIMIT} compostos.',size=12,color='#64748B'),
                ft.Text(DISCLAIMER,size=12,color='#64748B')]
            self.dialog('MCS do componente',controls)
        await self.view.ui.guard(action)

    def build(self):
        self.refresh()
        return ft.Column([ft.Text(METHOD,size=12,color='#475569'),ft.Text(DISCLAIMER,size=12,color='#B45309'),
            ft.Row([self.query,ft.TextButton('Buscar',on_click=self.search)]),
            ft.Row([self.isolated,ft.TextButton('Componente do composto selecionado',on_click=self.selected_component)],wrap=True),
            self.caption,
            ft.Row([ft.TextButton('Anterior',on_click=lambda e:self.page(-1)),ft.TextButton('Próxima',on_click=lambda e:self.page(1))],wrap=True),
            self.body],horizontal_alignment=ft.CrossAxisAlignment.STRETCH)
