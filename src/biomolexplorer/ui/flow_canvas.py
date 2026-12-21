"""Native, zoomable Flet graph editor; connections are validated before mutation."""
import copy
import json
import math
from uuid import uuid4
import flet as ft
from .processing import save_file
from .localization import verbatim, stage_control, runtime_message
import flet.canvas as canvas
from biomolexplorer import flow
from biomolexplorer.catalog import TITLES, new_stage
from biomolexplorer.i18n import Data
from biomolexplorer.bindings import sources,input_label_parts
from .zoom import zoomable_view

def icon_button(**kwargs):
    label=kwargs.get('tooltip','Ação')
    return ft.Semantics(container=True,label=label,button=True,on_tap=None if kwargs.get('disabled') else kwargs.get('on_click'),disabled=kwargs.get('disabled',False),exclude_semantics=True,content=ft.IconButton(**kwargs))

from .pipeline_palette import COLORS

#: Blocks that cannot run without the optional engine. They stay in the
#: library, closed and explained, instead of vanishing: a block that is not
#: there teaches nobody that it exists and could be installed.
ENGINE_BLOCKED = {
    'docking_gnina': 'gnina.block.unavailable',
    'gnina_rescoring': 'gnina.block.unavailable',
}


class FlowCanvas:
    def __init__(self,ui,writable):
        self.ui,self.writable=ui,writable
        self.history=[]; self.future=[]; self.pending=None
        self.output_draggables={}; self.active_drag=None
        self.edges=canvas.Canvas(shapes=[])
        self.edges._biomol_geometry_only=True
        self.nodes={}
        self._node_states={}; self._option_labels=None
        self._edge_shapes={};self._incident_edges={};self._positions={};self._by_id={}
        self._ports={};self._issues={};self._labels={}
        self.viewport_scale=1.0;self.viewport_offset=ft.Offset(0,0)
        self.viewport_width=max(320,(getattr(ui.page,'width',None) or 1160)-64)
        self.viewport_height=max(240,(getattr(ui.page,'height',None) or 900)-260)
        self._gesture=None
        self.stack=ft.Stack(width=flow.CANVAS_WIDTH,height=flow.CANVAS_HEIGHT)
        self.viewer=zoomable_view(content=ft.DragTarget(group='stage-library',content=self.stack,on_accept=self.drop),
            constrained=False,alignment=ft.Alignment.TOP_LEFT,expand=True,
            on_interaction_start=self.viewport_started,on_interaction_update=self.viewport_updated,
            on_interaction_end=self.viewport_ended,on_size_change=self.viewport_resized)
        self.selection=ft.Dropdown(label='Bloco selecionado',width=260,options=[],on_select=self.select_from_menu)
        self.status=ft.Text('Arraste um bloco. Conecte a saída à entrada. Duplo clique para configurar.',size=12,color='#64748B')
        self.refresh(False)

    @property
    def stages(self): return self.ui.current['pipeline']
    def viewport_resized(self,e):
        if getattr(e,'width',0)>0:self.viewport_width=e.width
        if getattr(e,'height',0)>0:self.viewport_height=e.height
    def viewport_started(self,e):
        self._gesture=(self.viewport_scale,self.viewport_offset.x,self.viewport_offset.y,
            e.local_focal_point.x,e.local_focal_point.y)
    def viewport_updated(self,e):
        if self._gesture is None:self.viewport_started(e)
        scale,x,y,start_x,start_y=self._gesture
        new_scale=max(self.viewer.min_scale,min(self.viewer.max_scale,scale*e.scale))
        content_x=(start_x-x)/scale;content_y=(start_y-y)/scale
        self.viewport_scale=new_scale
        self.viewport_offset=ft.Offset(e.local_focal_point.x-content_x*new_scale,
                                       e.local_focal_point.y-content_y*new_scale)
    def viewport_ended(self,e):self._gesture=None
    def visible_position(self,stage):
        """Return a free point near the center of the currently visible canvas."""
        scale=max(self.viewer.min_scale,self.viewport_scale)
        x=(self.viewport_width*.5-self.viewport_offset.x)/scale-flow.NODE_WIDTH*.5
        y=(self.viewport_height*.45-self.viewport_offset.y)/scale-flow.node_height(stage)*.5
        return flow.available_position(self.stages,stage,x,y)
    def drag_started(self,e):
        source=e.control
        self.active_drag=(source._i,source.group,source.data)

    def drag_source(self,e,group):
        """Resolve a drop against the exact source captured at drag start.

        Flet resolves src_id through its live control registry. A redraw can
        remove that control before the accepted-drop event arrives.
        """
        source=getattr(e,'src',None)
        active=self.active_drag;self.active_drag=None
        if source is not None and getattr(source,'group',group)==group:
            return source.data
        if active and active[:2]==(getattr(e,'src_id',None),group):
            return active[2]
        self.pending=None
        self.status.value='A origem do arraste não está mais disponível. Arraste novamente a saída ou use a conexão por clique.'
        self.ui.notify(self.status.value)
        return None
    def remember(self):
        self.history.append(copy.deepcopy(self.stages)); self.history=self.history[-50:]; self.future.clear()
    def changed(self):
        self.ui.dirty=True; self.refresh()
        if hasattr(self.ui,'schedule_save'):self.ui.schedule_save()

    def _edge_elements(self,key):
        source,target,field=key
        start=self._positions[source];end=self._positions[target]
        port=next(i for i,value in enumerate(self._ports[target]) if value['field']==field)
        x=start['x']+flow.NODE_WIDTH-30;y=start['y']+83
        endx=end['x']+28;endy=end['y']+117+port*34
        return [canvas.Path.MoveTo(x,y),canvas.Path.CubicTo(x+100,y,endx-100,endy,endx,endy)]

    def _resize_grid(self,width,height):
        if hasattr(self,'grid') and (width,height)==(self.grid.width,self.grid.height):return False
        grid=[canvas.Line(x,0,x,height,paint=ft.Paint(color='#E8EDF5',stroke_width=1)) for x in range(0,int(width),40)]
        grid.extend(canvas.Line(0,y,width,y,paint=ft.Paint(color='#E8EDF5',stroke_width=1)) for y in range(0,int(height),40))
        self.grid=canvas.Canvas(shapes=grid,width=width,height=height)
        self.grid._biomol_geometry_only=True
        self.stack.width=width;self.stack.height=height
        self.edges.width=width;self.edges.height=height
        return True

    def _move_refresh(self,node,update):
        key=node.data
        self._positions[key]={'x':node.left,'y':node.top}
        for edge in self._incident_edges.get(key,()):
            self._edge_shapes[edge].elements=self._edge_elements(edge)
        width=min(flow.CANVAS_WIDTH,max(self.grid.width,math.ceil((node.left+flow.NODE_WIDTH+400)/400)*400))
        height=max(self.grid.height,math.ceil((node.top+168+len(self._ports[key])*34+120)/400)*400)
        resized=self._resize_grid(width,height)
        state=self._node_states.get(key)
        if state:self._node_states[key]=(*state[:4],dict(self._positions[key]))
        if resized:self.stack.controls=[self.grid,self.edges,*self.nodes.values()]
        if update:
            if resized:self.ui.page.update(self.stack)
            else:self.ui.page.update(node,self.edges)

    def _input_labels(self,stage):
        # The graph represents stage/port connections. File-level selection is
        # edited in the existing configuration dialog, not by overlapping wires.
        # Each label comes in parts, so that changing language reaches the
        # words that are ours and leaves the reader's files and ids alone.
        def parts(source):
            return input_label_parts(source,getattr(self.ui,'project_assets',[]),
                getattr(self.ui,'automatic_labels',{}),self.stages)
        refs=[(field,ref) for field,group in stage.get('bindings',{}).items() for ref in sources(group)]
        if len(refs)<=12:
            return parts(stage)
        groups={}
        for field,ref in refs:
            groups.setdefault((field,ref.get('stage'),ref.get('asset')),[]).append(ref)
        labels=[]
        for (field,_,_),values in groups.items():
            more=[Data(f' (+{len(values)-1})')] if len(values)>1 else []
            labels.extend(label+more for label in parts(dict(stage,bindings={field:values[0]})))
        return labels

    def refresh(self,update=True,nodes=True,moved_node=None):
        if moved_node is not None and hasattr(self,'grid') and moved_node.data in self._positions:
            self._move_refresh(moved_node,update)
            return
        width=min(flow.CANVAS_WIDTH,max(4000,max((flow.position(s,i)['x']+flow.NODE_WIDTH+400 for i,s in enumerate(self.stages)),default=0)))
        height=max(2800,max((flow.position(s,i)['y']+flow.node_height(s)+120 for i,s in enumerate(self.stages)),default=0))
        # Grow in grid bands: a bottom/right node moving one pixel must not
        # replace the grid and force a full-page update on every drag event.
        width=min(flow.CANVAS_WIDTH,math.ceil(width/400)*400)
        height=math.ceil(height/400)*400
        if moved_node is not None and hasattr(self,'grid'):
            width=max(width,self.grid.width);height=max(height,self.grid.height)
        self.stack.height=height;self.stack.width=width
        resized=self._resize_grid(width,height)
        by_id={s['id']:s for s in self.stages}
        positions={s['id']:flow.position(s,i) for i,s in enumerate(self.stages)}
        self._by_id=by_id;self._positions=positions
        self._ports={s['id']:flow.input_ports(s) for s in self.stages}
        shapes={};incident={key:set() for key in by_id}
        self.output_draggables={key:control for key,control in self.output_draggables.items() if key in by_id}
        for index,target in enumerate(self.stages):
            for j,port in enumerate(self._ports[target['id']]):
              group=target.get('bindings',{}).get(port['field'])
              for reference in sources(group) if group else []:
                source=by_id.get(reference.get('stage'))
                if not source: continue
                key=(source['id'],target['id'],port['field'])
                if key in shapes:continue
                color=COLORS[TITLES[source['operation']][2]]
                shape=self._edge_shapes.get(key)
                elements=self._edge_elements(key)
                if shape is None:
                    shape=canvas.Path(elements,paint=ft.Paint(color=color,stroke_width=3,style=ft.PaintingStyle.STROKE))
                else:
                    if shape.elements!=elements:shape.elements=elements
                    if shape.paint.color!=color:shape.paint.color=color
                shapes[key]=shape
                incident[source['id']].add(key);incident[target['id']].add(key)
        if list(shapes)!=list(self._edge_shapes):self.edges.shapes=list(shapes.values())
        self._edge_shapes=shapes;self._incident_edges=incident
        if nodes:
            # Rebind callbacks to restored/remote stage objects without replacing
            # their controls when the visible card has not changed.
            rebuilt={}; states={}
            for i,stage in enumerate(self.stages):
                key=stage['id']
                labels=self._input_labels(stage)
                self._labels[key]=labels;self._issues[key]=flow.stage_issues(stage)
                visual=(stage['operation'],stage['name'],bool(stage.get('provided_results')),
                    tuple((port['field'],port['label'],port['field'] in stage.get('bindings',{})) for port in self._ports[key]),
                    tuple(self._issues[key]))
                state=(stage,visual,labels,self.ui.selected==key,positions[key])
                old=self._node_states.get(key)
                if old and old[1:3]==state[1:3]:
                    node=self.nodes[key]
                    node._bind_stage(stage,positions[key])
                    if old[3]!=state[3]:
                        color=COLORS[TITLES[stage['operation']][2]]
                        node.border=ft.Border.all(2,color if state[3] else '#DDE5F0')
                    rebuilt[key]=node
                else:
                    rebuilt[key]=self.node(stage,i)
                states[key]=state
            self.nodes=rebuilt; self._node_states=states
            self._labels={key:self._labels[key] for key in by_id};self._issues={key:self._issues[key] for key in by_id}
            option_labels=[(s['id'],s['name']) for s in self.stages]
            if option_labels!=self._option_labels:
                self.selection.options=[stage_control(ft.DropdownOption(key=s['id'],text=s['name']),s,'text') for s in self.stages]
                self._option_labels=option_labels
            self.selection.value=self.ui.selected if self.ui.selected in by_id else None
        if nodes or resized:self.stack.controls=[self.grid,self.edges,*self.nodes.values()]
        if update:
            if moved_node is not None and not resized:self.ui.page.update(moved_node,self.edges)
            else:self.ui.page.update(self.stack,self.selection,self.status)

    def select_stage(self,stage_id):
        previous=self.ui.selected
        self.ui.selected=stage_id
        self.selection.value=stage_id
        changed=[self.selection]
        for key in dict.fromkeys((previous,stage_id)):
            stage=self._by_id.get(key)
            if stage is None:continue
            color=COLORS[TITLES[stage['operation']][2]]
            self.nodes[key].border=ft.Border.all(2,color if key==stage_id else '#DDE5F0')
            old=self._node_states.get(key)
            if old:self._node_states[key]=(*old[:3],key==stage_id,old[4])
            changed.append(self.nodes[key])
        self.ui.page.update(*changed)
    def node(self,stage,index):
        color=COLORS[TITLES[stage['operation']][2]]; pos=flow.position(stage,index)
        async def select(e): self.select_stage(stage['id'])
        async def configure(e): await self.ui.guard(lambda:self.ui.open_stage_dialog(stage['id']))
        async def results(e): await self.ui.guard(lambda:self.ui.open_stage_results(stage['id']))
        async def information(e): self.show_information(stage)
        def begin(e):
            if self.writable: self.remember()
        def move(e):
            if not self.writable or e.local_delta is None: return
            stage['position']=flow.bounded_position(pos['x']+e.local_delta.x,pos['y']+e.local_delta.y,stage)
            pos.update(stage['position']); self.ui.dirty=True
            node.left=pos['x']; node.top=pos['y']; self.refresh(nodes=False,moved_node=node)
        async def output(e):
            if self.writable:
                self.pending=stage['id']; self.status.value='Escolha uma entrada compatível para '+stage['name']; self.ui.page.update(self.status)
        # Keep the source control ID across selection/autosave redraws.
        out=self.output_draggables.get(stage['id'])
        if out is None:
            out=ft.Draggable(group='flow-link',data=stage['id'],on_drag_start=self.drag_started,
                content=ft.Container(),max_simultaneous_drags=1 if self.writable else 0)
            self.output_draggables[stage['id']]=out
        out.content=icon_button(icon=ft.Icons.RADIO_BUTTON_CHECKED,icon_color=color,tooltip='Conectar saída de '+stage['name'],on_click=output)
        out.content_feedback=ft.Icon(ft.Icons.RADIO_BUTTON_CHECKED,color=color,size=28)
        out=ft.Semantics(container=True,exclude_semantics=True,label='Conectar saída de '+stage['name'],button=True,on_tap=output,content=out)
        def moved(e):
            if self.writable and hasattr(self.ui,'schedule_save'):self.ui.schedule_save()
        header=ft.GestureDetector(on_tap=select,on_double_tap=configure,on_pan_start=begin,on_pan_update=move,on_pan_end=moved,
            drag_interval=32,
            mouse_cursor=ft.MouseCursor.MOVE,content=ft.Container(width=flow.NODE_WIDTH-4,height=64,padding=12,bgcolor=color,border_radius=ft.BorderRadius.only(top_left=14,top_right=14),
            content=ft.Column([ft.Text(TITLES[stage['operation']][2].upper(),size=10,color='#FFFFFF'),stage_control(ft.Text(stage['name'],size=14,color='#FFFFFF',weight=ft.FontWeight.W_600,max_lines=1,overflow=ft.TextOverflow.ELLIPSIS),stage)],spacing=4)))
        rows=[ft.Row([ft.Text('Saída',size=12,color=color,expand=True),out],spacing=0,height=34)]
        ports=self._ports.get(stage['id'])
        if ports is None:ports=flow.input_ports(stage)
        for port in ports:
            field=port['field']
            async def accept(e,field=field):
                source=self.drag_source(e,'flow-link')
                if source is not None:await self.link(source,stage['id'],field)
            async def click(e,field=field):
                if self.pending: await self.link(self.pending,stage['id'],field)
                else: await configure(e)
            linked=field in stage.get('bindings',{})
            dot=ft.DragTarget(group='flow-link',on_accept=accept,content=icon_button(icon=ft.Icons.LINK if linked else ft.Icons.ADD_CIRCLE_OUTLINE,
                icon_color=color,tooltip='Entrada · '+port['label']+' · '+stage['name'],disabled=not self.writable,on_click=click))
            dot=ft.Semantics(container=True,exclude_semantics=True,label='Entrada · '+port['label']+' · '+stage['name'],button=True,on_tap=click,content=dot)
            async def unlink(e,field=field): self.remember(); flow.disconnect(stage,field); self.changed()
            rows.append(ft.Row([dot,ft.Text(port['label'],size=11,expand=True),icon_button(icon=ft.Icons.LINK_OFF,icon_size=16,tooltip='Desconectar '+port['label'],on_click=unlink,disabled=not self.writable) if linked else ft.Container(width=30)],height=34,spacing=0))
        issues=self._issues.get(stage['id'])
        if issues is None:issues=flow.stage_issues(stage)
        labels=self._labels.get(stage['id'])
        if labels is None:labels=self._input_labels(stage)
        # Roboto covers the path separator without requesting a remote symbol
        # font on every graph repaint in offline/web installations.
        display_labels=[[Data(part.replace(' → ',' / ')) if isinstance(part,Data) else part for part in label]
                        for label in labels]
        def listed(separator):
            written=[]
            for label in display_labels:
                if written:written.append(Data(separator))
                written.extend(label)
            return written
        from .runtime_messages import session_language
        language=session_language(self.ui)
        summary=runtime_message(ft.Text(size=10,max_lines=2,overflow=ft.TextOverflow.ELLIPSIS),
            language,'Entradas: ',*(listed('; ') if labels else ['Nenhuma / coleta própria']))
        runtime_message(summary,language,*listed('\n'),attribute='tooltip')
        rows.append(ft.Container(height=34,padding=ft.Padding.only(left=8,right=8),content=summary))
        rows.append(ft.Row([ft.Icon(ft.Icons.ERROR_OUTLINE if issues else ft.Icons.CHECK_CIRCLE_OUTLINE,size=14,color='#D97706' if issues else color),
            ft.Text(issues[0] if issues else 'Resultados fornecidos · concluído' if stage.get('provided_results') else 'Pronto para executar',size=10,expand=True),
            icon_button(icon=ft.Icons.INFO_OUTLINE,icon_size=18,tooltip='Informações do bloco',on_click=information),
            icon_button(icon=ft.Icons.INSIGHTS,icon_size=18,tooltip='Resultados de '+stage['name'],on_click=results),
            icon_button(icon=ft.Icons.TUNE,icon_size=18,tooltip='Configurar '+stage['name'],on_click=configure)],height=32,spacing=4))
        node=ft.Container(left=pos['x'],top=pos['y'],width=flow.NODE_WIDTH,data=stage['id'],
            border=ft.Border.all(2,color if self.ui.selected==stage['id'] else '#DDE5F0'),border_radius=16,bgcolor='#FFFFFF',
            content=ft.Column([header,ft.Container(ft.Column(rows,spacing=0),padding=ft.Padding.symmetric(horizontal=8))],spacing=0))
        def bind_stage(current,position):
            nonlocal stage
            stage=current;pos.update(position)
            if node.left!=position['x']:node.left=position['x']
            if node.top!=position['y']:node.top=position['y']
        node._bind_stage=bind_stage
        return node
    async def select_from_menu(self,e):
        self.select_stage(self.selection.value)
    async def configure_selected(self,e):
        if self.ui.selected: await self.ui.guard(lambda:self.ui.open_stage_dialog(self.ui.selected))
        else: self.ui.notify('Selecione um bloco para configurar.')
    async def keyboard(self,e):
        if not self.writable or self.ui.current is None or self.ui.tab!='Pipeline' or getattr(self.ui,'editing_stage',False) or getattr(self,'typing',False): return
        if e.key=='Escape': self.pending=None; self.active_drag=None; self.status.value='Conexão cancelada.'; self.ui.page.update(self.status)
        elif e.ctrl and e.key.lower()=='z': await (self.redo(e) if e.shift else self.undo(e))
        elif e.ctrl and e.key.lower()=='y': await self.redo(e)
        elif e.key=='Delete': await self.delete(e)
    async def link(self,source,target,field):
        if not self.writable: return
        before=copy.deepcopy(self.stages)
        try: flow.connect(self.stages,source,target,field)
        except ValueError as exc:
            self.pending=None
            self.status.value=str(exc)
            self.ui.notify(str(exc)); return
        self.pending=None
        if self.stages==before:
            # Repeating an existing connection changes nothing: no duplicated
            # edge, no empty undo step and no autosave.
            self.status.value='Esta conexão já existe.'
            self.ui.page.update(self.status); return
        self.history.append(before); self.history=self.history[-50:]; self.future.clear()
        self.status.value='Conexão criada. A execução respeitará as dependências.'; self.changed()
    def show_information(self,stage):
        from .block_help import block_information
        from .action_help import show_help
        description,inputs,outputs,note=block_information(stage)
        paragraphs=[description,'O que recebe',*inputs,'O que fornece',*outputs]
        body=[ft.Text(description,size=14),ft.Text('O que recebe',weight=ft.FontWeight.W_600),
            *[ft.Text(value,size=14) for value in inputs],ft.Text('O que fornece',weight=ft.FontWeight.W_600),
            *[ft.Text(value,size=14) for value in outputs]]
        if note:body.append(ft.Text(note,size=14));paragraphs.append(note)
        show_help(self.ui,TITLES[stage['operation']][0],body,paragraphs)
    async def drop(self,e):
        if self.writable:
            operation=self.drag_source(e,'stage-library')
            if operation is not None:await self.add(operation,e.local_position.x,e.local_position.y)
    def blocked_operations(self):
        """Blocks this machine cannot run, by the reason to show for each.

        Resolved once per view, not once per frame: the answer reads the file
        system. An engine installed while the editor is open appears when the
        pipeline is reopened, which is the same moment the environment report
        would start naming it.
        """
        from biomolexplorer.gnina_install import available
        # Both getattr calls are deliberate: a shell without a service at all,
        # and a service without the field, must both reach the engine lookup
        # instead of raising where the error would be swallowed.
        if available(getattr(getattr(self.ui,'service',None),'gnina_path',None)):
            return {}
        # getattr, not attribute access: a service or shell that does not carry
        # the renderer must close the block anyway. Reading it directly is the
        # bug #135 shipped, where an AttributeError was swallowed and a whole
        # preset disappeared without a word.
        render=getattr(self.ui,'message',None)
        return {operation:(render(key) if render else key) for operation,key in ENGINE_BLOCKED.items()}
    async def add(self,operation,x=None,y=None):
        if not self.writable: return
        # The palette closes the block, the guided flow skips it and the preset
        # is not offered; this refuses it anyway, because three doors that each
        # check are three chances to forget one.
        blocked=self.blocked_operations()
        if operation in blocked:
            self.ui.notify(blocked[operation]); return
        if len(self.stages)>=100:
            self.ui.notify('Um pipeline pode conter até 100 blocos.'); return
        self.remember(); stage=new_stage(operation)
        if hasattr(self.ui,'tr'):stage['name']=self.ui.tr(stage['name'])
        if operation=='docking_dock6' and self.ui.service.dock6_path: stage['parameters']['dock6_app_path']=str(self.ui.service.dock6_path)
        if operation in ('docking_gnina','gnina_rescoring') and getattr(self.ui.service,'gnina_path',None): stage['parameters']['gnina_path']=str(self.ui.service.gnina_path)
        stage['position']=self.visible_position(stage) if x is None or y is None else flow.available_position(self.stages,stage,x,y)
        self.stages.append(stage); self.ui.selected=stage['id']; self.changed()
    async def undo(self,e):
        if self.writable and self.history:
            self.future.append(copy.deepcopy(self.stages)); self.ui.current['pipeline']=self.history.pop(); self.changed()
    async def redo(self,e):
        if self.writable and self.future:
            self.history.append(copy.deepcopy(self.stages)); self.ui.current['pipeline']=self.future.pop(); self.changed()
    async def delete(self,e):
        if self.writable and self.ui.selected: self.remember(); flow.remove(self.stages,self.ui.selected); self.ui.selected=None; self.changed()
    async def duplicate(self,e):
        stage=self.ui.selected_stage()
        if self.writable and stage:
            if len(self.stages)>=100:
                self.ui.notify('Um pipeline pode conter até 100 blocos.'); return
            self.remember(); clone=copy.deepcopy(stage); clone['id']=uuid4().hex; clone['name']+=' (cópia)'; pos=flow.position(stage); clone['position']=flow.available_position(self.stages,clone,pos['x']+flow.COLUMN_SPACING,pos['y'])
            clone.pop('block_id',None)
            self.stages.append(clone); self.ui.selected=clone['id']; self.changed()
    async def arrange(self,e):
        if self.writable: self.remember(); flow.arrange(self.stages); self.changed()
    async def zoom_in(self,e): await self.viewer.zoom(1.2)
    async def zoom_out(self,e): await self.viewer.zoom(.8)
    async def reset(self,e): await self.viewer.reset()
    async def export_png(self,e):
        from .pipeline_png import render_pipeline
        import re
        project=self.ui.current;token=self.ui.token
        mode=getattr(getattr(e,'control',None),'data',None) or 'structural'
        if mode not in ('structural','scientific'):return
        stages=copy.deepcopy(self.stages)
        async def action():
            data=await self.ui.call(render_pipeline,stages,self.ui.tr,mode)
            current=self.ui.current
            same_project=current and (current.get('id')==project['id'] if project.get('id') else current is project)
            if self.ui.token==token and same_project:
                name=re.sub(r'[^\w.-]+','_',str(project.get('name') or 'pipeline'),flags=re.UNICODE).strip('._') or 'pipeline'
                suffix='estrutural' if mode=='structural' else 'cientifico'
                await save_file(self.ui,file_name=f'{name}_{suffix}.png',src_bytes=data)
        await self.ui.guard(action)
    async def export_experimental_report(self,e):
        from biomolexplorer.experimental_report import build_report,build_report_preview
        from .branding import logo
        from .feedback import close_dialog
        from .runtime_messages import session_language
        from .localization import Translator
        project=self.ui.current;token=self.ui.token
        if getattr(self.ui,'_experimental_report_busy',False):
            self.ui.notify('O relatório já está sendo preparado. Aguarde a conclusão.')
            return
        def valid():
            current=self.ui.current
            return self.ui.token==token and current and current.get('id')==project['id']
        async def action():
            self.ui._experimental_report_busy=True
            try:preview=await self.ui.call(build_report_preview,self.ui.store,token,project['id'])
            finally:self.ui._experimental_report_busy=False
            if not valid():return
            language=session_language(self.ui);tr=Translator(language)
            # Each dialog owns one document snapshot. No cross-project cache or
            # result reads on opening; figures are generated only on export.
            report=None
            async def document():
                nonlocal report
                if not valid():return None
                if report is None:
                    result=await self.ui.call(build_report,self.ui.store,token,project['id'],language)
                    if not valid():return None
                    report=result
                return report
            async def export(kind):
                if getattr(self.ui,'_experimental_export_busy',False):
                    self.ui.notify('Uma exportação do relatório já está em andamento.');return
                self.ui._experimental_export_busy=True
                try:
                    result=await document()
                    if result is None:return
                    from biomolexplorer.experimental_report import public_report,report_docx,report_pdf,printable_file
                    if kind=='print':
                        path=await self.ui.call(printable_file,self.ui.store,result,language)
                        if not valid():return
                        url='/experimental-reports/'+path.name if getattr(self.ui.page,'web',False) else path.as_uri()
                        await ft.UrlLauncher().launch_url(url,mode=ft.LaunchMode.EXTERNAL_APPLICATION,web_only_window_name='_blank')
                    else:
                        if kind=='json':data=await self.ui.call(lambda:json.dumps(public_report(result),ensure_ascii=False,indent=2,allow_nan=False).encode())
                        elif kind=='docx':data=await self.ui.call(report_docx,result,language)
                        else:data=await self.ui.call(report_pdf,result,language)
                        if valid():await save_file(self.ui,file_name='experimental-report.'+kind,src_bytes=data)
                finally:self.ui._experimental_export_busy=False
            async def download(e):await self.ui.guard(lambda:export(e.control.data))
            async def print_report(e):await self.ui.guard(lambda:export('print'))
            cards=[('Blocos',len(preview['pipeline'])),('Execuções',preview['document_scope']['execution_count']),
                ('Artefatos',preview['document_scope']['artifact_count'])]
            overview=ft.ResponsiveRow([ft.Container(col={'xs':6,'md':4},padding=14,bgcolor='#F4F7FF',border_radius=12,
                content=ft.Column([ft.Text(tr(label),size=11,color='#52637A'),ft.Text(str(value),size=24,weight=ft.FontWeight.W_700,color='#091D48')],spacing=2)) for label,value in cards],spacing=12,run_spacing=12)
            stage_rows=[ft.Container(padding=12,border=ft.Border.only(bottom=ft.BorderSide(1,'#E7ECF5')),
                content=ft.Row([ft.Text(stage.get('block_id') or str(index+1),width=90,weight=ft.FontWeight.W_600,color='#2552E8'),
                    ft.Column([stage_control(ft.Text(stage.get('name') or stage.get('operation'),weight=ft.FontWeight.W_600),stage),
                        verbatim(ft.Text(stage.get('operation',''),size=11,color='#52637A'))],spacing=2,expand=True)]))
                for index,stage in enumerate(preview['pipeline'][:20])]
            contents=[verbatim(ft.Text(preview['project'].get('description'),size=12,color='#42526E')) if preview['project'].get('description') else
                ft.Text(tr('Registro do fluxo científico e de sua reprodutibilidade.'),size=12,color='#42526E'),overview,
                ft.Text('Pipeline',size=17,weight=ft.FontWeight.W_600,color='#2552E8'),*stage_rows,
                ft.Text(tr('Os documentos completos são preparados ao baixar ou imprimir, com parâmetros, proveniência, métricas e figuras disponíveis. A primeira exportação é reutilizada enquanto esta prévia estiver aberta.'),size=11,color='#52637A',italic=True)]
            dialog=ft.AlertDialog(modal=True,
                title=ft.Row([logo(48),ft.Column([
                    verbatim(ft.Text(preview['project']['name']+' — '+tr('Relatório Experimental Reprodutível'),size=20,weight=ft.FontWeight.W_700,color='#091D48')),
                    ft.Text(preview['generated_at'],size=12,color='#52637A')],spacing=2,expand=True)],spacing=14),
                content=ft.Container(bgcolor='#FFFFFF',padding=ft.Padding.symmetric(horizontal=34,vertical=28),
                    border=ft.Border.all(1,'#DCE4F3'),border_radius=4,
                    content=ft.Column(contents,scroll=ft.ScrollMode.AUTO,spacing=22),width=780,height=560),
                actions=[ft.Button(tr('Imprimir'),icon=ft.Icons.PRINT,on_click=print_report),
                    ft.PopupMenuButton(content=ft.Row([ft.Icon(ft.Icons.DOWNLOAD),ft.Text(tr('Baixar'))],spacing=8),
                        tooltip=tr('Escolher formato do relatório'),items=[ft.PopupMenuItem(content=ft.Text(label),data=kind,on_click=download)
                            for kind,label in [('docx','DOCX'),('pdf','PDF'),('json','JSON')]]),
                    ft.TextButton(tr('Fechar'),on_click=lambda event:close_dialog(self.ui.page,dialog))])
            self.ui.page.show_dialog(dialog)
        await self.ui.guard(action)
    def build(self,include_library=True):
        built=getattr(self,'_built_view',None)
        if built and built[0]==include_library:return built[1]
        if not hasattr(self.ui,'sidebar_expanded'):self.ui.sidebar_expanded={}
        palette=[]; items=[]; sections=[]
        blocked=self.blocked_operations()
        for category in COLORS:
            blocks=[]
            for operation,(title,help_,group) in TITLES.items():
                if operation=='expand_similar_compounds':continue # Retain legacy pipelines, offer the independent PubChem block.
                if group!=category: continue
                async def add(e,op=operation): await self.add(op)
                async def information(e,op=operation):self.show_information(new_stage(op))
                closed=operation in blocked
                # A closed block keeps its information button: the only way to
                # learn what it would do, and why it cannot be used, is to read it.
                blocks.append(ft.Container(padding=8,bgcolor='#F4F6F9' if closed else '#FFFFFF',border_radius=10,border=ft.Border.all(1,'#E2E8F0'),tooltip=blocked[operation] if closed else help_,content=ft.Row([ft.Draggable(group='stage-library',data=operation,on_drag_start=self.drag_started,max_simultaneous_drags=0 if closed or not self.writable else 1,
                    content_feedback=ft.Container(ft.Text(title,color='#FFFFFF'),bgcolor=COLORS[category],padding=16,border_radius=12),
                    content=ft.Container(width=126,padding=4,content=ft.Row([ft.Icon(ft.Icons.LOCK_OUTLINE if closed else ft.Icons.DRAG_INDICATOR,size=16,color='#94A3B8' if closed else COLORS[category]),ft.Text(title,size=12,expand=True,color='#94A3B8' if closed else None)],spacing=4))),
                    icon_button(icon=ft.Icons.INFO_OUTLINE,icon_size=18,tooltip='Informações do bloco',on_click=information),
                    icon_button(icon=ft.Icons.ADD,icon_size=18,tooltip=blocked[operation] if closed else 'Adicionar '+title,on_click=add,disabled=not self.writable or closed)],spacing=0)))
                items.append((title,blocks[-1]))
            section=ft.ExpansionTile(title=ft.Text(category,size=13,color=COLORS[category],weight=ft.FontWeight.W_600),
                controls=blocks,expanded=self.ui.sidebar_expanded.get('library-'+category,False),maintain_state=True,dense=True,min_tile_height=44,
                shape=ft.RoundedRectangleBorder(radius=10,side=ft.BorderSide(0,ft.Colors.TRANSPARENT)),
                collapsed_shape=ft.RoundedRectangleBorder(radius=10,side=ft.BorderSide(0,ft.Colors.TRANSPARENT)),
                tile_padding=ft.Padding.symmetric(horizontal=4,vertical=4),controls_padding=ft.Padding.only(bottom=8),
                expanded_cross_axis_alignment=ft.CrossAxisAlignment.STRETCH,
                icon_color=COLORS[category],collapsed_icon_color=COLORS[category])
            def category_changed(e,key='library-'+category,section=section):
                section.expanded=str(e.data).lower()=='true'
                self.ui.sidebar_expanded[key]=section.expanded
            section.on_change=category_changed
            sections.append(section);palette.append(section)
        search=ft.TextField(label='Buscar etapa',text_size=12)
        expanded_before_search=None
        def filter_palette(e):
            nonlocal expanded_before_search
            query=(search.value or '').strip().casefold()
            if query and expanded_before_search is None:
                expanded_before_search=[section.expanded for section in sections]
            for title,item in items: item.visible=query in (self.ui.tr(title) if hasattr(self.ui,'tr') else title).casefold()
            for index,section in enumerate(sections):
                section.visible=any(item.visible for item in section.controls)
                if query:section.expanded=section.visible
                elif expanded_before_search is not None:section.expanded=expanded_before_search[index]
            if not query:expanded_before_search=None
            self.ui.page.update(self.library)
        search.on_change=filter_palette
        search.on_focus=lambda e:setattr(self,'typing',True)
        search.on_blur=lambda e:setattr(self,'typing',False)

        bar=ft.Row([icon_button(icon=icon,tooltip=label,on_click=handler,disabled=disabled) for icon,label,handler,disabled in [
            (ft.Icons.UNDO,'Desfazer',self.undo,not self.writable),(ft.Icons.REDO,'Refazer',self.redo,not self.writable),
            (ft.Icons.CONTENT_COPY,'Duplicar bloco',self.duplicate,not self.writable),(ft.Icons.DELETE_OUTLINE,'Excluir bloco',self.delete,not self.writable),
            (ft.Icons.AUTO_FIX_HIGH,'Organizar blocos',self.arrange,not self.writable),(ft.Icons.ZOOM_IN,'Ampliar',self.zoom_in,False),
            (ft.Icons.ZOOM_OUT,'Reduzir',self.zoom_out,False),(ft.Icons.CENTER_FOCUS_STRONG,'Redefinir visão',self.reset,False),
            (ft.Icons.SCIENCE_OUTLINED,'Emitir relatório experimental reprodutível',self.export_experimental_report,False)]],spacing=0)
        report=bar.controls.pop()
        screenshot=ft.PopupMenuButton(
            content=ft.Icon(ft.Icons.PHOTO_CAMERA_OUTLINED),
            tooltip='Exportar imagem do pipeline',
            items=[ft.PopupMenuItem(content=ft.Text('Modelo Estrutural'),data='structural',on_click=self.export_png),
                ft.PopupMenuItem(content=ft.Text('Modelo Científico'),data='scientific',on_click=self.export_png)])
        bar.controls.extend([screenshot,report])
        from .action_help import show_action_help
        bar.controls.append(icon_button(icon=ft.Icons.INFO_OUTLINE,tooltip='Controles do canvas',
            on_click=lambda e:show_action_help(self.ui,'canvas')))
        self.library=ft.Column([ft.Text('Biblioteca de etapas',size=14,weight=ft.FontWeight.W_600),search,
            ft.Text('Arraste ou use + para adicionar.',size=11,color='#64748B'),*palette],tight=True,spacing=10)
        canvas_panel=ft.Container(self.viewer,expand=True,bgcolor='#F5F7FC',border_radius=14,
            border=ft.Border.all(1,'#DDE5F0'))
        workspace=ft.Row([ft.Container(width=250,padding=14,bgcolor='#F8FAFC',border_radius=14,
            content=ft.Column([self.library],scroll=ft.ScrollMode.AUTO)),canvas_panel],expand=True,spacing=14,
            vertical_alignment=ft.CrossAxisAlignment.STRETCH) if include_library else canvas_panel
        # Let each action wrap; a nested unbroken bar hides trailing exports.
        view=ft.Column([ft.Row([self.selection,
            ft.Button('Configurar seleção',icon=ft.Icons.TUNE,on_click=self.configure_selected),
            *bar.controls],wrap=True,spacing=12),
            self.status,workspace],expand=True,spacing=8)
        self._built_view=(include_library,view)
        return view
