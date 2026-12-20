"""Multiple typed sources and completed-result uploads in guided block forms."""
import copy
import flet as ft
from biomolexplorer.artifact_choices import logical_path, matches_selector
from biomolexplorer.bindings import sources, pack
from biomolexplorer.flow import INPUTS, EXTERNAL_INPUTS, compatible, input_types
from biomolexplorer.input_validation import contract, output_kind
from biomolexplorer.docking_inputs import target_input, prepared_receptor, preferred_receptors, ligand_input_file
from .localization import verbatim, stage_control


class InputEditor:
    def __init__(self,ui,stage,field,assets,writable):
        self.ui,self.stage,self.field,self.assets,self.writable=ui,stage,field,assets,writable
        self.docking_catalog=getattr(ui,'docking_catalog',None)
        self.is_target=target_input(stage,field['name'])
        self.is_ligand=stage['operation'] in ('docking_vina','docking_dock6','docking_gnina','prepare_structures') and field['name']=='base_selected_mols'
        self.rows=[]
        self.selection=None
        self.selection_signature=None
        self.selection_box=ft.Column(spacing=12)
        self.compound_fields={}
        self.entity_fields={}
        self.reference_metadata={}
        self.on_change=None
        self.box=ft.Column(spacing=24)
        self.value=stage['parameters'].get(field['name'])
        self.expected=input_types(stage,field['name']) or EXTERNAL_INPUTS.get(stage['operation'],{}).get(field['name'],{'other'})
        group=stage.get('bindings',{}).get(field['name'])
        self.initial_references=copy.deepcopy(sources(group)) if group else []
        seen=set()
        for reference in self.initial_references or [{}]:
            identity=(reference.get('stage'),reference.get('asset'))
            if identity in seen and hasattr(ui,'artifact_items'):continue
            seen.add(identity);self.add(reference)
        if self.value and not group:self.rows[0][0].value='configured-path'
        self.control=ft.Column([ft.Text(field['label'],size=16,weight=ft.FontWeight.W_600),
            self.selection_box,self.box,ft.Row([ft.TextButton('Adicionar entrada',icon=ft.Icons.ADD,on_click=self.append,disabled=not writable),
                ft.TextButton('Enviar meus arquivos',icon=ft.Icons.UPLOAD_FILE,on_click=self.upload,disabled=not writable)],wrap=True),
            ft.Text('Use a opção de processamento do bloco para manter os arquivos separados ou mesclar as entradas.',size=12,color='#64748B'),
            ft.Text('Selecione um complexo PDB ou reutilize um receptor preparado. Escolha os compostos ou resultados de docking em “Compostos selecionados”.'
                if stage['operation'] in ('docking_vina','docking_dock6','docking_gnina') else 'Selecione targets PDB e poses de ligantes para o Amber Score.' if stage['operation']=='dynamics_dock6' else '\n'.join(contract(k,'graphs' if stage['operation']=='graphs' else None)
                for k in sorted(self.expected) if k!='chembl'),size=12,color='#64748B')],spacing=18,data='input')
        self.refresh_selection(self.initial_references)

    def refresh_selection(self, references=None):
        signature=[(source.value,selector.value,self.entity_fields.get(id(source)).value if id(source) in self.entity_fields else '') for source,selector,_ in self.rows]
        if signature==self.selection_signature:
            if self.selection:
                for _,selector,_ in self.rows:selector.visible=False
            return
        refs=references if references is not None else self.connection_references()
        if references is None and self.selection:
            previous=self.selection.selected_references(self.selection.rows[self.field['name']],validate=False)
            selected_origins={(r.get('stage'),r.get('asset')) for r in previous}
            connected={(r.get('stage'),r.get('asset')) for r in refs}
            refs=[r for r in previous if (r.get('stage'),r.get('asset')) in connected]+[r for r in refs if (r.get('stage'),r.get('asset')) not in selected_origins]
        self.selection_signature=signature
        if not hasattr(self.ui,'artifact_items'):return
        items=self.ui.artifact_items
        completed=[items[r['stage']] for r in refs if 'stage' in r and r['stage'] in items]
        explicit=any(r.get('selector','auto')!='auto' for r in refs)
        self.selection=None;self.selection_box.controls=[]
        self.box.visible=True
        if not refs or not (completed or explicit):return
        from .file_selection import FileSelection
        candidate=copy.deepcopy(self.stage)
        candidate['bindings']={self.field['name']:pack(refs)}
        pending={'configuration':candidate,'name':candidate['name']}
        catalog=getattr(self.ui,'pubchem_references' if self.stage['operation']=='retrieve_pubchem' else 'docking_compounds',{})
        compound_references={path:values for mapping in catalog.values() for path,values in mapping.items()}
        for origin,mapping in catalog.items():
            if origin.startswith('asset:'):compound_references[origin]={code:label for values in mapping.values() for code,label in values.items()}
        def file_actions(item,path):
            if self.stage['operation']=='dynamics_dock6':
                async def preview(e):
                    async def action():
                        selected=await self.ui.call(self.ui.store.asset_path,self.ui.token,self.ui.current['id'],item['asset_id']) if item.get('asset_id') else path
                        await self.ui.preview_artifact(self.ui.current['id'],str(selected))
                    await self.ui.guard(action)
                return [ft.IconButton(ft.Icons.VIEW_IN_AR,tooltip='Visualizar',on_click=preview)]
            if self.stage['operation']!='redocking' or item.get('operation')!='retrieve_structures' or not item.get('run_id'):return []
            from .stage_results import StageResults
            from .pdb_results import PDBActions
            results=StageResults(self.ui,self.ui.current['id'],item['run_id'],item,self.writable)
            def saved(file,review):
                if self.selection:
                    self.selection.apply_pdb_reviews({file['path']:review})
                getattr(self.ui,'pdb_review_states',{}).update({file['path']:review})
                code=review['pdb_id']
                records=getattr(self.ui,'redocking_records',{})
                for producer in getattr(self.ui,'artifact_items',{}).values():
                    if file['path'] not in producer.get('artifacts',[]):continue
                    origin='stage:'+producer['id']
                    current=[r for r in records.get(origin,[]) if r[0].upper()!=code.upper()]
                    current.extend([code,r['LIGAND'],int(r['RESNUM']),r['CHAIN'],review.get('resolution')]
                        for r in review['ligands'])
                    records[origin]=current
                if self.on_change:self.on_change()
            return PDBActions(results,self.writable,on_saved=saved).actions({'name':path.name,'path':str(path)})
        self.selection=FileSelection({'stages':completed},pending,self.assets,page=self.ui.page,writable=self.writable,
            compound_references=compound_references,file_actions=file_actions)
        self.selection.apply_pdb_reviews(getattr(self.ui,'pdb_review_states',{}))
        self.selection.pickers[self.field['name']].on_change=lambda:self.on_change() if self.on_change else None
        self.selection_box.controls=[self.selection.pickers[self.field['name']].control]
        if self.stage['operation'] in ('docking_vina','docking_dock6','docking_gnina'):
            self.box.visible=False
        for _,selector,_ in self.rows:selector.visible=False

    def connection_references(self):
        refs=[]
        for source,selector,_ in self.rows:
            if source.value and source.value!='configured-path':
                kind,identifier=source.value.split(':',1)
                ref={kind:identifier,'selector':selector.value or 'auto'}
                if kind=='stage':ref.update(copy.deepcopy(self.reference_metadata.get(id(source),{})))
                if kind=='stage':
                    from biomolexplorer.artifact_contracts import output_port
                    producer=next((stage for stage in self.ui.current['pipeline'] if stage['id']==identifier),None)
                    port=output_port(producer['operation'],self.expected) if producer else None
                    if port:ref['output_port']=port
                entity=self.entity_fields.get(id(source))
                if entity and entity.value:
                    from biomolexplorer.semantic_references import parse_selection
                    ref['selection']=parse_selection(entity.value)
                compound=self.compound_fields.get(id(source))
                if compound and compound.value:ref['compound_id']=compound.value
                refs.append(ref)
        return refs

    def semantic_port(self,source):
        if not source.value or not source.value.startswith('stage:'):return None
        identifier=source.value.split(':',1)[1]
        saved=self.reference_metadata.get(id(source),{}).get('output_port')
        if saved:return saved
        from biomolexplorer.artifact_contracts import output_port
        producer=next((stage for stage in self.ui.current['pipeline'] if stage['id']==identifier),None)
        return output_port(producer['operation'],self.expected) if producer else None

    def update_entity_hint(self,source):
        """Offer the component filter only where the producer records components."""
        entity=self.entity_fields.get(id(source))
        if entity is None:return
        producer=next((s for s in self.ui.current['pipeline'] if source.value=='stage:'+s['id']),None)
        graphs=bool(producer and producer['operation']=='graphs')
        entity.hint_text=('Ex.: component:2 para enviar um componente da rede, ou CHEMBL25, CHEMBL120'
                          if graphs else 'Ex.: pdb:4M0E, chain:A ou CHEMBL25, CHEMBL120')
        entity.helper=('O número do componente é o da tabela de componentes da rede. Use o resultado do grafo completo, que registra o componente de cada composto.'
                       if graphs else None)

    def update_semantic_controls(self,source,selector,port_label,mode):
        self.update_entity_hint(source)
        port=self.semantic_port(source)
        selector.visible=not bool(port)
        port_label.value=('Saída científica: '+port+' · disponível após executar o bloco produtor'
                          if port else 'Origem legada: selecione o resultado físico compatível')
        port_label.color='#0F766E' if port else '#B45309'
        port_label.visible=bool(source.value and source.value!='configured-path')
        mode.visible=bool(port)

    def source_options(self):
        options=[ft.DropdownOption(key='',text='Conectar no canvas / selecionar arquivo')]
        options += [stage_control(ft.DropdownOption(key='stage:'+s['id'],text=s['name']),s,'text') for s in self.ui.current['pipeline'] if compatible(s,self.stage,self.field['name'])]
        preferred=set(preferred_receptors(a['name'] for a in self.assets if prepared_receptor(a['name'])))
        selected_assets={r.get('asset') for r in self.initial_references if r.get('asset')}
        from biomolexplorer.flow import artifact_types
        def accepted_asset(asset):
            if self.stage['operation']=='dynamics_dock6':
                from pathlib import Path
                formats={'.pdb'} if self.field['name']=='base_input_path' else {'.csv','.mol2','.pdbqt','.sdf'}
                typed=bool(artifact_types({asset['kind']}) & self.expected)
                legacy=asset['kind']=='other' and asset['id'] in selected_assets
                return Path(asset['name']).suffix.lower() in formats and (typed or legacy)
            return bool(artifact_types({asset['kind']}) & self.expected) or asset['kind']=='other' and self.stage['operation']!='graphs'
        options += [verbatim(ft.DropdownOption(key='asset:'+a['id'],text=a['name'])) for a in self.assets
            if (not self.is_target or not prepared_receptor(a['name']) or a['name'] in preferred or a['id'] in selected_assets)
            and accepted_asset(a)
            and (self.stage['operation'] in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') or not self.is_target or prepared_receptor(a['name']))
            and (not self.is_ligand or ligand_input_file(a['name']))
            and (self.stage['operation'] not in ('docking_vina','docking_dock6','docking_gnina') or self.field['name']!='base_input_path'
                 or prepared_receptor(a['name']) or a['kind']=='structures' and a['name'].endswith('.pdb') and a['name'].count('.')==1)]
        if self.value:options.append(ft.DropdownOption(key='configured-path',text='Pasta configurada'))
        return options

    def mixed_receptor_source(self,value):
        if self.stage['operation'] not in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') or self.field['name']!='base_input_path' or not value or not value.startswith('stage:'):return False
        from biomolexplorer.flow import output_types
        origin=next((s for s in self.ui.current['pipeline'] if s['id']==value.split(':',1)[1]),None)
        return bool(origin and origin['operation']=='import_results' and {'structures','prepared_structures'}<=output_types(origin))

    def prepared_source(self,value,selector=None):
        if self.stage['operation'] not in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') or self.field['name']!='base_input_path':return self.is_target
        if self.mixed_receptor_source(value) and selector and selector!='auto':return prepared_receptor(selector)
        if value and value.startswith('stage:'):
            from biomolexplorer.flow import output_types
            origin=next((s for s in self.ui.current['pipeline'] if s['id']==value.split(':',1)[1]),None)
            return bool(origin and 'prepared_structures' in output_types(origin))
        if value and value.startswith('asset:'):
            return any(a['id']==value.split(':',1)[1] and prepared_receptor(a['name']) for a in self.assets)
        return bool(value=='configured-path' and self.stage['parameters'].get('receptor_prepared',False))

    def selectors(self,value):
        if self.stage['operation']=='dynamics_dock6':
            # Physical files are chosen by the paginated picker. This hidden
            # legacy dropdown must not materialize thousands of pose options.
            saved={ref.get('selector','auto') for ref in self.initial_references
                if value=='stage:'+ref.get('stage','')}
            return [ft.DropdownOption(key='auto',text='Identificar automaticamente')]+[
                verbatim(ft.DropdownOption(key=name,text=name)) for name in sorted(saved-{'auto'})]
        is_target=self.prepared_source(value)
        names=getattr(self.ui,'artifact_choices',{}).get(value.split(':',1)[1],set()) if value and value.startswith('stage:') else set()
        if is_target and value and value.startswith('stage:') and value.split(':',1)[1] not in getattr(self.ui,'artifact_choices',{}):
            names={ref.get('selector','auto') for ref in sources(self.stage.get('bindings',{}).get(self.field['name'],{}))
                if ref.get('stage')==value.split(':',1)[1]}
        names={logical_path(n) for n in names}
        if self.stage['operation']=='retrieve_zinc':
            from pathlib import Path
            from biomolexplorer.zinc_retrieval import LIST_SUFFIXES
            names={n for n in names if Path(n).suffix.lower() in LIST_SUFFIXES}
        if self.is_ligand:names={n for n in names if ligand_input_file(n) and n.rsplit('/',1)[-1] not in ('pdb_codes.csv','centers.csv')}
        elif self.expected & {'compounds','fingerprints','similarity'}:names={n for n in names if n.endswith('.csv')}
        if self.mixed_receptor_source(value):
            names={n for n in names if prepared_receptor(n) or n.endswith('.pdb') and n.rsplit('/',1)[-1].count('.')==1}
        elif is_target:names=set(preferred_receptors(n for n in names if prepared_receptor(n)))
        if self.stage['operation'] in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') and self.field['name']=='base_input_path' and not is_target:
            names={n for n in names if n.endswith('.pdb') and n.rsplit('/',1)[-1].count('.')==1}
        origin=next((s for s in self.ui.current['pipeline'] if value=='stage:'+s['id']),None)
        item=getattr(self.ui,'artifact_items',{}).get(origin['id']) if origin else None
        from biomolexplorer.artifacts import records
        from biomolexplorer.artifact_naming import human_name
        catalog=records(item) if item else []
        def label(name):
            if origin and origin['operation']=='graphs':
                from biomolexplorer.graph_exports import subset_label
                scope=subset_label(name,getattr(self.ui,'tr',None))
                if scope:return scope+' — '+name
            record=next((r for r in catalog if matches_selector(r['path'],name)),None)
            return human_name(record) if record else name
        return [ft.DropdownOption(key='auto',text='Identificar automaticamente')]+[verbatim(ft.DropdownOption(key=n,text=label(n))) for n in sorted(names)]

    def add(self,reference=None):
        ref=reference or {}
        value='stage:'+ref['stage'] if 'stage' in ref else 'asset:'+ref['asset'] if 'asset' in ref else ''
        source=ft.Dropdown(label=self.field['label'],value=value,options=self.source_options(),disabled=not self.writable)
        self.reference_metadata[id(source)]={key:copy.deepcopy(ref[key]) for key in
            ('output_port','mode','run_id','artifact_id') if key in ref}
        selector=ft.Dropdown(label='Receptor que deseja utilizar' if self.stage['operation'] in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') and self.field['name']=='base_input_path' else 'Resultado usado nesta entrada',value=logical_path(ref.get('selector','auto')),options=self.selectors(value),disabled=not self.writable)
        if selector.value not in {o.key for o in selector.options}:
            if self.is_target:selector.value='auto'
            else:selector.options.append(ft.DropdownOption(key=selector.value,text=selector.value))
        if self.is_target and source.value not in {o.key for o in source.options}:source.value=''
        pinned=bool(ref.get('run_id') and ref.get('artifact_id'))
        mode=ft.Dropdown(label='Vínculo da referência',value=ref.get('mode','current'),disabled=not self.writable,
            options=[ft.DropdownOption(key='current',text='Dinâmica · execução corrente')]+(
                [ft.DropdownOption(key='pinned',text='Fixa · execução histórica')] if pinned else []))
        port_label=ft.Text(size=12)
        def change(e):
            self.reference_metadata[id(source)]={}
            selector.options=self.selectors(source.value);selector.value='auto'
            mode.value='current';self.update_semantic_controls(source,selector,port_label,mode)
            self.changed()
        source.on_select=change
        selector.on_select=lambda e:self.changed()
        source.expand=selector.expand=True
        from .settings_layout import grid
        def mode_changed(e):
            metadata=self.reference_metadata.setdefault(id(source),{})
            metadata['mode']=mode.value
            self.changed()
        mode.on_select=mode_changed
        self.update_semantic_controls(source,selector,port_label,mode)
        input_controls=[grid([source,selector]),port_label,mode]
        from biomolexplorer.semantic_references import selection_text
        entity=ft.TextField(label='Entidades científicas (opcional)',
            hint_text='Ex.: pdb:4M0E, chain:A ou CHEMBL25, CHEMBL120',
            value=selection_text(ref.get('selection')),disabled=not self.writable)
        entity.on_change=lambda e:self.changed()
        self.entity_fields[id(source)]=entity
        self.update_entity_hint(source)
        # Pose validation selects targets and compounds in its own sections;
        # a second, free-text entity filter would compete with them.
        entity.visible=self.stage['operation']!='pose_validation'
        input_controls.append(entity)
        row=ft.Column(input_controls,spacing=20,horizontal_alignment=ft.CrossAxisAlignment.STRETCH)
        if self.stage['operation'] in ('docking_vina','docking_dock6','docking_gnina') and self.is_ligand:
            compound=ft.Dropdown(label='Composto para docking (opcional)',value=ref.get('compound_id',''),
                options=[],disabled=not self.writable,enable_filter=True,enable_search=True)
            from .compound_choice import CompoundChoice
            compound_picker=CompoundChoice(compound,self.ui.page)
            self.compound_fields[id(source)]=compound
            def sync_compounds(reset=False):
                if reset:compound.value=''
                mapping=getattr(self.ui,'docking_compounds',{}).get(source.value,{})
                records={}
                for path,values in mapping.items():
                    if (selector.value=='auto' or source.value and source.value.startswith('asset:')
                            or matches_selector(path,selector.value)):
                        records.update(values)
                compound_picker.set_records(records)
                compound.visible=compound_picker.control.visible=bool(source.value and (source.value.startswith('asset:') or selector.value!='auto'))
                compound.disabled=not self.writable or not records
                compound.helper=None if records else 'Execute a origem para listar os compostos disponíveis.'
            source_version=0
            async def compound_source_changed(e):
                nonlocal source_version
                source_version+=1;version=source_version;origin=source.value
                selector.options=self.selectors(origin);selector.value='auto'
                sync_compounds(True);self.changed()
                if self.docking_catalog:
                    await self.ui.guard(lambda:self.docking_catalog.load(origin))
                    if version!=source_version or not self.docking_catalog.valid():return
                    sync_compounds();self.selection_signature=None;self.changed()
            def compound_file_changed(e):sync_compounds(True);self.changed()
            source.on_select=compound_source_changed
            selector.on_select=compound_file_changed
            compound.on_select=lambda e:self.changed()
            row.controls.append(compound_picker.control)
            sync_compounds()
        item=(source,selector,row)
        def remove(e):
            self.rows.remove(item);self.compound_fields.pop(id(source),None);self.entity_fields.pop(id(source),None)
            self.reference_metadata.pop(id(source),None)
            self.box.controls.remove(row);self.changed()
        row.controls.append(ft.TextButton('Remover entrada',icon=ft.Icons.REMOVE_CIRCLE_OUTLINE,on_click=remove,disabled=not self.writable))
        self.rows.append(item);self.box.controls.append(row)

    def changed(self):
        for source,selector,row in self.rows:
            if self.semantic_port(source):selector.visible=False
            elif not self.selection:selector.visible=True
        self.refresh_selection()
        if self.on_change:self.on_change()
        self.ui.page.update()

    def append(self,e):
        self.add();self.changed();self.box.visible=True;self.ui.page.update()

    async def upload(self,e):
        async def action():
            token,project_id=self.ui.token,self.ui.current['id']
            kind='other' if self.stage['operation'] in ('docking_vina','docking_dock6','docking_gnina') and self.field['name']=='base_input_path' else 'zinc_urls' if self.stage['operation']=='retrieve_zinc' else next(iter(sorted(self.expected-{'chembl'})), 'other')
            # MD accepts pose formats as well as compound tables. Scientific
            # validation and coordinate-preserving conversion run per pair.
            if self.stage['operation']=='dynamics_dock6':kind='receptor_pdb' if self.field['name']=='base_input_path' else 'other'
            ids=await self.ui.pick_uploads(kind,project_id)
            if self.ui.token!=token or not self.ui.current or self.ui.current['id']!=project_id:return
            fresh=await self.ui.call(self.ui.store.assets,token,project_id)
            self.assets[:]=fresh
            if self.stage['operation']=='retrieve_pubchem' or self.is_ligand and self.stage['operation'] in ('docking_vina','docking_dock6','docking_gnina'):
                from biomolexplorer.pubchem_retrieval import reference_choices
                if self.stage['operation']!='retrieve_pubchem':
                    from biomolexplorer.docking_inputs import compound_identifiers as reference_choices
                attribute='pubchem_references' if self.stage['operation']=='retrieve_pubchem' else 'docking_compounds'
                if not hasattr(self.ui,attribute):setattr(self.ui,attribute,{})
                for asset in ids:
                    path=await self.ui.call(self.ui.store.asset_path,token,project_id,asset)
                    getattr(self.ui,attribute)['asset:'+asset]={str(path):await self.ui.call(reference_choices,[path])}
                if self.ui.token!=token or not self.ui.current or self.ui.current['id']!=project_id:return
            for source,_,_ in self.rows:source.options=self.source_options()
            allowed={o.key for o in self.source_options()}
            for asset in ids:
                if not self.is_target or 'asset:'+asset in allowed:self.add({'asset':asset})
            self.changed()
        await self.ui.guard(action)

    def read(self,validate=True):
        if self.selection:
            picker=self.selection.pickers[self.field['name']]
            selected=self.selection.selected_references(self.selection.rows[self.field['name']],validate=validate)
            if selected:return pack(selected)
            if picker.touched:return None
            return pack(self.connection_references())
        if self.stage['operation'] in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') and self.field['name']=='base_input_path':
            modes=[self.prepared_source(source.value,selector.value) for source,selector,_ in self.rows if source.value]
            if any(modes) and not all(modes):
                raise ValueError('Use receptores brutos ou preparados em um mesmo bloco de preparação.')
        for source,selector,_ in self.rows:
            if (source.value and source.value!='configured-path' and self.prepared_source(source.value,selector.value)
                    and (source.value not in {o.key for o in self.source_options()}
                         or selector.value not in {o.key for o in self.selectors(source.value)})):
                raise ValueError('Selecione um receptor preparado para o alvo do docking.')
        return pack(self.connection_references())

    def direct_path(self):
        return self.value if any(c.value=='configured-path' for c,_,_ in self.rows) else None


class ProvidedResults:
    def __init__(self,ui,stage,assets,writable):
        self.ui,self.stage,self.assets,self.writable=ui,stage,assets,writable
        self.kind=output_kind(stage['operation'])
        previous=stage.get('provided_results') or {}
        self.mode=ft.Dropdown(label='Como usar este bloco?',value='provided' if previous else 'execute',disabled=not writable,
            tooltip='Execute com as entradas configuradas ou encaminhe resultados prontos sem executar novamente este bloco.',
            options=[ft.DropdownOption(key='execute',text='Executar com entradas'),
                     ft.DropdownOption(key='provided',text='Usar resultados prontos')])
        self.checks={}
        self.box=ft.Column(spacing=8)
        self.populate(previous.get('asset_ids',[]))
        self.details=ft.Column([ft.Text(contract(self.kind,stage['operation']),size=12,color='#64748B'),self.box,
            ft.TextButton('Enviar resultados prontos',icon=ft.Icons.UPLOAD_FILE,on_click=self.upload,disabled=not writable),
            ft.Text('Este bloco será considerado concluído. O pipeline usa estes arquivos nas etapas seguintes e não executa o cálculo deste bloco.',size=12)],spacing=18,visible=bool(previous))
        def change(e):self.details.visible=self.mode.value=='provided';ui.page.update()
        self.mode.on_select=change
        self.mode.expand=True
        self.control=ft.Column([ft.Row([self.mode]),self.details],spacing=20,data='input',horizontal_alignment=ft.CrossAxisAlignment.STRETCH)

    def populate(self,selected):
        self.checks={a['id']:verbatim(ft.Checkbox(label=a['name'],value=a['id'] in selected,disabled=not self.writable),'label')
            for a in self.assets if a['kind'] in (self.kind,'other','visualization')}
        self.box.controls=list(self.checks.values())

    async def upload(self,e):
        async def action():
            token,project_id=self.ui.token,self.ui.current['id']
            selected=[i for i,c in self.checks.items() if c.value]
            ids=await self.ui.pick_uploads(self.kind,project_id)
            if self.ui.token!=token or not self.ui.current or self.ui.current['id']!=project_id:return
            self.assets[:]=await self.ui.call(self.ui.store.assets,token,project_id)
            self.populate(selected+ids);self.ui.page.update()
        await self.ui.guard(action)

    def read(self):
        if self.mode.value!='provided':return None
        ids=[key for key,c in self.checks.items() if c.value]
        if not ids:raise ValueError('Selecione resultados prontos. Padrão esperado: '+contract(self.kind,self.stage['operation']))
        result={'kind':self.kind,'asset_ids':ids}
        if self.kind in ('structures','prepared_structures'):result['target']=self.stage['parameters'].get('target','MeuAlvo')
        return result
