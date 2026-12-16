"""Inline result exploration, file curation and automatic fingerprint selection."""
import asyncio
import csv
import io
import json
import tempfile
import time
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import AsyncMock, Mock, patch
from uuid import uuid4

from biomolexplorer.catalog import new_stage
from biomolexplorer.fingerprint_selection import generated_kind
from biomolexplorer.pipeline import PipelineService
from biomolexplorer.result_files import ResultFiles
from biomolexplorer.stage_cache import artifact_manifest
from biomolexplorer.workspace import AccessDenied,WorkspaceStore

try:
    import flet as ft
    from biomolexplorer.ui.guided import GuidedForm
    from biomolexplorer.ui.stage_results import StageResults
    from biomolexplorer.ui.file_table import FileTable
except ImportError:
    GuidedForm=StageResults=FileTable=None


class ResultsDisplayTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.store=WorkspaceStore(self.temp.name)
        self.token=self.store.register('Owner','owner@example.org','owner-password')
        self.guest=self.store.register('Guest','guest@example.org','guest-password')
        self.pid=self.store.create_project(self.token,'Results')['id']
        self.rid=uuid4().hex;self.retrieval=new_stage('retrieve_compounds');self.admet=new_stage('admet')
        root=self.store.project_dir(self.pid)/'runs'/self.rid/'artifacts';root.mkdir(parents=True)
        self.compounds=root/'compounds'/'CHEMBL220'/'compounds.csv';self.compounds.parent.mkdir(parents=True)
        self.compounds.write_text('molecule_chembl_id,canonical_smiles\n'+''.join(f'MOL{i},CCO\n' for i in range(31)))
        self.admet_csv=root/'admet.csv'
        self.admet_csv.write_text('molecule_chembl_id,canonical_smiles,TPSA,WLOGP,BBB,HIA,source\n'
            'A,CCO,20,1,BBB+,HIA+,ChEMBL\nB,CCC,10,4,BBB-,HIA+,PubChem\nC,O,150,0,BBB-,HIA-,Imported\n')
        internal=root/'internal.json';internal.write_text('{}')
        stages=[]
        for config,files in [(self.retrieval,[str(self.compounds)]),(self.admet,[str(self.admet_csv),str(internal)])]:
            stages.append(dict(id=config['id'],name=config['name'],operation=config['operation'],configuration=config,
                status='succeeded',artifacts=files,artifact_manifest=artifact_manifest(files)))
        with self.store.connect() as db:
            db.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,?)',(self.rid,self.pid,self.store.user(self.token)['id'],
                'succeeded',json.dumps(stages),time.time(),time.time(),None))
        self.service=ResultFiles(self.store)

    def tearDown(self):self.temp.cleanup()

    def ui(self):
        dialogs=[];saved=[]
        async def call(function,*args,**kwargs):return function(*args,**kwargs)
        async def guard(action):await action()
        async def save_file(**kwargs):saved.append(kwargs)
        return SimpleNamespace(token=self.token,current=self.store.project(self.token,self.pid),store=self.store,
            page=SimpleNamespace(update=lambda:None,show_dialog=dialogs.append,width=1440,height=900),call=call,guard=guard,
            picker=SimpleNamespace(save_file=save_file),dialogs=dialogs,saved=saved,notify=lambda s:None,
            service=SimpleNamespace(dock6_path=None))

    def test_admet_subsets_and_exports_match_selected_points(self):
        self.assertEqual([f['name'] for f in self.service.files(self.token,self.pid,self.rid,self.admet['id'])],['admet.csv'])
        for subset,ids in [('all',{'A','B','C'}),('BBB+',{'A'}),('BBB-',{'B','C'}),('HIA+',{'A','B'})]:
            with self.subTest(subset=subset):
                args=(self.token,self.pid,self.rid,self.admet['id'],str(self.admet_csv),subset)
                model=self.service.admet_model(*args)
                self.assertEqual({n['id'] for n in model['nodes']},ids)
                rows=list(csv.DictReader(io.StringIO(self.service.admet_csv(*args).decode())))
                self.assertEqual({r['molecule_chembl_id'] for r in rows},ids)
                self.assertTrue(all('source' in r for r in rows))
        self.assertTrue(self.service.admet_png(*args).startswith(b'\x89PNG'))

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def second_admet_file(self,rows=None):
        """One more authorized ADMET result in the same block."""
        path=self.admet_csv.parent/'admet_pubchem.csv'
        path.write_text('molecule_chembl_id,canonical_smiles,TPSA,WLOGP,BBB,HIA\n'+(rows if rows is not None else
            'A,CCO,20,1,BBB+,HIA+\nB,CCC,99,2,BBB+,HIA+\nD,CCCC,60,3,BBB+,HIA+\n'))
        run=self.store.get_run(self.token,self.rid);stage=run['stages'][1]
        stage['artifacts'].append(str(path));stage['artifact_manifest']=artifact_manifest(stage['artifacts'])
        with self.store.connect() as db:
            db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),self.rid))
        return str(path)

    def test_one_egg_gathers_several_files_each_keeping_its_own_identity(self):
        """Included files are named, coloured and never silently merged."""
        from biomolexplorer.admet_composition import SET_KEY,SHARED
        other=self.second_admet_file()
        args=(self.token,self.pid,self.rid,self.admet['id'])
        single=self.service.admet_composition(*args,[str(self.admet_csv)],'all')
        self.assertEqual(single['nodes'],self.service.admet_model(*args,str(self.admet_csv),'all')['nodes'])
        self.assertEqual(len(single['composition']['members']),1)
        model=self.service.admet_composition(*args,[str(self.admet_csv),other],'all')
        labels=[member['label'] for member in model['composition']['members']]
        self.assertEqual(len(set(labels)),2)
        self.assertEqual(len({member['color'] for member in model['composition']['members']}),2)
        self.assertEqual([member['compounds'] for member in model['composition']['members']],[3,3])
        points={node['id']:node for node in model['nodes']}
        # A, identical in both files, is one point of both sets; B, placed
        # differently by each file, stays as two named points.
        self.assertEqual(model['composition']['shared'],1)
        self.assertEqual(model['composition']['split'],['B'])
        self.assertEqual(points['A']['set_color'],SHARED)
        self.assertEqual(points['A']['properties'][SET_KEY],' | '.join(labels))
        self.assertEqual(set(points),{'A','C','D'}|{'B · '+label for label in labels})
        self.assertEqual(points['B · '+labels[0]]['x'],10);self.assertEqual(points['B · '+labels[1]]['x'],99)
        self.assertEqual(points['C']['set_color'],model['composition']['members'][0]['color'])
        self.assertIn('Composição de 2',model['title'])
        self.assertIsNone(model['admet_report'])
        rows=list(csv.DictReader(io.StringIO(self.service.admet_composition_csv(*args,[str(self.admet_csv),other],'all').decode())))
        self.assertEqual(len(rows),5)
        self.assertEqual({row[SET_KEY] for row in rows},{labels[0],labels[1],' | '.join(labels)})
        self.assertTrue(self.service.admet_composition_png(*args,[str(self.admet_csv),other],'all').startswith(b'\x89PNG'))
        name=self.service.composition_export_name(*args,[str(self.admet_csv),other],result_type='Figure-ADMET',extension='png')
        self.assertTrue(name.endswith('.png'));self.assertIn('Figure-ADMET',name)
        self.assertNotEqual(name,self.service.export_name(*args,str(self.admet_csv),result_type='Figure-ADMET',extension='png'))

    def test_the_subset_filter_and_the_authorization_hold_for_every_included_file(self):
        other=self.second_admet_file()
        args=(self.token,self.pid,self.rid,self.admet['id'])
        model=self.service.admet_composition(*args,[str(self.admet_csv),other],'BBB+')
        self.assertEqual({node['properties']['BBB'] for node in model['nodes']},{'BBB+'})
        self.assertEqual([member['compounds'] for member in model['composition']['members']],[1,3])
        with self.assertRaises(AccessDenied):
            self.service.admet_composition(*args,[str(self.admet_csv),str(self.compounds)],'all')
        with self.assertRaises(AccessDenied):
            self.service.admet_composition_png(*args,[str(self.admet_csv),str(self.compounds)],'all')
        for invalid in ([],[str(self.admet_csv),str(self.admet_csv)],[str(self.admet_csv)]*9,[1]):
            with self.subTest(invalid=invalid),self.assertRaises(ValueError):
                self.service.admet_composition(*args,invalid,'all')

    def test_exclusion_report_is_listed_and_downloadable_for_admet(self):
        from biomolexplorer.ui.app import WorkspaceUI
        path=self.admet_csv.parent/'molecule_exclusions.json'
        path.write_text(json.dumps({'version':1,'excluded_records':1,'records':[{'identifiers':['BAD'],'reason':'SMILES inválido'}]}))
        run=self.store.get_run(self.token,self.rid)
        stage=run['stages'][1];stage['artifacts'].append(str(path));stage['excluded_records']=1
        stage['artifact_manifest']=artifact_manifest(stage['artifacts'])
        with self.store.connect() as db:
            db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),self.rid))
        self.assertIn('molecule_exclusions.json',[f['name'] for f in self.service.files(self.token,self.pid,self.rid,self.admet['id'])])
        fixture=self.ui();ui=object.__new__(WorkspaceUI)
        ui.token=self.token;ui.current=fixture.current;ui.store=self.store;ui.call=fixture.call;ui.picker=fixture.picker
        asyncio.run(ui.download_stage_report(self.pid,str(path)))
        self.assertEqual(fixture.saved[-1]['src_bytes'],path.read_bytes())

    def test_empty_admet_subset_is_valid_and_preserves_headers(self):
        self.admet_csv.write_text('molecule_chembl_id,canonical_smiles,TPSA,WLOGP,BBB,HIA\nA,CCO,20,1,BBB+,HIA+\n')
        args=(self.token,self.pid,self.rid,self.admet['id'],str(self.admet_csv),'BBB-')
        self.assertEqual(self.service.admet_model(*args)['nodes'],[])
        self.assertIn('canonical_smiles',self.service.admet_csv(*args).decode())
        self.assertTrue(self.service.admet_png(*args).startswith(b'\x89PNG'))

    def test_preparation_failure_list_is_registered_authorized_and_paginated(self):
        from biomolexplorer.preparation_failures import REPORT_NAME,FIELDS
        from biomolexplorer.ui.preparation_failures import show_preparation_failures
        path=self.admet_csv.parent/REPORT_NAME
        records=[dict.fromkeys(FIELDS,'') for _ in range(26)]
        for index,row in enumerate(records):row.update(compound_identifier=f'BAD{index}',reason='Cannot prepare',preparation_step='Preparation')
        with path.open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=FIELDS);writer.writeheader();writer.writerows(records)
        run=self.store.get_run(self.token,self.rid);run['stages'][1]['artifacts'].append(str(path))
        with self.store.connect() as db:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),self.rid))
        loaded=self.service.preparation_failures(self.token,self.pid,self.rid,self.admet['id'],str(path))
        self.assertEqual(len(loaded),26)
        with self.assertRaises(AccessDenied):self.service.preparation_failures(self.token,self.pid,self.rid,self.retrieval['id'],str(path))
        ui=self.ui();show_preparation_failures(ui,loaded);dialog=ui.dialogs[-1]
        controls=dialog.content.content.controls;body=controls[1];navigation=controls[2]
        self.assertEqual(len(body.controls[0].controls[0].rows),25)
        navigation.controls[-1].on_click(SimpleNamespace())
        self.assertEqual(len(body.controls),1)
        self.assertEqual(body.controls[0].controls[0].rows[0].cells[0].content.value,'BAD25')

    def test_unclassified_uploaded_admet_uses_backend_classifier(self):
        self.admet_csv.write_text('molecule_chembl_id,canonical_smiles,TPSA,WLOGP,MW,HBD,RB\nA,CCO,20,1,,,\n')
        model=self.service.admet_model(self.token,self.pid,self.rid,self.admet['id'],str(self.admet_csv),'BBB+')
        self.assertEqual(model['nodes'][0]['properties']['BBB'],'BBB+')
        self.assertEqual(model['nodes'][0]['properties']['HIA'],'HIA+')

    def test_deletion_is_audited_invalidates_cache_and_rollback_restores_bytes(self):
        original=self.admet_csv.read_bytes()
        self.service.remove(self.token,self.pid,self.rid,self.admet['id'],str(self.admet_csv))
        self.assertFalse(self.admet_csv.exists())
        stage=self.store.get_run(self.token,self.rid)['stages'][1]
        self.assertTrue(stage['outputs_removed']);self.assertNotIn(str(self.admet_csv),stage['artifacts'])
        event=self.store.history(self.token,self.pid)[0];self.assertEqual(event['action'],'remove_file')
        self.store.rollback(self.token,self.pid,event['id'])
        self.assertEqual(self.admet_csv.read_bytes(),original)
        self.assertFalse(self.store.get_run(self.token,self.rid)['stages'][1].get('outputs_removed'))

    def test_failed_file_deletion_restores_files_and_metadata(self):
        with patch('biomolexplorer.project_state.record',side_effect=OSError('disk failure')):
            with self.assertRaises(OSError):self.service.remove(self.token,self.pid,self.rid,self.admet['id'],str(self.admet_csv))
        self.assertTrue(self.admet_csv.exists())
        self.assertIn(str(self.admet_csv),self.store.get_run(self.token,self.rid)['stages'][1]['artifacts'])

    def test_single_file_removal_preserves_bytes_used_by_another_block(self):
        run=self.store.get_run(self.token,self.rid)
        run['stages'][0]['input_files']={'base_input_path':[str(self.admet_csv)]}
        with self.store.connect() as db:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),self.rid))
        self.service.remove(self.token,self.pid,self.rid,self.admet['id'],str(self.admet_csv))
        self.assertTrue(self.admet_csv.exists())
        stages=self.store.get_run(self.token,self.rid)['stages']
        self.assertNotIn(str(self.admet_csv),stages[1]['artifacts'])
        self.assertEqual(stages[0]['input_files']['base_input_path'],[str(self.admet_csv)])

    def test_bulk_removal_includes_internal_files_and_history_restores_everything(self):
        stage=self.store.get_run(self.token,self.rid)['stages'][1]
        files=[Path(p) for p in stage['artifacts']];original={p:p.read_bytes() for p in files}
        self.assertEqual(self.service.remove_all(self.token,self.pid,self.rid,self.admet['id']),2)
        self.assertTrue(all(not p.exists() for p in files));self.assertTrue(self.compounds.exists())
        stage=self.store.get_run(self.token,self.rid)['stages'][1]
        self.assertEqual(stage['artifacts'],[]);self.assertTrue(stage['outputs_removed'])
        event=self.store.history(self.token,self.pid)[0]
        self.assertEqual(event['action'],'remove_stage_results')
        self.store.rollback(self.token,self.pid,event['id'])
        self.assertEqual({p:p.read_bytes() for p in files},original)

    def test_bulk_removal_rolls_back_failures_and_enforces_permissions_and_active_runs(self):
        args=(self.pid,self.rid,self.admet['id'])
        with patch('biomolexplorer.project_state.record',side_effect=OSError('disk failure')):
            with self.assertRaises(OSError):self.service.remove_all(self.token,*args)
        self.assertTrue(self.admet_csv.exists());self.assertTrue((self.admet_csv.parent/'internal.json').exists())
        self.store.invite(self.token,self.pid,'guest@example.org','viewer');self.store.accept_invitation(self.guest,self.pid)
        with self.assertRaises(AccessDenied):self.service.remove_all(self.guest,*args)
        with self.store.connect() as db:db.execute('UPDATE runs SET status=? WHERE id=?',('awaiting_input',self.rid))
        with self.assertRaisesRegex(ValueError,'Aguarde'):self.service.remove_all(self.token,*args)

    def test_bulk_removal_preserves_artifacts_shared_with_other_blocks_and_clears_missing_entries(self):
        run=self.store.get_run(self.token,self.rid)
        run['stages'][0]['artifacts'].append(str(self.admet_csv))
        run['stages'][1]['artifacts'].append(str(self.admet_csv.parent/'missing.csv'))
        with self.store.connect() as db:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),self.rid))
        self.service.remove_all(self.token,self.pid,self.rid,self.admet['id'])
        stages=self.store.get_run(self.token,self.rid)['stages']
        self.assertEqual(stages[1]['artifacts'],[])
        self.assertEqual(stages[0]['artifacts'],[str(self.compounds),str(self.admet_csv)])
        self.assertFalse(stages[0].get('outputs_removed'));self.assertTrue(self.compounds.exists());self.assertTrue(self.admet_csv.exists())

    def test_project_wide_removal_preserves_imported_inputs_and_is_one_audited_change(self):
        asset=self.store.project_dir(self.pid)/'inputs.csv';asset.write_text('name,smiles\nA,CCO\n')
        run=self.store.get_run(self.token,self.rid)
        imported=new_stage('import_results')
        run['stages'].append(dict(id=imported['id'],name=imported['name'],operation='import_results',
            configuration=imported,status='succeeded',artifacts=[str(asset)],provided=True))
        with self.store.connect() as db:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),self.rid))
        self.assertEqual(self.service.remove_project_results(self.token,self.pid),
            # ADR-013 (#59): the removal also reports the managed objects it
            # discarded, because a published result is one of their names.
            {'files_removed':3,'stages_cleared':2,'links_reset':0,'objects_removed':0})
        self.assertTrue(asset.exists());self.assertFalse(self.compounds.exists());self.assertFalse(self.admet_csv.exists())
        stages=self.store.get_run(self.token,self.rid)['stages']
        self.assertEqual(stages[-1]['artifacts'],[str(asset)])
        event=self.store.history(self.token,self.pid)[0]
        self.assertEqual(event['action'],'remove_all_results')
        self.store.rollback(self.token,self.pid,event['id'])
        self.assertTrue(self.compounds.exists());self.assertTrue(self.admet_csv.exists())

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_bulk_removal_confirmation_executes_and_refreshes_the_stage(self):
        from biomolexplorer.ui.app import WorkspaceUI
        fixture=self.ui();ui=object.__new__(WorkspaceUI)
        for name in ('token','current','store','call','guard','page'):setattr(ui,name,getattr(fixture,name))
        ui.draw_project=AsyncMock()
        async def confirm():
            await ui.remove_stage_results(self.pid,self.rid,self.admet['id'])
            self.assertTrue(self.admet_csv.exists())
            dialog=fixture.dialogs[-1]
            await dialog.actions[-1].on_click(SimpleNamespace())
            self.assertFalse(dialog.open)
        asyncio.run(confirm())
        self.assertFalse(self.admet_csv.exists());ui.draw_project.assert_awaited_once()

    def test_permissions_registered_files_and_active_run_are_enforced(self):
        self.store.invite(self.token,self.pid,'guest@example.org','viewer');self.store.accept_invitation(self.guest,self.pid)
        args=(self.pid,self.rid,self.admet['id'],str(self.admet_csv))
        with self.assertRaises(AccessDenied):self.service.remove(self.guest,*args)
        with self.assertRaises(AccessDenied):self.service.remove(self.token,*args[:-1],str(self.compounds))
        with self.store.connect() as db:db.execute('UPDATE runs SET status=? WHERE id=?',('running',self.rid))
        with self.assertRaisesRegex(ValueError,'Aguarde'):self.service.remove(self.token,*args)
        self.assertTrue(self.admet_csv.exists())

    def test_input_file_deletion_requires_unlinking_and_can_be_rolled_back(self):
        ticket=self.store.prepare_upload(self.token,self.pid,'custom.csv','compounds')
        (self.store.staging/ticket).write_text('molecule_chembl_id,canonical_smiles\nOWN,CCO\n')
        asset=self.store.finish_upload(self.token,ticket)
        path=self.store.asset_path(self.token,self.pid,asset);original=path.read_bytes()
        stage=new_stage('admet');stage['bindings']['base_input_path']={'asset':asset,'selector':'auto'}
        self.store.save_pipeline(self.token,self.pid,[stage],0,prune_results=True)
        with self.assertRaisesRegex(ValueError,'associado'):self.service.remove_asset(self.token,self.pid,asset)
        self.store.save_pipeline(self.token,self.pid,[],1)
        self.service.remove_asset(self.token,self.pid,asset)
        self.assertFalse(path.exists());self.assertEqual(self.store.assets(self.token,self.pid),[])
        event=self.store.history(self.token,self.pid)[0]
        self.store.rollback(self.token,self.pid,event['id'])
        self.assertEqual(self.store.asset_path(self.token,self.pid,asset).read_bytes(),original)

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_retrieval_expansion_loads_inline_25_rows_and_page_size_control(self):
        ui=self.ui();stage=self.store.get_run(self.token,self.rid)['stages'][0]
        results=StageResults(ui,self.pid,self.rid,stage,True)
        self.assertFalse(results.loaded)
        asyncio.run(results.expand(SimpleNamespace(data='true')))
        self.assertTrue(results.loaded);self.assertTrue(results.child.inline)
        self.assertEqual(len(results.child.table.rows),25)
        asyncio.run(results.child.next.on_click(None));self.assertEqual(len(results.child.table.rows),6)
        results.child.page_size.value='50';asyncio.run(results.child.change_size(None))
        self.assertEqual(len(results.child.table.rows),31);self.assertEqual(results.child.offset,0)
        results.close();self.assertFalse(results.child.valid())

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_admet_inline_filter_hover_popup_and_download_callbacks(self):
        ui=self.ui();stage=self.store.get_run(self.token,self.rid)['stages'][1]
        results=StageResults(ui,self.pid,self.rid,stage,True);asyncio.run(results.load())
        self.assertEqual({o.key for o in results.subset.options},{'all','BBB+','BBB-','HIA+','HIA-','selected','rejected'})
        results.subset.value='BBB+';asyncio.run(results.change_admet(None))
        viewer=results.child;self.assertEqual(set(viewer.points),{'A'})
        x,y=viewer.points['A'];event=SimpleNamespace(local_position=SimpleNamespace(x=x,y=y))
        viewer.hover(event);self.assertEqual(viewer.tip_text.value.splitlines()[0],'A');self.assertIn('TPSA:',viewer.tip_text.value)
        asyncio.run(viewer.click(event));self.assertIn('molécula 2D',ui.dialogs[-1].title.value)
        self.assertTrue(any(isinstance(c,ft.Image) for c in ui.dialogs[-1].content.content.controls))
        asyncio.run(viewer.actions[1].on_click(None))
        from biomolexplorer.artifact_naming import parse_filename
        exported=parse_filename(ui.saved[-1]['file_name'])
        self.assertEqual(exported['operation'],'ADMET');self.assertEqual(exported['result_type'],'BBB+')
        self.assertEqual(exported['extension'],'csv')
        self.assertEqual(len(list(csv.DictReader(io.StringIO(ui.saved[-1]['src_bytes'].decode())))),1)

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_files_are_included_in_one_egg_and_removed_from_the_data_source_panel(self):
        """The visualization is the list of included files, shown and reducible."""
        def descend(control):
            yield control
            for name in ('controls','actions'):
                for child in getattr(control,name,None) or []:
                    yield from descend(child)
            for name in ('content','title'):
                child=getattr(control,name,None)
                if isinstance(child,ft.Control):yield from descend(child)
        other=self.second_admet_file()
        ui=self.ui();stage=self.store.get_run(self.token,self.rid)['stages'][1]
        results=StageResults(ui,self.pid,self.rid,stage,True);asyncio.run(results.load())
        self.assertEqual(results.included,[str(self.admet_csv)])
        self.assertTrue(results.only_button.disabled)
        self.assertTrue(results.include_button.disabled)
        results.dataset.value=other;asyncio.run(results.select_dataset(None))
        self.assertFalse(results.include_button.disabled);self.assertFalse(results.only_button.disabled)
        asyncio.run(results.include_dataset(SimpleNamespace()))
        self.assertEqual(results.included,[str(self.admet_csv),other])
        self.assertTrue(results.include_button.disabled)
        viewer=results.child
        self.assertEqual(len(viewer.data['composition']['members']),2)
        self.assertIn('2 análises incluídas',viewer.summary.value)
        # Every included file is listed with its lineage and its own removal.
        panel=[control for control in descend(ft.Column(viewer.build().controls))
               if isinstance(control,ft.IconButton) and control.icon==ft.Icons.DELETE_OUTLINE]
        self.assertEqual(len(panel),2)
        self.assertFalse(any(button.disabled for button in panel))
        asyncio.run(panel[1].on_click(SimpleNamespace()))
        self.assertEqual(results.included,[str(self.admet_csv)])
        self.assertEqual(len(results.child.data['composition']['members']),1)
        alone=[control for control in descend(ft.Column(results.child.build().controls))
               if isinstance(control,ft.IconButton) and control.icon==ft.Icons.DELETE_OUTLINE]
        # The last file of a visualization cannot be taken out of it.
        self.assertEqual([button.disabled for button in alone],[True])
        results.dataset.value=other;asyncio.run(results.only_dataset(SimpleNamespace()))
        self.assertEqual(results.included,[other])
        self.assertEqual({node['id'] for node in results.child.data['nodes']},{'A','B','D'})
        asyncio.run(results.include_dataset(SimpleNamespace()))
        self.assertEqual(results.included,[other])

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_admet_3d_uses_shared_viewer_and_keeps_2d(self):
        from biomolexplorer.ui.app import WorkspaceUI
        from biomolexplorer.pdb_view import StructureViewers
        from rdkit import Chem
        ui=self.ui();ui.page.web=True;ui.page.url='https://example.org'
        ui.structure_viewer=StructureViewers(self.store)
        ui.compound_view_url=lambda *args:WorkspaceUI.compound_view_url(ui,*args)
        stage=self.store.get_run(self.token,self.rid)['stages'][1]
        results=StageResults(ui,self.pid,self.rid,stage,True);asyncio.run(results.load())
        viewer=results.child;asyncio.run(viewer.select('B'))
        controls=ui.dialogs[-1].content.content.controls
        button=next(c for c in controls if isinstance(c,ft.TextButton) and c.content=='Visualizar estrutura 3D')
        self.assertFalse(button.disabled)
        with patch('flet.UrlLauncher.launch_url',new_callable=AsyncMock) as launch:
            asyncio.run(button.on_click(None))
        launch.assert_awaited_once()
        self.assertEqual(launch.call_args.kwargs['web_only_window_name'],'_blank')
        record=next(iter(ui.structure_viewer.tickets.values()))
        self.assertEqual(record['name'],'B.sdf');self.assertEqual(record['pid'],self.pid)
        mol=Chem.MolFromMolBlock(record['data'].decode(),removeHs=False)
        self.assertTrue(mol.GetConformer().Is3D())
        self.assertTrue(any(isinstance(c,ft.Image) for c in controls))

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_admet_3d_rejects_stale_context_before_and_after_generation(self):
        for change in ('selection','filter','project','token','deactivate'):
            for during_generation in (False,True):
                with self.subTest(change=change,during_generation=during_generation):
                    ui=self.ui();stage=self.store.get_run(self.token,self.rid)['stages'][1]
                    results=StageResults(ui,self.pid,self.rid,stage,True);asyncio.run(results.load())
                    viewer=results.child;asyncio.run(viewer.select('A'))
                    button=next(c for c in viewer.details.controls if isinstance(c,ft.TextButton))
                    def invalidate():
                        if change=='selection':viewer.selection_version+=1;viewer.selected='B'
                        elif change=='filter':viewer.nodes.pop('A')
                        elif change=='project':ui.current={'id':'other'}
                        elif change=='token':ui.token=self.guest
                        else:viewer.active=False
                    def generate(*args):
                        if during_generation:invalidate()
                        return 'https://example.org/viewer'
                    ui.compound_view_url=Mock(side_effect=generate)
                    if not during_generation:invalidate()
                    with patch('flet.UrlLauncher.launch_url',new_callable=AsyncMock) as launch:
                        asyncio.run(button.on_click(None));launch.assert_not_awaited()
                    self.assertEqual(ui.compound_view_url.call_count,int(during_generation))

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_admet_3d_rechecks_access_after_generation(self):
        ui=self.ui();stage=self.store.get_run(self.token,self.rid)['stages'][1]
        results=StageResults(ui,self.pid,self.rid,stage,True);asyncio.run(results.load())
        viewer=results.child;asyncio.run(viewer.select('A'))
        def generate(*args):
            ui.store=SimpleNamespace(project=Mock(side_effect=AccessDenied('Acesso revogado')))
            return 'https://example.org/viewer'
        ui.compound_view_url=generate
        button=next(c for c in viewer.details.controls if isinstance(c,ft.TextButton))
        with patch('flet.UrlLauncher.launch_url',new_callable=AsyncMock) as launch:
            with self.assertRaises(AccessDenied):asyncio.run(button.on_click(None))
            launch.assert_not_awaited()

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_admet_3d_disabled_for_missing_or_invalid_smiles(self):
        for smiles in (None,'invalid'):
            with self.subTest(smiles=smiles):
                ui=self.ui();stage=self.store.get_run(self.token,self.rid)['stages'][1]
                results=StageResults(ui,self.pid,self.rid,stage,True);asyncio.run(results.load())
                viewer=results.child;viewer.nodes['A']['properties']['canonical_smiles']=smiles
                asyncio.run(viewer.select('A'))
                button=next(c for c in viewer.details.controls if isinstance(c,ft.TextButton))
                self.assertTrue(button.disabled)

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_admet_3d_generation_error_preserves_2d_and_properties(self):
        ui=self.ui();stage=self.store.get_run(self.token,self.rid)['stages'][1]
        results=StageResults(ui,self.pid,self.rid,stage,True);asyncio.run(results.load())
        viewer=results.child;asyncio.run(viewer.select('A'))
        controls=list(viewer.details.controls)
        ui.compound_view_url=Mock(side_effect=ValueError('Não foi possível gerar um conformero 3D.'))
        button=next(c for c in controls if isinstance(c,ft.TextButton))
        with patch('flet.UrlLauncher.launch_url',new_callable=AsyncMock) as launch:
            with self.assertRaises(ValueError):asyncio.run(button.on_click(None))
            launch.assert_not_awaited()
        self.assertEqual(viewer.details.controls,controls)
        self.assertTrue(any(isinstance(c,ft.Image) for c in controls))

    @unittest.skipIf(FileTable is None,'Install ui extra')
    def test_file_tables_have_bounded_pages_and_actions_on_right(self):
        ui=self.ui();table=FileTable(ui,self.pid,[{'name':f'file{i}.csv','size':100} for i in range(77)])
        self.assertEqual(len(table.table.rows),25)
        table.move(1);self.assertEqual(table.offset,25)
        table.page_size.value='50';table.resize(None);self.assertEqual(len(table.table.rows),50)
        self.assertEqual(table.table.columns[-1].label.value,'Ações')

    @unittest.skipIf(StageResults is None,'Install ui extra')
    def test_runs_view_keeps_open_stages_and_refreshes_changed_manifests(self):
        from biomolexplorer.ui.app import WorkspaceUI
        with self.store.connect() as db:
            db.execute('UPDATE projects SET pipeline=? WHERE id=?',(json.dumps([self.retrieval,self.admet]),self.pid))
        fake=self.ui();ui=object.__new__(WorkspaceUI);ui.__dict__.update(fake.__dict__)
        ui.current_run=ui.run_progress=None;ui.polling=SimpleNamespace(done=lambda:False)
        asyncio.run(ui.runs_view(True))
        key=(self.rid,self.retrieval['id']);old=ui.stage_results[key]
        self.assertFalse(old.loaded)
        asyncio.run(old.expand(SimpleNamespace(data=True)))
        asyncio.run(ui.runs_view(True));self.assertIs(ui.stage_results[key],old)
        self.compounds.write_text(self.compounds.read_text()+'NEW,CCN\n')
        with self.store.connect() as db:
            stages=json.loads(db.execute('SELECT stages FROM runs WHERE id=?',(self.rid,)).fetchone()[0])
            stages[0]['artifact_manifest']=artifact_manifest(stages[0]['artifacts'])
            db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(stages),self.rid))
        asyncio.run(ui.runs_view(True))
        new=ui.stage_results[key];self.assertIsNot(new,old);self.assertFalse(old.active)
        self.assertTrue(new.expanded);asyncio.run(new.load());self.assertEqual(new.child.data['total'],32)

    def test_delete_all_refreshes_cards_without_success_or_reuse_badges(self):
        from biomolexplorer.ui.app import WorkspaceUI
        from test_frontend_navigation import walk
        with self.store.connect() as db:
            db.execute('UPDATE projects SET pipeline=? WHERE id=?',(json.dumps([self.retrieval,self.admet]),self.pid))
        fake=self.ui();ui=object.__new__(WorkspaceUI);ui.__dict__.update(fake.__dict__)
        ui.current_run=ui.run_progress=None;ui.polling=SimpleNamespace(done=lambda:False)
        asyncio.run(ui.runs_view(True))
        key=(self.rid,self.retrieval['id']);old=ui.stage_results[key];old.expanded=True
        run=self.store.get_run(self.token,self.rid)
        for stage in run['stages']:stage['reused']=True
        with self.store.connect() as db:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),self.rid))
        self.service.remove_project_results(self.token,self.pid)
        view=asyncio.run(ui.runs_view(True))
        values=[c.value for c in walk(view) if isinstance(c,ft.Text)]
        from biomolexplorer.i18n import RuntimeMessages
        badges=[c.subtitle.value for c in walk(view) if isinstance(c,ft.ExpansionTile) and isinstance(c.subtitle,ft.Text)]
        self.assertEqual(badges.count(RuntimeMessages('pt')('run.status.cleared')),2)
        self.assertNotIn('Reaproveitado',values)
        self.assertFalse(old.active)
        result=ui.stage_results[key];self.assertTrue(result.expanded)
        asyncio.run(result.load())
        self.assertIn('Resultados excluídos',result.root.controls[0].value)
        # Historical success is preserved for audit and rollback.
        self.assertEqual(self.store.get_run(self.token,self.rid)['stages'][0]['status'],'succeeded')


@unittest.skipIf(GuidedForm is None,'Install ui extra')
class AdmetCompositionTests(unittest.TestCase):
    """How several ADMET files become the points of one EGG plot."""

    def part(self,label,nodes,path=None):
        return dict(path=path or ('/'+label+'.csv'),label=label,
            nodes=[dict(id=identifier,x=x,y=y,properties=dict(properties,BBB='BBB+',HIA='HIA+'))
                   for identifier,x,y,properties in nodes])

    def test_the_order_of_inclusion_is_the_order_of_the_colours(self):
        from biomolexplorer.admet_composition import PALETTE,compose
        result=compose([self.part('Primeira',[('A',1,1,{})]),self.part('Segunda',[('B',2,2,{})])])
        self.assertEqual([member['label'] for member in result['members']],['Primeira','Segunda'])
        self.assertEqual([member['color'] for member in result['members']],list(PALETTE[:2]))
        self.assertEqual([node['id'] for node in result['nodes']],['A','B'])
        self.assertEqual(compose([]),{'nodes':[],'members':[],'shared':0,'split':[],'agreed':[],'divergent':[]})

    def test_a_shared_compound_keeps_one_point_and_names_both_sets(self):
        from biomolexplorer.admet_composition import SET_KEY,SHARED,compose
        # The second file adds a column; the point of the plot is the same one.
        result=compose([self.part('Um',[('A',1,1,{})]),self.part('Dois',[('A',1,1,{'ML_logS':-3})])])
        self.assertEqual(len(result['nodes']),1)
        self.assertEqual(result['shared'],1);self.assertEqual(result['split'],[])
        self.assertEqual(result['nodes'][0]['sets'],['Um','Dois'])
        self.assertEqual(result['nodes'][0]['set_color'],SHARED)
        self.assertEqual(result['nodes'][0]['properties'][SET_KEY],'Um | Dois')
        self.assertNotIn('ML_logS',result['nodes'][0]['properties'])

    def test_disagreeing_records_stay_apart_even_when_the_sets_share_a_name(self):
        from biomolexplorer.admet_composition import compose
        result=compose([self.part('Mesmo',[('A',1,1,{})],'/um.csv'),
                        self.part('Mesmo',[('A',9,9,{})],'/dois.csv')])
        self.assertEqual(result['split'],['A'])
        self.assertEqual([node['id'] for node in result['nodes']],['A · Mesmo','A · Mesmo (2)'])
        self.assertEqual([node['x'] for node in result['nodes']],[1,9])

    def test_a_classification_that_changes_is_not_merged_away(self):
        from biomolexplorer.admet_composition import compose
        first=self.part('Um',[('A',1,1,{})])
        second=self.part('Dois',[('A',1,1,{})]);second['nodes'][0]['properties']['BBB']='BBB-'
        result=compose([first,second])
        self.assertEqual(result['split'],['A'])
        self.assertEqual({node['properties']['BBB'] for node in result['nodes']},{'BBB+','BBB-'})


class FingerprintFormTests(unittest.TestCase):
    def ui(self,stages):
        return SimpleNamespace(current={'pipeline':stages},service=SimpleNamespace(dock6_path=None),page=SimpleNamespace(update=lambda:None))

    def test_single_fingerprint_and_conditional_morgan_fields(self):
        stage=new_stage('fingerprints');form=GuidedForm(self.ui([stage]),stage,[],True);form.layout()
        self.assertEqual(sum(stage['parameters'][k] for k in ('morgan','maccs','pharmacophore')),1)
        form.fingerprint_choice.value='maccs';form.fingerprint_choice.on_select(SimpleNamespace())
        self.assertFalse(form.field_controls['radius'].visible);self.assertFalse(form.conditional_cells['radius'].visible)
        form.field_controls['radius'].value='not a number'
        data=form.read()['parameters'];self.assertTrue(data['maccs']);self.assertFalse(data['morgan']);self.assertNotIn('radius',data)
        form.fingerprint_choice.value='morgan';form.fingerprint_choice.on_select(SimpleNamespace())
        self.assertTrue(form.conditional_cells['morgan_n_bits'].visible)

    def test_similarity_follows_generated_selection_and_unlocks_only_for_custom_input(self):
        producer=new_stage('fingerprints');producer['parameters'].update(morgan=False,maccs=True)
        stage=new_stage('similarity');stage['bindings']['base_input_path']={'stage':producer['id'],'selector':'auto'}
        ui=self.ui([producer,stage]);form=GuidedForm(ui,stage,[{'id':'own','name':'custom.csv','kind':'fingerprints'}],True)
        control=form.field_controls['fingerprint'];self.assertTrue(control.disabled);self.assertEqual(control.value,'maccs')
        self.assertEqual(form.read()['parameters']['fingerprint'],'maccs')
        source=form.input_editors['base_input_path'].rows[0][0]
        source.value='asset:own';source.on_select(None);self.assertFalse(control.disabled)
        control.value='pharmacophore';self.assertEqual(form.read()['parameters']['fingerprint'],'pharmacophore')

    def test_old_multi_algorithm_results_resolve_by_filename_and_reject_mixed_types(self):
        producer=new_stage('fingerprints');producer['parameters'].update(morgan=True,maccs=True,pharmacophore=True)
        stage=new_stage('similarity');stage['bindings']['base_input_path']={'stage':producer['id'],'selector':'maccs_molecules.csv'}
        self.assertEqual(generated_kind(stage,[producer,stage]),('maccs',False))
        stage['bindings']['base_input_path']={'sources':[{'stage':producer['id'],'selector':'morgan_molecules.csv'},
            {'stage':producer['id'],'selector':'maccs_molecules.csv'}]}
        with self.assertRaisesRegex(ValueError,'mesmo tipo'):generated_kind(stage,[producer,stage])

    def test_backend_overrides_stale_similarity_algorithm(self):
        with tempfile.TemporaryDirectory() as root:
            store=WorkspaceStore(root);token=store.register('Owner','owner@example.org','owner-password')
            pid=store.create_project(token,'Fingerprint')['id'];producer=new_stage('fingerprints');stage=new_stage('similarity')
            producer['parameters'].update(morgan=False,maccs=True)
            stage['bindings']['base_input_path']={'stage':producer['id'],'selector':'maccs_compounds.csv'}
            store.save_pipeline(token,pid,[producer,stage],0)
            path=store.project_dir(pid)/'maccs_compounds.csv';path.write_text('molecule_chembl_id,fingerprint\nA,"[0,1]"\n')
            service=PipelineService(store)
            try:
                params=service._resolve(pid,store.user(token)['id'],stage,{producer['id']:[str(path)]})
                self.assertEqual(params['fingerprint'],'maccs')
                self.assertEqual(Path(params['base_input_path'])/params['filename'],path)
                self.assertTrue((Path(params['base_input_path'])/params['filename']).is_file())
            finally:service.close()
