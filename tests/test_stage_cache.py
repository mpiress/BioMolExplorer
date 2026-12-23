"""Incremental execution through the real project store and pipeline scheduler."""
import json
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import test_pipeline_execution as execution
from biomolexplorer.catalog import new_stage,template_names
from biomolexplorer.compound_tables import CompoundTables
from biomolexplorer.pipeline import PipelineService,select_input
from biomolexplorer.templates import RESOURCE_ROOT


class StageCacheTests(unittest.TestCase):
    setUp=execution.PipelineExecutionTests.setUp
    tearDown=execution.PipelineExecutionTests.tearDown
    save=execution.PipelineExecutionTests.save
    wait=execution.PipelineExecutionTests.wait
    finish_selected=execution.PipelineExecutionTests.finish_selected
    upload=execution.PipelineExecutionTests.upload
    imported=execution.PipelineExecutionTests.imported
    immediate_manager=execution.PipelineExecutionTests.immediate_manager

    def run_twice(self,stages,change,force=False):
        def confirmed_save():
            project=self.store.project(self.token,self.project_id)
            self.store.save_pipeline(self.token,self.project_id,stages,project['revision'],prune_results=True)
        confirmed_save()
        manager,calls=self.immediate_manager()
        with patch('biomolexplorer.pipeline.JobManager',manager):
            service=PipelineService(self.store,worker_python=sys.executable)
            try:
                first=self.finish_selected(service,service.submit(self.token,self.project_id))
                self.assertEqual(first['status'],'succeeded',first['error'])
                change(stages,first)
                confirmed_save()
                second=self.finish_selected(service,service.submit(self.token,self.project_id,reuse_results=not force))
                self.assertEqual(second['status'],'succeeded',second['error'])
                return first,second,calls
            finally:service.close()

    def test_adding_connected_block_runs_only_new_stage(self):
        source=new_stage('retrieve_compounds')
        def add(stages,run):
            downstream=new_stage('admet')
            downstream['bindings']['base_input_path']={'stage':source['id']}
            stages.append(downstream)
        first,second,calls=self.run_twice([source],add)
        self.assertEqual([c[0] for c in calls],['retrieve_compounds','admet'])
        self.assertTrue(second['stages'][0]['reused'])
        self.assertEqual(second['stages'][0]['reused_from_run'],first['id'])
        self.assertEqual(second['stages'][0]['artifacts'],first['stages'][0]['artifacts'])

    def test_adding_unconnected_block_and_moving_canvas_preserves_existing_results(self):
        source=new_stage('retrieve_compounds')
        def add(stages,run):
            source.update(name='Renamed block',position={'x':750,'y':300})
            stages.append(new_stage('retrieve_compounds'))
        _,second,calls=self.run_twice([source],add)
        self.assertEqual(len(calls),2)
        self.assertTrue(second['stages'][0]['reused'])
        self.assertNotIn('reused',second['stages'][1])

    def test_configuration_change_reruns_changed_block(self):
        def change(stages,run):stages[0]['parameters']['search_term']='CHEMBL221'
        _,second,calls=self.run_twice([new_stage('retrieve_compounds')],change)
        self.assertEqual(len(calls),2)
        self.assertNotIn('reused',second['stages'][0])

    def test_template_change_invalidates_previous_output(self):
        source=new_stage('retrieve_compounds')
        def change(stages,run):
            name=template_names(source['operation'])[0]
            source['templates'][name]=(RESOURCE_ROOT/name).read_text()+'\n'
        _,second,calls=self.run_twice([source],change)
        self.assertEqual(len(calls),2)
        self.assertNotIn('reused',second['stages'][0])

    def test_qualified_compounds_filename_selects_integrated_dataset(self):
        root=self.store.project_dir(self.project_id)
        pubchem=root/'artifacts'/'PubChem'/'similars'/'CHEMBL220'/'compounds.csv'
        integrated=root/'artifacts'/'compounds'/'CHEMBL220'/'compounds.csv'
        for path in (pubchem,integrated):
            path.parent.mkdir(parents=True);path.write_text('molecule_chembl_id,canonical_smiles\nCHEMBL1,CCO\n')
        with self.assertRaisesRegex(ValueError,'mais de um resultado'):
            select_input([str(pubchem),str(integrated)],'base_input_path','compounds.csv')
        self.assertEqual(select_input([str(pubchem),str(integrated)],'base_input_path','compounds/CHEMBL220/compounds.csv'),integrated.parent)
        self.assertEqual(select_input([str(pubchem),str(integrated)],'base_input_path','PubChem/similars/CHEMBL220/compounds.csv'),pubchem.parent)

    def test_missing_or_modified_output_is_never_reused(self):
        for delete in (True,False):
            with self.subTest(delete=delete):
                def change(stages,run):
                    path=Path(run['stages'][0]['artifacts'][0])
                    if delete:path.unlink()
                    else:path.write_text('molecule_chembl_id,canonical_smiles\nCHANGED,O\n')
                _,second,calls=self.run_twice([new_stage('retrieve_compounds')],change)
                self.assertEqual(len(calls),2)
                self.assertNotIn('reused',second['stages'][0])

    def test_forced_execution_bypasses_valid_results(self):
        _,second,calls=self.run_twice([new_stage('retrieve_compounds')],lambda stages,run:None,force=True)
        self.assertEqual(len(calls),2)
        self.assertNotIn('reused',second['stages'][0])

    def test_legacy_results_without_output_hashes_are_kept_but_not_adopted(self):
        # Results from before the cache recorded hashes used to be upgraded
        # from file timestamps alone.  ADR-012 classifies them as having no
        # provenance: they stay on disk and in their run, and are recomputed
        # rather than silently adopted, with the reason recorded.
        def legacy(stages,run):
            for stage in run['stages']:
                stage.pop('cache_key',None);stage.pop('artifact_manifest',None)
            with self.store.connect() as db:
                db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),run['id']))
        first,second,calls=self.run_twice([new_stage('retrieve_compounds')],legacy)
        self.assertEqual(len(calls),2)
        self.assertFalse(second['stages'][0].get('reused'))
        decision=second['stages'][0]['reuse_decision']
        self.assertEqual(decision['reason'],'insufficient_provenance')
        self.assertEqual(decision['from_run'],first['id'])
        self.assertEqual(decision['provenance']['level'],'none')
        self.assertIn('missing_output_hashes',decision['provenance']['reasons'])
        kept=self.store.get_run(self.token,first['id'])['stages'][0]
        self.assertTrue(kept['artifacts'] and all(Path(p).is_file() for p in kept['artifacts']))

    def test_changed_uploaded_input_reruns_import_and_consumers(self):
        asset=self.upload()
        source=self.imported(asset)
        downstream=new_stage('admet');downstream['bindings']['base_input_path']={'stage':source['id']}
        def change(stages,run):
            self.store.asset_path(self.token,self.project_id,asset).write_text('name,smiles\nWATER,O\n')
        first,second,calls=self.run_twice([source,downstream],change)
        self.assertEqual(len(calls),2)
        self.assertTrue(all(not s.get('reused') for s in second['stages']))
        self.assertNotEqual(second['stages'][0]['cache_key'],first['stages'][0]['cache_key'])

    def test_identical_connected_pipeline_reuses_every_stage(self):
        source=new_stage('retrieve_compounds');downstream=new_stage('admet')
        downstream['bindings']['base_input_path']={'stage':source['id']}
        _,second,calls=self.run_twice([source,downstream],lambda stages,run:None)
        self.assertEqual(len(calls),2)
        self.assertTrue(all(s.get('reused') for s in second['stages']))

    def test_curation_reuses_collection_but_recalculates_consumers(self):
        source=new_stage('retrieve_compounds');consumer=new_stage('admet')
        consumer['bindings']['base_input_path']={'stage':source['id']}
        self.save([source,consumer])
        base,calls=self.immediate_manager()
        class Manager(base):
            def submit(manager,operation,parameters):
                job=super().submit(operation,parameters)
                if operation=='retrieve_compounds':
                    original=Path(job['result']['artifacts'][0])
                    output=manager.config.workspace/'artifacts'/'compounds'/'CHEMBL220'/'compounds.csv'
                    output.parent.mkdir(parents=True);original.replace(output)
                    job['result']['artifacts']=[str(output)]
                return job
        with patch('biomolexplorer.pipeline.JobManager',Manager):
            service=PipelineService(self.store,worker_python=sys.executable)
            try:
                first=self.finish_selected(service,service.submit(self.token,self.project_id))
                self.assertEqual(first['status'],'succeeded',first['error'])
                path=first['stages'][0]['artifacts'][0]
                tables=CompoundTables(self.store)
                page=tables.page(self.token,self.project_id,first['id'],source['id'],path)
                tables.remove(self.token,self.project_id,first['id'],source['id'],path,0,page['version'])
                project=self.store.project(self.token,self.project_id)
                self.store.save_pipeline(self.token,self.project_id,project['pipeline'],project['revision'],prune_results=True)
                second=self.finish_selected(service,service.submit(self.token,self.project_id))
            finally:service.close()
        self.assertEqual(second['status'],'succeeded',second['error'])
        self.assertTrue(second['stages'][0]['reused'])
        self.assertNotIn('reused',second['stages'][1])
        self.assertEqual([c[0] for c in calls],['retrieve_compounds','admet','admet'])
        self.assertEqual(tables.page(self.token,self.project_id,second['id'],source['id'],path)['total'],0)

    def test_legacy_consumer_with_recently_edited_input_is_not_adopted(self):
        asset=self.upload();source=self.imported(asset);downstream=new_stage('admet')
        downstream['bindings']['base_input_path']={'stage':source['id']}
        def change(stages,run):
            for stage in run['stages']:stage.pop('cache_key',None);stage.pop('artifact_manifest',None)
            with self.store.connect() as db:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(run['stages']),run['id']))
            self.store.asset_path(self.token,self.project_id,asset).write_text('name,smiles\nWATER,O\n')
        _,second,calls=self.run_twice([source,downstream],change)
        self.assertEqual(len(calls),2)
        self.assertNotIn('reused',second['stages'][1])


class DispatcherClosureTests(unittest.TestCase):
    """A kind's reader moves only the identities the contract lets read it (#154).

    ``validate_file`` is a dispatcher with one branch per artifact kind, each
    branch importing that kind's reader locally, and ``input_validation`` is
    seeded into every operation's closure. The walk is syntactic, so without a
    rule every identity carries the reader of every kind: a comment in the ZINC
    reader moved ``admet``, which can only be given a compound table. The two
    maps in ``stage_cache`` are the decision; this is the fence, in both
    directions -- what must stop moving, and what must start.
    """
    def digest_with_edit(self,filename,operation):
        import biomolexplorer.stage_cache as cache
        from biomolexplorer.stage_cache import operation_digest
        target=cache.SOURCE_ROOT/'biomolexplorer'/filename
        real=Path.read_bytes
        def read(path):
            value=real(path)
            return value+b'\n# revision of one reader\n' if path==target else value
        operation_digest.cache_clear()
        try:
            with patch.object(Path,'read_bytes',read):
                return operation_digest(operation)
        finally:operation_digest.cache_clear()

    def digest(self,operation):
        from biomolexplorer.stage_cache import operation_digest
        operation_digest.cache_clear()
        try:return operation_digest(operation)
        finally:operation_digest.cache_clear()

    def test_every_declaration_resolves_to_what_the_contract_says(self):
        """The readers of a kind are read off ``INPUT_PORTS``, not off a name."""
        from biomolexplorer.artifact_contracts import INPUT_PORTS
        from biomolexplorer.input_validation import output_kind
        from biomolexplorer.operations import OPERATIONS
        from biomolexplorer.stage_cache import DISPATCH_READERS,KIND_MODULES,kind_readers
        for module,kinds in sorted({**KIND_MODULES,**DISPATCH_READERS}.items()):
            with self.subTest(module=module):
                declared={operation for operation,ports in INPUT_PORTS.items()
                          if any(set(kinds) & set(accepted) for accepted in ports.values())}
                produces={operation for operation in OPERATIONS if output_kind(operation) in kinds}
                self.assertEqual(set(kind_readers(kinds)),declared|produces)

    def test_every_local_import_of_the_dispatcher_declares_the_kind_it_serves(self):
        """A branch added without a declared kind must fail here, not go quiet.

        Declaring nothing leaves the reader in every closure, which only
        invalidates too much; the failure this guards against is the reverse.
        """
        import ast
        import biomolexplorer.stage_cache as cache
        from biomolexplorer.stage_cache import DISPATCH_READERS,KIND_MODULES,UNGATED
        source=cache.SOURCE_ROOT/'biomolexplorer'/'input_validation.py'
        tree=ast.parse(source.read_bytes())
        local=set()
        for function in [n for n in tree.body if isinstance(n,ast.FunctionDef)]:
            for node in ast.walk(function):
                if isinstance(node,ast.ImportFrom) and node.level and node.module:
                    local.add('biomolexplorer.'+node.module)
        # ``artifact_naming`` is infrastructure: the walk drops it for everyone.
        self.assertTrue(local)
        undeclared=local-set(KIND_MODULES)-set(DISPATCH_READERS)-set(UNGATED)-{'biomolexplorer.artifact_naming'}
        self.assertEqual(undeclared,set())
        self.assertTrue(all(reason.strip() for reason in UNGATED.values()))
        # The MD family was excluded by the name of one operation; a new file
        # in it must state the kind it serves rather than inherit that.
        family={'biomolexplorer.'+path.stem for path in (cache.SOURCE_ROOT/'biomolexplorer').glob('md_*.py')}
        self.assertEqual(family-set(KIND_MODULES),set())
        self.assertEqual({kind for module in family-{'biomolexplorer.md_inputs'} for kind in KIND_MODULES[module]},
                         {'dynamics'})

    def test_an_edit_does_not_move_an_operation_that_cannot_be_given_the_kind(self):
        for filename,operation in (('zinc_retrieval.py','admet'),('zinc_retrieval.py','graphs'),
                                   ('structure_selection.py','admet'),('structure_selection.py','graphs'),
                                   ('md_inputs.py','admet'),('md_inputs.py','docking_vina'),
                                   ('gnina_engine.py','retrieve_zinc'),('gnina_engine.py','admet')):
            with self.subTest(filename=filename,operation=operation):
                self.assertEqual(self.digest_with_edit(filename,operation),self.digest(operation))

    def test_an_edit_still_moves_every_operation_the_contract_admits(self):
        from biomolexplorer.stage_cache import DISPATCH_READERS,KIND_MODULES,kind_readers
        for filename,module in (('gnina_engine.py','biomolexplorer.gnina_engine'),
                                ('md_inputs.py','biomolexplorer.md_inputs'),
                                ('zinc_retrieval.py','biomolexplorer.zinc_retrieval'),
                                ('structure_selection.py','biomolexplorer.structure_selection')):
            kinds={**KIND_MODULES,**DISPATCH_READERS}[module]
            for operation in sorted(kind_readers(kinds)):
                with self.subTest(filename=filename,operation=operation):
                    self.assertNotEqual(self.digest_with_edit(filename,operation),self.digest(operation))

    def test_hardening_the_structure_validation_moves_what_runs_it(self):
        """The direction that serves old results as new, which #154 found open.

        ``gnina_rescoring`` and ``pose_validation`` accept ``receptor_pdb`` and
        ``molecular_poses``; both kinds reach ``md_inputs.validate_structure``.
        While the MD exclusion keyed on the name ``dynamics_dock6``, tightening
        that validation left both identities where they were.
        """
        for operation in ('gnina_rescoring','pose_validation','dynamics_dock6'):
            with self.subTest(operation=operation):
                self.assertNotEqual(self.digest_with_edit('md_inputs.py',operation),self.digest(operation))

    def test_the_consensus_reads_a_bare_gnina_pose_folder_through_the_engine(self):
        """Why ``consensus`` is a reader: the ranked number comes from here.

        With no table beside the poses, ``read_scores`` falls through to
        ``read_results(folder,'gnina')``, whose score is ``pose_metrics``.
        """
        import tempfile
        from biomolexplorer.consensus_io import read_scores
        with tempfile.TemporaryDirectory() as folder:
            pose=Path(folder)/'MOL1_1ABC.lig.sdf'
            pose.write_text('MOL1\n\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n'
                            '> <minimizedAffinity>\n-7.5\n\n$$$$\n')
            rows=list(read_scores(folder,'gnina'))
        self.assertEqual([row['score'] for row in rows],[-7.5])
