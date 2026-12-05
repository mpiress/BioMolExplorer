"""PHASE-08: stage and module checkpoints in the signature model of ADR-004."""
import hashlib
import json
import os
import sqlite3
import sys
import tempfile
import time
import unittest
import zlib
from pathlib import Path
from unittest.mock import patch

from biomolexplorer import checkpoint_ledger, reuse_decisions
from biomolexplorer.catalog import new_stage
from biomolexplorer.stage_cache import configuration_key, stage_components, stage_configuration, stage_key


def ledger(path):
    return [json.loads(line) for line in Path(path).read_text().splitlines()] if Path(path).is_file() else []


class StageComponentTests(unittest.TestCase):
    def test_the_stage_key_is_unchanged_and_its_components_name_what_changed(self):
        from biomolexplorer.cache_signature import difference
        stage=new_stage('fingerprints');inputs={'stage:x':[('a.csv','f'*64)]}
        config=stage_configuration(stage,stage['parameters'],inputs,'py:/usr/bin/python3')
        self.assertEqual(stage_key(stage,stage['parameters'],inputs,'py:/usr/bin/python3'),configuration_key(config))
        changed=dict(stage['parameters'],radius=3)
        other=stage_components(stage_configuration(stage,changed,inputs,'py:/usr/bin/python3'))
        found=difference(stage_components(config),other)
        self.assertEqual([(entry['component'],entry['field'],entry['available'],entry['requested']) for entry in found],
                         [('parameters','radius',2,3)])

    def test_long_values_are_kept_by_digest(self):
        stage=new_stage('fingerprints')
        inputs={'stage:x':[('file-%d.csv'%index,'f'*64) for index in range(500)]}
        components=stage_components(stage_configuration(stage,stage['parameters'],inputs,'py:/usr/bin/python3'))
        self.assertTrue(components['inputs']['stage:x'].startswith('sha256:'))
        self.assertLess(len(json.dumps(components)),2000)


class LedgerTests(unittest.TestCase):
    def test_summary_merge_and_run_metrics(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'checkpoints.jsonl'
            with patch.dict(os.environ,{checkpoint_ledger.ENV:str(path)}):
                checkpoint_ledger.record_many('vina',[dict(key='a',outcome='reused'),dict(key='b',outcome='recomputed',seconds=4),
                                                      dict(key='c',outcome='recomputed',seconds=2,reason='signature_changed',
                                                           difference=[{'component':'tools','field':'vina','available':'1','requested':'2'}])])
                checkpoint_ledger.record('dock6','d',outcome='reused')
            path.open('a').write('{"cut')  # A line a killed worker left behind.
            summary=checkpoint_ledger.summarize(path)
            self.assertEqual(summary['vina']['units'],3);self.assertEqual(summary['vina']['reused'],1)
            self.assertEqual(summary['vina']['avoided_seconds'],3.0)  # median of 4 and 2
            self.assertEqual(summary['dock6']['avoided_seconds'],None);self.assertEqual(summary['dock6']['unknown_units'],1)
            self.assertEqual(summary['vina']['examples'][0]['reason'],'signature_changed')
            merged=checkpoint_ledger.merge(summary,summary)
            self.assertEqual(merged['vina']['units'],6);self.assertEqual(merged['vina']['reasons']['reused'],2)
            metrics=reuse_decisions.summary([{'operation':'docking_vina','checkpoint_decisions':merged}])['checkpoints']
            self.assertEqual((metrics['units'],metrics['reused']),(8,4))
            self.assertEqual(metrics['modules']['vina']['acr'],round(6/(6+12),4))

    def test_without_a_ledger_recording_does_nothing(self):
        with patch.dict(os.environ,{},clear=False):
            os.environ.pop(checkpoint_ledger.ENV,None)
            checkpoint_ledger.record('x','k','reused')
        with self.assertRaises(ValueError):
            with tempfile.TemporaryDirectory() as folder,patch.dict(os.environ,{checkpoint_ledger.ENV:folder+'/l'}):
                checkpoint_ledger.record('x','k','maybe')

    def test_oversized_lines_stay_below_the_atomic_size(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'l'
            with patch.dict(os.environ,{checkpoint_ledger.ENV:str(path)}):
                checkpoint_ledger.record('x','k','recomputed',subject='C'*10000,
                                         difference=[{'component':'parameters','field':str(i),'available':'a'*500,'requested':'b'} for i in range(20)])
            line=path.read_bytes()
            self.assertLess(len(line),4096);json.loads(line)


class FingerprintCheckpointTests(unittest.TestCase):
    def setUp(self):
        import pandas as pd
        from kernel.descriptors import Descriptors
        self.pd=pd;self.Descriptors=Descriptors
        self.folder=tempfile.TemporaryDirectory();self.addCleanup(self.folder.cleanup)
        self.ledger=Path(self.folder.name)/'checkpoints.jsonl'
        environment=patch.dict(os.environ,{'BIOMOL_CACHE_DIR':self.folder.name,'BIOMOL_REUSE_RESULTS':'1',
                                           checkpoint_ledger.ENV:str(self.ledger)})
        environment.start();self.addCleanup(environment.stop)
        self.calls=[]
        self.frame=pd.DataFrame(dict(smiles=['CCO','OCC','CCN'],molecule_chembl_id=['A','B','C']))

    def compute(self,radius=2):
        def run(frame):
            self.calls.extend(frame['smiles'].tolist())
            return self.pd.DataFrame([self.Descriptors.morgan_worker(row.smiles,row.molecule_chembl_id,radius,128) for row in frame.itertuples()])
        return run

    def database(self):
        return sqlite3.connect(Path(self.folder.name)/'calculations/molecular/fingerprints.sqlite3')

    def test_each_unit_is_recorded_and_a_protocol_change_is_explained(self):
        from biomolexplorer.molecular_cache import fingerprints
        first=fingerprints(self.frame,self.compute(),'morgan',2,128)
        # CCO and OCC are one molecule: one unit, computed once.
        self.assertEqual(len(self.calls),2)
        self.assertEqual([entry['reason'] for entry in ledger(self.ledger)],['no_candidate','no_candidate'])
        self.ledger.unlink()
        again=fingerprints(self.frame,self.compute(),'morgan',2,128)
        self.assertEqual(again['fingerprint'].tolist(),first['fingerprint'].tolist());self.assertEqual(len(self.calls),2)
        self.assertEqual({entry['outcome'] for entry in ledger(self.ledger)},{'reused'})
        self.ledger.unlink()
        fingerprints(self.frame,self.compute(3),'morgan',3,128)
        entries=ledger(self.ledger)
        self.assertEqual({entry['reason'] for entry in entries},{'signature_changed'})
        self.assertEqual([(d['component'],d['field'],d['available'],d['requested']) for d in entries[0]['difference']],
                         [('parameters','radius',2,3)])

    def test_entries_of_the_first_schema_are_verified_carried_over_and_left_untouched(self):
        from biomolexplorer.molecular_cache import _legacy_protocol,fingerprints,protocol_components,_schema
        from rdkit import Chem
        legacy=_legacy_protocol(protocol_components('morgan',2,128))
        vector=self.compute()(self.frame.iloc[[0]])['fingerprint'][0];self.calls.clear()
        payload=zlib.compress(json.dumps(list(vector),separators=(',',':'),default=int).encode())
        smiles=Chem.MolToSmiles(Chem.MolFromSmiles('CCO'),isomericSmiles=True)
        key=hashlib.sha256((legacy+'\n'+smiles).encode()).hexdigest()
        Path(self.folder.name,'calculations/molecular').mkdir(parents=True)
        with self.database() as db:
            _schema(db);db.execute('INSERT INTO entries VALUES (?,?,?,?,?)',(key,smiles,legacy,payload,hashlib.sha256(payload).hexdigest()))
        before=self.database().execute('SELECT * FROM entries').fetchall()
        values=fingerprints(self.frame,self.compute(),'morgan',2,128)
        self.assertEqual(self.calls,['CCN'])  # Only the molecule with no entry.
        self.assertEqual(values['fingerprint'][0],list(vector))
        self.assertEqual(self.database().execute('SELECT * FROM entries').fetchall(),before)
        self.assertEqual(self.database().execute('SELECT COUNT(*) FROM signed').fetchone()[0],2)

    def test_a_damaged_entry_is_recomputed_and_says_so(self):
        from biomolexplorer.molecular_cache import fingerprints
        fingerprints(self.frame,self.compute(),'morgan',2,128);self.ledger.unlink();self.calls.clear()
        with self.database() as db:db.execute("UPDATE signed SET payload=X'00' WHERE label='CCN'")
        fingerprints(self.frame,self.compute(),'morgan',2,128)
        self.assertEqual(self.calls,['CCN'])
        self.assertIn('content_changed',[entry['reason'] for entry in ledger(self.ledger)])


class AdmetDescriptorTests(unittest.TestCase):
    def setUp(self):
        from caad.admet import MoleculeEvaluator
        self.folder=tempfile.TemporaryDirectory();self.addCleanup(self.folder.cleanup)
        self.ledger=Path(self.folder.name)/'checkpoints.jsonl'
        environment=patch.dict(os.environ,{checkpoint_ledger.ENV:str(self.ledger),'BIOMOL_REUSE_PREPARATIONS':'1'})
        environment.start();self.addCleanup(environment.stop)
        os.environ.pop('BIOMOL_PREPARATION_CACHE',None)
        self.evaluator=MoleculeEvaluator()

    def cache(self,alerts=('PAINS',)):
        from biomolexplorer.admet_descriptors import DescriptorCache
        return DescriptorCache(self.folder.name,self.evaluator,list(alerts),False)

    def test_reuse_and_an_alert_catalog_change_are_recorded_and_explained(self):
        from biomolexplorer import admet_descriptors
        cache=self.cache();first=cache.get('CCO');cache.flush()
        self.assertEqual(ledger(self.ledger)[0]['reason'],'no_candidate');self.ledger.unlink()
        with patch.object(admet_descriptors,'calculate',side_effect=AssertionError('recomputed')):
            again=self.cache();self.assertEqual(again.get('CCO'),first);again.flush()
        self.assertEqual(ledger(self.ledger)[0]['outcome'],'reused');self.ledger.unlink()
        other=self.cache(('PAINS','BRENK'));other.get('CCO');other.flush()
        entry=ledger(self.ledger)[0]
        self.assertEqual(entry['reason'],'signature_changed')
        self.assertEqual([(d['component'],d['field']) for d in entry['difference']],[('parameters','alerts')])

    def test_entries_of_the_previous_recipe_are_carried_over(self):
        from rdkit import rdBase
        from caad.admet import MoleculeEvaluator
        import inspect
        from biomolexplorer import admet_descriptors
        from biomolexplorer.calculation_cache import CalculationCache,identity
        from biomolexplorer.stage_cache import file_digest
        recipe=dict(rdkit=rdBase.rdkitVersion,evaluator=file_digest(inspect.getfile(MoleculeEvaluator)),
                    wrapper=admet_descriptors.LEGACY_WRAPPERS[-1],alerts=['PAINS'],legacy=False)
        stored={'MW':1.0,'marker':'from the previous release'}
        CalculationCache(admet_descriptors.NAMESPACE,self.folder.name).remember(identity(dict(recipe,smiles='CCO')),{},dict(properties=stored))
        with patch.object(admet_descriptors,'calculate',side_effect=AssertionError('recomputed')):
            cache=self.cache();self.assertEqual(cache.get('CCO'),stored);cache.flush()
        self.assertEqual(ledger(self.ledger)[0]['outcome'],'reused')
        with patch.object(admet_descriptors,'calculate',side_effect=AssertionError('recomputed')):
            self.assertEqual(self.cache().get('CCO'),stored)  # Now under its signature.


class PipelineDecisionTests(unittest.TestCase):
    def setUp(self):
        from biomolexplorer.workspace import WorkspaceStore
        self.temp=tempfile.TemporaryDirectory(prefix='biomol signatures ');self.addCleanup(self.temp.cleanup)
        self.store=WorkspaceStore(Path(self.temp.name)/'workspace')
        self.owner=self.store.register('Owner','owner-signatures@example.org','owner-password-2026')
        self.pid=self.store.create_project(self.owner,'Signatures')['id']

    def run_pipeline(self):
        from biomolexplorer.pipeline import PipelineService
        service=PipelineService(self.store,worker_python=sys.executable)
        try:
            run=service.submit(self.owner,self.pid)
            for _ in range(2400):
                run=self.store.get_run(self.owner,run['id'])
                if run['status'] not in ('queued','running'):break
                time.sleep(.025)
        finally:service.close()
        self.assertEqual(run['status'],'succeeded',run.get('error'))
        return run

    def test_a_recomputed_stage_says_which_component_changed_and_reports_its_checkpoints(self):
        ticket=self.store.prepare_upload(self.owner,self.pid,'compounds.csv','compounds')
        (self.store.staging/ticket).write_text('name,smiles\nMOL1,CCO\nMOL2,CCN\nMOL3,c1ccccc1\n')
        asset=self.store.finish_upload(self.owner,ticket)
        source=new_stage('retrieve_compounds');source['provided_results']={'kind':'compounds','asset_ids':[asset]}
        fingerprints=new_stage('fingerprints');fingerprints['bindings']={'base_input_path':{'stage':source['id'],'selector':'compounds.csv'}}
        project=self.store.project(self.owner,self.pid)
        self.store.save_pipeline(self.owner,self.pid,[source,fingerprints],project['revision'])
        first=self.run_pipeline()
        stage=next(s for s in first['stages'] if s['operation']=='fingerprints')
        self.assertIn('cache_components',stage)
        self.assertEqual(stage['reuse_decision']['reason'],'no_candidate')
        self.assertEqual(stage['checkpoint_decisions']['fingerprints']['recomputed'],3)
        second=self.run_pipeline()
        stage=next(s for s in second['stages'] if s['operation']=='fingerprints')
        self.assertEqual(stage['reuse_decision']['outcome'],'reused')
        project=self.store.project(self.owner,self.pid)
        changed=[dict(s,parameters=dict(s['parameters'],radius=3)) if s['operation']=='fingerprints' else s for s in project['pipeline']]
        self.store.save_pipeline(self.owner,self.pid,changed,project['revision'],prune_results=True)
        third=self.run_pipeline()
        stage=next(s for s in third['stages'] if s['operation']=='fingerprints')
        decision=stage['reuse_decision']
        self.assertEqual(decision['reason'],'signature_changed')
        self.assertIn(('parameters','radius',2,3),[(d['component'],d['field'],d['available'],d['requested']) for d in decision['difference']])
        self.assertIn('radius',decision['explanation'])
        modules=stage['checkpoint_decisions']['fingerprints']
        self.assertEqual(modules['reasons'],{'signature_changed':3})
        # The second run adopted the result without computing a key, so the
        # block has the signatures of the two runs that computed it.
        with self.store.connect() as db:
            self.assertEqual(db.execute('SELECT COUNT(*) FROM stage_signatures WHERE project_id=? AND stage_id=?',
                                        (self.pid,stage['id'])).fetchone()[0],2)


if __name__=='__main__':
    unittest.main()


import test_ligand_preparation_performance as preparation_harness


class LigandPreparationCheckpointTests(unittest.TestCase):
    """The ligand cache keeps its key and records each compound with a reason."""
    _harness=preparation_harness.PreparationPerformanceTests
    PDBQT,MOL2,_run=_harness.PDBQT,_harness.MOL2,_harness._run
    convert=staticmethod(_harness.convert)
    prepare,write,run_batch=_harness.prepare,_harness.write,_harness.run_batch

    def setUp(self):
        self._harness.setUp(self)
        self.ledger=self.root/'checkpoints.jsonl'
        self.stack.enter_context(patch.dict(os.environ,{checkpoint_ledger.ENV:str(self.ledger)}))

    def decisions(self):
        entries=[entry for entry in ledger(self.ledger) if entry['namespace']=='ligand_preparation']
        self.ledger.unlink(missing_ok=True)
        return sorted((entry['subject'],entry['outcome'],entry['reason']) for entry in entries),entries

    def test_the_key_is_the_one_earlier_releases_computed(self):
        from biomolexplorer.ligand_cache import LigandCache
        cache=LigandCache(self.root/'out')
        options=dict(charge_type='gas',minimize=True)
        request=dict(version=1,code='A',structure=dict(smiles='CCO'),options=options,ph=7.4,
                     engines='shared-mol2-v1',software=cache.identity)
        expected=hashlib.sha256(json.dumps(request,sort_keys=True,allow_nan=False).encode()).hexdigest()
        row=dict(molecule_chembl_id='A',canonical_smiles='CCO')
        self.assertEqual(cache.shared_key(row,self.dataset,options,7.4),expected)
        self.assertEqual(cache.components(row,self.dataset,options,7.4)['inputs'],dict(code='A',smiles='CCO'))

    def test_each_compound_is_recorded_and_a_charge_change_is_explained(self):
        self.run_batch('first')
        self.assertEqual(self.decisions()[0],[('A','recomputed','no_candidate'),('B','recomputed','no_candidate')])
        self.run_batch('second')
        self.assertEqual(self.decisions()[0],[('A','reused','reused'),('B','reused','reused')])
        self.run_batch('charge',config={'ligand':{'charge_type':'am1'}})
        summary,entries=self.decisions()
        self.assertEqual(summary,[('A','recomputed','signature_changed'),('B','recomputed','signature_changed')])
        self.assertEqual({(d['component'],d['field']) for d in entries[0]['difference']},{('parameters','options')})
        self.assertEqual(self.runner.call_count,4)

    def test_entries_without_components_are_reused_and_then_explain_later_misses(self):
        self.run_batch('first');self.decisions()
        # An entry published by an earlier release: no components, no index.
        import shutil
        shutil.rmtree(self.cache/'.subjects')
        for manifest in self.cache.glob('*/manifest.json'):
            value=json.loads(manifest.read_text());value.pop('components');manifest.write_text(json.dumps(value))
        self.run_batch('second')
        self.assertEqual({outcome for _,outcome,_ in self.decisions()[0]},{'reused'})
        self.run_batch('ph',ph=6.5)
        summary,entries=self.decisions()
        self.assertEqual({reason for _,_,reason in summary},{'signature_changed'})
        self.assertEqual([(d['component'],d['field'],d['available'],d['requested']) for d in entries[0]['difference']],
                         [('parameters','ph',7.4,6.5)])

    def test_a_damaged_entry_is_recomputed_and_says_so(self):
        self.run_batch('first');self.decisions()
        for path in self.cache.glob('*/ligand.*'):path.write_text('damaged')
        self.run_batch('second')
        self.assertEqual({reason for _,_,reason in self.decisions()[0]},{'content_changed'})


class ReceptorPreparationCheckpointTests(unittest.TestCase):
    def setUp(self):
        self.folder=tempfile.TemporaryDirectory();self.addCleanup(self.folder.cleanup)
        self.root=Path(self.folder.name);self.ledger=self.root/'checkpoints.jsonl'
        environment=patch.dict(os.environ,{'BIOMOL_CACHE_DIR':str(self.root/'cache'),'BIOMOL_REUSE_RESULTS':'1',
                                           checkpoint_ledger.ENV:str(self.ledger)})
        environment.start();self.addCleanup(environment.stop)
        self.source=self.root/'1ABC.pdb';self.source.write_text('END\n')
        self.prepared=self.root/'prepared';self.prepared.mkdir()
        self.record=['1ABC','LIG',1,'A']

    def prepare(self,key):
        from biomolexplorer import preparation_cache
        for suffix in ('.dockprep.mol2','.noH.pdb'):(self.prepared/('1ABC_A'+suffix)).write_text('receptor '+suffix)
        preparation_cache.publish(key,self.prepared,'1ABC_A')

    def test_reuse_and_a_ph_change_are_recorded_and_explained(self):
        from biomolexplorer import preparation_cache
        key=preparation_cache.receptor_key(self.source,self.record,{},7.4)
        self.assertFalse(preparation_cache.restore(key,self.prepared,'1ABC_A'))
        self.prepare(key)
        self.assertTrue(preparation_cache.restore(key,self.prepared,'1ABC_A'))
        changed=preparation_cache.receptor_key(self.source,self.record,{},6.5)
        self.assertFalse(preparation_cache.restore(changed,self.prepared,'1ABC_A'))
        self.prepare(changed)
        entries=ledger(self.ledger)
        self.assertEqual([(e['namespace'],e['outcome'],e['reason'],e['subject']) for e in entries],
            [('receptor_preparation','recomputed','no_candidate','1ABC_A'),('receptor_preparation','reused','reused','1ABC_A'),
             ('receptor_preparation','recomputed','signature_changed','1ABC_A')])
        self.assertEqual([(d['component'],d['field'],d['available'],d['requested']) for d in entries[2]['difference']],
                         [('parameters','ph',7.4,6.5)])
        # Receptors are prepared in one Chimera session; the time is not guessed.
        self.assertIsNone(checkpoint_ledger.summarize(self.ledger)['receptor_preparation']['avoided_seconds'])


class StructurePreparationCheckpointTests(unittest.TestCase):
    def setUp(self):
        self.folder=tempfile.TemporaryDirectory();self.addCleanup(self.folder.cleanup)
        self.root=Path(self.folder.name);self.ledger=self.root/'checkpoints.jsonl'
        environment=patch.dict(os.environ,{checkpoint_ledger.ENV:str(self.ledger)})
        environment.start();self.addCleanup(environment.stop)
        self.source=self.root/'source';self.source.mkdir();(self.source/'1ABC.pdb').write_text('END\n')
        self.prepared=self.root/'prepared';self.prepared.mkdir()
        self.record=['1ABC','LIG',1,'A']

    def run_preparation(self,ph):
        import pandas as pd
        from biomolexplorer.structure_cache import StructureCache
        cache=StructureCache(self.source,self.prepared,{},'gas',ph)
        ready=cache.restore(self.record)
        if not all(ready):
            for name in ('1ABC_A.dockprep.pdb','1ABC_LIG_1A.dockprep.mol2'):(self.prepared/name).write_text(name)
            pd.DataFrame({'1ABC_LIG_1A':[1.0,2.0,3.0]}).to_csv(self.prepared/'centers.csv',index=False)
            cache.remember(self.record)
        return ready

    def test_receptor_and_reference_ligand_are_recorded_and_a_ph_change_is_explained(self):
        self.assertEqual(self.run_preparation(7.4),(False,False))
        self.assertEqual(self.run_preparation(7.4),(True,True))
        self.assertEqual(self.run_preparation(6.5),(False,False))
        entries=ledger(self.ledger)
        self.assertEqual([(e['subject'],e['outcome'],e['reason']) for e in entries],
            [('1ABC_A','recomputed','no_candidate'),('1ABC|LIG|1|A','recomputed','no_candidate'),
             ('1ABC_A','reused','reused'),('1ABC|LIG|1|A','reused','reused'),
             ('1ABC_A','recomputed','signature_changed'),('1ABC|LIG|1|A','recomputed','signature_changed')])
        self.assertEqual([(d['component'],d['field']) for d in entries[4]['difference']],[('parameters','ph')])
        # The reference ligand's key includes the receptor key: that is the input that changed.
        self.assertEqual([(d['component'],d['field']) for d in entries[5]['difference']],[('inputs','receptor')])


class CalculationCheckpointTests(unittest.TestCase):
    """Vina, DOCK6, MD and charges go through ``CalculationCache``: one recording for all."""
    def setUp(self):
        self.folder=tempfile.TemporaryDirectory();self.addCleanup(self.folder.cleanup)
        self.root=Path(self.folder.name);self.ledger=self.root/'checkpoints.jsonl'
        environment=patch.dict(os.environ,{checkpoint_ledger.ENV:str(self.ledger),'BIOMOL_REUSE_PREPARATIONS':'1'})
        environment.start();self.addCleanup(environment.stop)
        os.environ.pop('BIOMOL_PREPARATION_CACHE',None)
        self.output=self.root/'pose.pdbqt'

    def cache(self):
        from biomolexplorer.calculation_cache import CalculationCache
        return CalculationCache('vina',self.root)

    def dock(self,cache,recipe,compound='CHEMBL1'):
        from biomolexplorer.calculation_cache import identity
        key=identity(recipe)
        # The pre-check miss and the locked miss of one unit are one decision.
        if cache.restore(key,{'pose':self.output}) is None and cache.restore(key,{'pose':self.output}) is None:
            self.output.write_text('pose of '+json.dumps(recipe))
            cache.remember(key,{'pose':self.output},dict(recipe=recipe,compound_identifier=compound,receptor_identifier='1ABC_A'))
        return key

    def decisions(self):
        entries=ledger(self.ledger);self.ledger.unlink(missing_ok=True)
        return entries

    def test_reuse_and_a_changed_option_are_recorded_and_explained(self):
        recipe=dict(exhaustiveness=8,ligand='sha-ligand',receptor='sha-receptor')
        self.dock(self.cache(),recipe)
        self.assertEqual([(e['namespace'],e['outcome'],e['reason'],e['subject']) for e in self.decisions()],
                         [('vina','recomputed','no_candidate','CHEMBL1')])
        self.dock(self.cache(),recipe)
        self.assertEqual([(e['outcome'],e['reason']) for e in self.decisions()],[('reused','reused')])
        self.dock(self.cache(),dict(recipe,exhaustiveness=16))
        entry,=self.decisions()
        self.assertEqual((entry['outcome'],entry['reason']),('recomputed','signature_changed'))
        self.assertEqual(entry['difference'],[{'component':'recipe','field':'exhaustiveness','available':8,'requested':16}])
        # Another compound is another unit, not a changed signature.
        self.dock(self.cache(),dict(recipe,ligand='other'),compound='CHEMBL2')
        self.assertEqual([e['reason'] for e in self.decisions()],['no_candidate'])

    def test_a_damaged_object_and_disabled_reuse_say_so(self):
        recipe=dict(exhaustiveness=8)
        cache=self.cache();key=self.dock(cache,recipe);self.decisions()
        with cache.connect() as db:digest=db.execute('SELECT sha256 FROM artifacts WHERE experiment_key=?',(key,)).fetchone()[0]
        path=cache.object_path(digest);path.chmod(0o644);path.write_text('damaged')
        self.dock(self.cache(),recipe)
        self.assertEqual([e['reason'] for e in self.decisions()],['content_changed'])
        with patch.dict(os.environ,{'BIOMOL_REUSE_PREPARATIONS':'0'}):self.dock(self.cache(),recipe)
        self.assertEqual([e['reason'] for e in self.decisions()],['reuse_disabled'])

    def test_a_cache_that_records_its_own_units_is_not_recorded_twice(self):
        cache=self.cache();cache.ledger=False
        self.dock(cache,dict(exhaustiveness=8))
        self.assertEqual(self.decisions(),[])


import importlib.util


@unittest.skipUnless(importlib.util.find_spec('vina'),'Vina Python API is not installed')
class RealVinaCheckpointTests(unittest.TestCase):
    def test_the_native_worker_records_its_poses_and_a_changed_exhaustiveness(self):
        from biomolexplorer.vina_batch import run_resilient
        with tempfile.TemporaryDirectory(prefix='bme ledger ') as folder:
            root=Path(folder);journal=root/'checkpoints.jsonl'
            atom='ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n'
            (root/'rec.pdbqt').write_text(atom)
            def configurations(exhaustiveness):
                configs=[]
                for kind in ('OA','NA'):
                    (root/(kind+'.pdbqt')).write_text('ROOT\n'+atom+
                        f'ATOM      2  X   UNL A   1       1.400   0.000   0.000  1.00  0.00     0.000 {kind}\nENDROOT\nTORSDOF 0\n')
                    config=root/(kind+'.vina')
                    config.write_text(f'receptor = rec.pdbqt\nligand = {kind}.pdbqt\nout = {kind}.out.pdbqt\n'
                        'center_x = 0\ncenter_y = 0\ncenter_z = 0\nsize_x = 6\nsize_y = 6\nsize_z = 6\n'
                        f'cpu = 1\nseed = 73\nverbosity = 0\nexhaustiveness = {exhaustiveness}\nnum_modes = 1\n')
                    configs.append(config)
                return configs
            def run(exhaustiveness):
                run_resilient(configurations(exhaustiveness),root)
                entries=ledger(journal);journal.unlink(missing_ok=True)
                return entries
            with patch.dict(os.environ,{'PYTHONPATH':str(Path(__file__).parents[1]/'src'),
                                       'BIOMOL_PREPARATION_CACHE':str(root/'cache/ligands'),
                                       'BIOMOL_REUSE_PREPARATIONS':'1',checkpoint_ledger.ENV:str(journal)}):
                first=run(1)
                self.assertEqual(sorted((e['outcome'],e['reason']) for e in first),[('recomputed','no_candidate')]*2)
                self.assertTrue(all(e['seconds']>0 for e in first))
                self.assertEqual(sorted(e['outcome'] for e in run(1)),['reused','reused'])
                changed=run(2)
                self.assertEqual({e['reason'] for e in changed},{'signature_changed'})
                self.assertIn('exhaustiveness',[d['field'] for d in changed[0]['difference']])


import test_molecular_dynamics as dynamics_harness


class DynamicsCheckpointTests(unittest.TestCase):
    """One simulation is one unit: the MD wrapper records it with its components."""
    _harness=dynamics_harness.MDPairCacheTests
    compute,run_batch,seed=_harness.compute,_harness.run_batch,_harness.seed

    def setUp(self):
        self._harness.setUp(self)
        self.ledger=self.root/'checkpoints.jsonl'
        self.stack.enter_context(patch.dict(os.environ,{checkpoint_ledger.ENV:str(self.ledger),
            'BIOMOL_PREPARATION_CACHE':str(self.root/'cache'/'preparations'),'BIOMOL_REUSE_PREPARATIONS':'1'}))

    def decisions(self):
        entries=[entry for entry in ledger(self.ledger) if entry['namespace']=='molecular-dynamics']
        self.ledger.unlink(missing_ok=True)
        return entries

    def test_each_pair_is_recorded_once_and_a_changed_setting_is_explained(self):
        self.run_batch('first',self.pairs[:2])
        first=self.decisions()
        self.assertEqual(sorted((e['outcome'],e['reason']) for e in first),[('recomputed','no_candidate')]*2)
        self.assertEqual({e['subject'] for e in first},{pair['id'] for pair in self.pairs[:2]})
        self.assertTrue(all(e['seconds'] is not None for e in first))
        self.run_batch('second',self.pairs[:2])
        self.assertEqual(sorted((e['outcome'],e['reason']) for e in self.decisions()),[('reused','reused')]*2)
        self.run_batch('changed',self.pairs[:2],amber_score_temperature=310.)
        changed=self.decisions()
        self.assertEqual({(e['outcome'],e['reason']) for e in changed},{('recomputed','signature_changed')})
        self.assertEqual([(d['component'],d['field'],d['available'],d['requested']) for d in changed[0]['difference']],
                         [('parameters','amber_score_temperature',300.,310.)])
        self.assertEqual(self.runner.call_count,4)

    def test_a_damaged_object_and_disabled_reuse_say_so(self):
        self.run_batch('first',self.pairs[:1]);self.decisions()
        objects=sorted((self.root/'cache'/'calculations'/'objects').rglob('*'))
        damaged=[path for path in objects if path.is_file()]
        self.assertTrue(damaged)
        for path in damaged:
            path.chmod(0o644);path.write_text('damaged')
        self.run_batch('damaged',self.pairs[:1])
        self.assertEqual([(e['outcome'],e['reason']) for e in self.decisions()],[('recomputed','content_changed')])
        with patch.dict(os.environ,{'BIOMOL_REUSE_PREPARATIONS':'0'}):
            self.run_batch('off',self.pairs[:1])
        self.assertEqual([(e['outcome'],e['reason']) for e in self.decisions()],[('recomputed','reuse_disabled')])

    def test_a_seeded_run_is_recorded_and_a_tampered_seed_says_so(self):
        self.run_batch('first',self.pairs[:1]);self.decisions()
        seed=self.seed('first')
        with patch.dict(os.environ,{'BIOMOL_PREPARATION_CACHE':str(self.root/'empty-b'/'preparations')}):
            self.assertEqual(self.run_batch('seeded',self.pairs[:1],seed)[0]['md_reused'],1)
            self.assertEqual([(e['outcome'],e['reason']) for e in self.decisions()],[('reused','reused')])
        next(Path(seed).rglob('final.pdb')).write_text('tampered')
        with patch.dict(os.environ,{'BIOMOL_PREPARATION_CACHE':str(self.root/'empty-c'/'preparations')}):
            self.assertEqual(self.run_batch('tampered',self.pairs[:1],seed)[0]['md_reused'],0)
            self.assertEqual([(e['outcome'],e['reason']) for e in self.decisions()],[('recomputed','content_changed')])

    def test_the_components_read_the_request_of_the_pair(self):
        from wrappers.dynamics import pair_components
        request=dict(version=2,settings=dict(amber_score_md_steps=3000),software=dict(tools={'dock6':'abc'},adapter={'md_engine.py':'def'}),
                     receptor='sha-receptor',ligand=dict(compound='CHEMBL1',pose='sha-pose'))
        components=pair_components(request,request['software'])
        self.assertEqual(components['operation'],'molecular_dynamics')
        self.assertEqual(components['operation_version'],2)
        self.assertEqual(components['parameters'],dict(amber_score_md_steps=3000))
        self.assertEqual(components['inputs'],dict(receptor='sha-receptor',ligand_compound='CHEMBL1',ligand_pose='sha-pose'))
        self.assertEqual(components['tools'],{'tools':_digest_of({'dock6':'abc'})})
        self.assertEqual(components['implementation'],_digest_of({'md_engine.py':'def'}))


def _digest_of(value):
    from wrappers.dynamics import _digest
    return _digest(value)


class PubChemCheckpointTests(unittest.TestCase):
    """A cached PubChem response is a retrieval checkpoint: one record per request."""
    def setUp(self):
        self.folder=tempfile.TemporaryDirectory();self.addCleanup(self.folder.cleanup)
        self.root=Path(self.folder.name);self.ledger=self.root/'checkpoints.jsonl'
        environment=patch.dict(os.environ,{checkpoint_ledger.ENV:str(self.ledger),
                                           'BIOMOL_CACHE_DIR':str(self.root/'cache')})
        environment.start();self.addCleanup(environment.stop)
        slot=patch('crawlers.pubchem.wait_for_slot')
        slot.start();self.addCleanup(slot.stop)
        self.calls=[]

    def crawler(self,threshold=75):
        from unittest.mock import Mock
        from crawlers.pubchem import PubChemSimilarMols
        crawler=PubChemSimilarMols(self.root/'out',threshold=threshold)
        crawler.session=Mock()
        def post(url,data,params,timeout):
            self.calls.append((url,dict(data)))
            if '/fastsimilarity_2d/' in url:result={'IdentifierList':{'CID':[7]}}
            elif '/smiles/cids/' in url:result={'IdentifierList':{'CID':[1]}}
            else:result={'PropertyTable':{'Properties':[{'CID':int(cid),'SMILES':'CCC','MolecularWeight':'44',
                        'InChIKey':'key'+cid} for cid in str(data['cid']).split(',')]}}
            response=Mock(status_code=200);response.json.return_value=result
            return response
        crawler.session.post.side_effect=post
        return crawler

    def references(self):
        import pandas as pd
        return pd.DataFrame([{'molecule_chembl_id':'CHEMBL1','canonical_smiles':'CCO'},
                             {'molecule_chembl_id':'CHEMBL2','canonical_smiles':'CCN'}])

    def decisions(self):
        entries=[entry for entry in ledger(self.ledger) if entry['namespace']=='pubchem']
        self.ledger.unlink(missing_ok=True)
        return entries

    def test_each_response_is_recorded_and_a_changed_threshold_is_explained(self):
        self.crawler().search(self.references())
        first=self.decisions()
        self.assertEqual(sorted((e['outcome'],e['reason']) for e in first),[('recomputed','no_candidate')]*5)
        self.assertTrue(all(e['seconds'] is not None for e in first))
        self.assertEqual({e['subject'] for e in first},
            {'smiles/cids smiles:CCO','smiles/cids smiles:CCN',
             'fastsimilarity_2d/smiles/cids smiles:CCO','fastsimilarity_2d/smiles/cids smiles:CCN',
             'cid/property/* cids:'+hashlib.sha256(b'7').hexdigest()[:16]})
        self.crawler().search(self.references())
        self.assertEqual(sorted((e['outcome'],e['reason']) for e in self.decisions()),[('reused','reused')]*5)
        self.assertEqual(len(self.calls),5)
        self.crawler(threshold=90).search(self.references())
        changed=self.decisions()
        self.assertEqual(sorted((e['outcome'],e['reason']) for e in changed),
                         [('recomputed','signature_changed')]*2+[('reused','reused')]*3)
        difference=[e['difference'] for e in changed if e['outcome']=='recomputed'][0]
        self.assertEqual([(d['component'],d['field'],d['available'],d['requested']) for d in difference],
                         [('parameters','Threshold',75,90)])

    def test_an_unreadable_response_is_a_miss_and_says_so(self):
        crawler=self.crawler()
        crawler._request('smiles/cids/JSON',{'smiles':'CCO'});self.decisions()
        cached,=sorted(crawler.cache_path.glob('*.json'))
        cached.write_text('{truncated')
        self.assertEqual(crawler._request('smiles/cids/JSON',{'smiles':'CCO'}),{'IdentifierList':{'CID':[1]}})
        self.assertEqual([(e['outcome'],e['reason']) for e in self.decisions()],[('recomputed','content_changed')])

    def test_an_incomplete_property_response_of_an_earlier_release_is_replaced(self):
        crawler=self.crawler()
        endpoint='cid/property/SMILES,InChIKey/JSON'
        # An earlier release could write a response missing a CID; a run that
        # found one could only fail, every time, with no way to replace it.
        from biomolexplorer.storage import write_json
        key=hashlib.sha256(json.dumps([endpoint,{'cid':'7,8'},None],sort_keys=True).encode()).hexdigest()
        write_json({'PropertyTable':{'Properties':[{'CID':7,'SMILES':'CCC'}]}},crawler.cache_path/(key+'.json'))
        result=crawler._request(endpoint,{'cid':'7,8'})
        self.assertEqual({p['CID'] for p in result['PropertyTable']['Properties']},{7,8})
        self.assertEqual([(e['outcome'],e['reason']) for e in self.decisions()],[('recomputed','content_changed')])

    def test_the_components_read_the_question_asked(self):
        from crawlers.pubchem import SERVICE,request_components
        components,subject=request_components('cid/property/InChIKey,SMILES/JSON',{'cid':'9,8'})
        self.assertEqual(components['operation'],'pubchem:cid/property/*')
        self.assertEqual(components['parameters'],{'properties':['InChIKey','SMILES']})
        self.assertEqual(components['inputs'],{'cid_count':2,'cids':'sha256:'+hashlib.sha256(b'9,8').hexdigest()})
        self.assertEqual(components['tools'],{'service':SERVICE})
        self.assertIsNone(components['implementation'])
        self.assertEqual(subject,'cid/property/* cids:'+hashlib.sha256(b'9,8').hexdigest()[:16])
        components,subject=request_components('fastsimilarity_2d/smiles/cids/JSON',{'smiles':'CCO'},
                                              {'Threshold':75,'MaxRecords':1000})
        self.assertEqual(components['operation'],'pubchem:fastsimilarity_2d/smiles/cids')
        self.assertEqual(components['parameters'],{'Threshold':75,'MaxRecords':1000})
        self.assertEqual((components['inputs'],subject),
                         ({'smiles':'CCO'},'fastsimilarity_2d/smiles/cids smiles:CCO'))


CCD='data_LIG\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\nLIG C1 C\n'


class ChemicalComponentCheckpointTests(unittest.TestCase):
    """A retained wwPDB definition is a download this run avoided."""
    def setUp(self):
        self.folder=tempfile.TemporaryDirectory();self.addCleanup(self.folder.cleanup)
        self.root=Path(self.folder.name);self.ledger=self.root/'checkpoints.jsonl'
        environment=patch.dict(os.environ,{checkpoint_ledger.ENV:str(self.ledger)})
        environment.start();self.addCleanup(environment.stop)
        os.environ.pop('BIOMOL_CCD_PATH',None)

    def decisions(self):
        entries=[entry for entry in ledger(self.ledger) if entry['namespace']=='chemical-components']
        self.ledger.unlink(missing_ok=True)
        return entries

    def test_the_definition_is_downloaded_once_and_then_reused(self):
        from unittest.mock import Mock
        from biomolexplorer.structure_selection import component_path
        response=Mock(status_code=200,text=CCD)
        with patch('requests.get',return_value=response) as get:
            first=component_path('LIG',self.root,{})
            self.assertEqual([(e['outcome'],e['reason'],e['subject']) for e in self.decisions()],
                             [('recomputed','no_candidate','LIG')])
            self.assertEqual(component_path('LIG',self.root,{}),first)
            self.assertEqual([(e['outcome'],e['subject']) for e in self.decisions()],[('reused','LIG')])
            self.assertEqual(get.call_count,1)
