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
