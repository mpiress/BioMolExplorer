"""PHASE-07: provenance levels, integrity, recovery, legacy indexing, lifecycle and archives."""
import copy
import hashlib
import json
import os
import random
import sqlite3
import sys
import tempfile
import time
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch
from uuid import uuid4

from biomolexplorer import history_compaction, lifecycle, legacy_index
from biomolexplorer.catalog import new_stage
from biomolexplorer.integrity import assess as assess_integrity
from biomolexplorer.pipeline import PipelineService
from biomolexplorer.project_state import read_snapshot, rollback
from biomolexplorer.provenance import FULL, NONE, PARTIAL, assess, refusal, reusable
from biomolexplorer.recovery import rebuild_catalog
from biomolexplorer.workspace import WorkspaceStore


def tree(root):
    """Every file below ``root`` with its bytes digest, size and mtime."""
    found={}
    for path in sorted(Path(root).rglob('*')):
        if path.is_file() and not path.is_symlink():
            info=path.stat()
            found[str(path.relative_to(root))]=(hashlib.sha256(path.read_bytes()).hexdigest(),info.st_size,info.st_mtime_ns)
    return found


class ProvenanceLevelTests(unittest.TestCase):
    def stage(self,**changes):
        value=dict(status='succeeded',configuration={'operation':'admet','parameters':{},'bindings':{}},
                   artifacts=['/p/out.csv'],artifact_manifest={'/p/out.csv':'a'*64},processing_version='v')
        value.update(changes);return value

    def test_full_partial_and_none(self):
        self.assertEqual(assess(self.stage())['level'],FULL)
        partial=self.stage(configuration={'operation':'admet','parameters':{},'bindings':{'base_input_path':{'stage':'x'}}})
        self.assertEqual(assess(partial),{'level':PARTIAL,'reasons':['missing_input_hashes']})
        self.assertEqual(assess(dict(partial,input_manifest={'/in.csv':'b'*64}))['level'],FULL)
        for change,reason in (({'configuration':{}},'missing_configuration'),
                              ({'artifact_manifest':{}},'missing_output_hashes'),
                              ({'artifact_manifest':{'/p/out.csv':None}},'missing_output_hashes'),
                              ({'processing_version':None},'missing_software_identity')):
            found=assess(self.stage(**change))
            self.assertEqual(found['level'],NONE,change);self.assertIn(reason,found['reasons'])

    def test_recorded_skip_has_nothing_to_hash(self):
        self.assertEqual(assess(self.stage(artifacts=[],artifact_manifest={},skip_reason='empty'))['level'],FULL)
        self.assertEqual(assess(self.stage(artifacts=[],artifact_manifest={}))['level'],NONE)

    def test_stage_is_as_weak_as_its_weakest_succeeded_batch(self):
        good=dict(status='succeeded',artifacts=['/b'],artifact_manifest={'/b':'c'*64})
        weak=dict(status='succeeded',artifacts=['/c'],artifact_manifest={})
        stage=self.stage(batches=[good])
        self.assertEqual(assess(stage)['level'],FULL)  # software inherited from the stage
        self.assertEqual(assess(self.stage(batches=[good,weak]))['level'],NONE)
        # Batches of the version-1 cache recorded no status and are not assessed.
        self.assertEqual(assess(self.stage(batches=[dict(weak,status=None)]))['level'],FULL)

    def test_refusal_is_a_recorded_reuse_decision(self):
        self.assertIsNone(refusal(self.stage()))
        self.assertTrue(reusable(self.stage()))
        decision=refusal(self.stage(processing_version=None),run_id='r1')
        self.assertEqual(decision['reason'],'insufficient_provenance');self.assertEqual(decision['from_run'],'r1')
        self.assertEqual(decision['provenance']['level'],NONE);self.assertFalse(reusable(self.stage(processing_version=None)))


class WorkspaceCase(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='biomol lifecycle ');self.addCleanup(self.temp.cleanup)
        self.base=Path(self.temp.name)
        self.store=WorkspaceStore(self.base/'workspace')
        self.owner=self.store.register('Owner','owner-lifecycle@example.org','owner-password-2026')
        self.pid=self.store.create_project(self.owner,'Lifecycle study',directory=self.base/'study')['id']
        self.root=self.store.project_dir(self.pid).resolve()

    def upload(self,name='compounds.csv',content='name,smiles\nMOL1,CCO\nMOL2,CCN\n',kind='compounds',pid=None):
        ticket=self.store.prepare_upload(self.owner,pid or self.pid,name,kind)
        (self.store.staging/ticket).write_text(content)
        return self.store.finish_upload(self.owner,ticket)

    def run_pipeline(self):
        asset=self.upload()
        source=new_stage('retrieve_compounds');source['provided_results']={'kind':'compounds','asset_ids':[asset]}
        analysis=new_stage('admet');analysis['bindings']={'base_input_path':{'stage':source['id'],'selector':'compounds.csv'}}
        project=self.store.project(self.owner,self.pid)
        self.store.save_pipeline(self.owner,self.pid,[source,analysis],project['revision'])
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

    def legacy_run(self,content='computed pose',name='pose.pdbqt'):
        """A run of an earlier release: paths only, no descriptors, no hashes, no software."""
        stage=new_stage('redocking')
        rid=uuid4().hex;output=self.root/'runs'/rid/stage['id']/'artifacts'/name
        output.parent.mkdir(parents=True);output.write_text(content)
        stages=[dict(stage,status='succeeded',configuration=copy.deepcopy(stage),artifacts=[str(output)])]
        with self.store.connect() as db:
            uid=self.store.user(self.owner)['id']
            db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?)',(rid,self.pid,uid,'succeeded',json.dumps(stages),time.time(),time.time(),None))
        return rid,stage['id'],output

    def integrity(self,**options):
        with self.store.connect() as db:
            return assess_integrity(db,workspace_root=self.store.root,project_id=self.pid,**options)


class IntegrityAndRecoveryTests(WorkspaceCase):
    def test_clean_project_then_each_injected_fault_is_detected_and_recovery_restores_the_catalog(self):
        run=self.run_pipeline()
        report=self.integrity(content=True,history=True)
        self.assertTrue(report['clean'],report['findings'])
        published=[Path(p) for s in run['stages'] for p in s['artifacts'] if s['operation']=='admet']
        self.assertTrue(published)
        target=published[0]
        # Same size, different bytes: only a content check sees it.
        original=target.read_bytes()
        # An adopted result is read-only (ADR-013); a change from outside
        # BioMolExplorer unlocks it first, and writing in place reaches the
        # object as well, because they are one inode.
        os.chmod(target,0o644)
        target.write_bytes(bytes(b^1 for b in original[:1])+original[1:])
        self.assertNotIn('hash_mismatch',self.integrity()['counts'])
        self.assertIn('hash_mismatch',self.integrity(content=True)['counts'])
        target.write_bytes(original)
        # Missing content.
        target.unlink()
        self.assertIn('missing_content',self.integrity()['counts'])
        target.write_bytes(original)
        # Catalog divergence: rows the run JSON says exist are gone.
        with self.store.connect() as db:
            db.execute('DELETE FROM artifact_instances WHERE project_id=? AND indexed_run_id=?',(self.pid,run['id']))
        # An orphaned object in the content store.
        objects=self.root/'.biomolexplorer'/'store'/'objects'/'ab';objects.mkdir(parents=True,exist_ok=True)
        (objects/('ab'+'0'*62)).write_bytes(b'orphan')
        found=self.integrity()
        self.assertFalse(found['clean'])
        self.assertIn('catalog_divergence',found['counts']);self.assertIn('orphaned_object',found['counts'])
        self.assertTrue(all(f['severity'] in ('error','warning','info') for f in found['findings']))
        before_tree=tree(self.root)
        result=rebuild_catalog(self.store,self.pid)
        self.assertEqual(result['unreadable_runs'],[])
        self.assertEqual(tree(self.root),before_tree)  # The rebuild writes no file.
        repaired=self.integrity(content=True)
        self.assertNotIn('catalog_divergence',repaired['counts'])
        self.assertNotIn('dangling_reference',repaired['counts'])
        self.assertEqual(set(repaired['counts']),{'orphaned_object'})  # Reported; deciding is lifecycle's job.
        # Rebuilding again is a fixed point.
        again=rebuild_catalog(self.store,self.pid)
        self.assertEqual(again['before'],again['after'])

    def test_rows_of_a_run_that_no_longer_exists_are_divergence_and_rebuild_drops_them(self):
        run=self.run_pipeline()
        with self.store.connect() as db:db.execute('DELETE FROM runs WHERE id=?',(run['id'],))
        found=[f for f in self.integrity()['findings'] if f['kind']=='catalog_divergence']
        self.assertTrue(found and all(f['detail']['reason']=='run_absent' for f in found))
        rebuild_catalog(self.store,self.pid)
        self.assertNotIn('catalog_divergence',self.integrity()['counts'])

    def test_assessment_is_read_only(self):
        self.run_pipeline()
        database=self.store.root/'workspace.sqlite3'
        before=hashlib.sha256(database.read_bytes()).hexdigest();files=tree(self.root)
        import sqlite3
        db=sqlite3.connect(f'file:{database}?mode=ro',uri=True);db.row_factory=sqlite3.Row
        try:
            report=assess_integrity(db,workspace_root=self.store.root,content=True,history=True)
        finally:db.close()
        self.assertIn('findings',report)
        self.assertEqual(hashlib.sha256(database.read_bytes()).hexdigest(),before)
        self.assertEqual(tree(self.root),files)

    def test_service_and_script_report_without_writing(self):
        import importlib.util
        self.run_pipeline()
        self.assertTrue(self.store.integrity_report(self.owner,self.pid)['clean'])
        spec=importlib.util.spec_from_file_location('catalog_maintenance',Path(__file__).resolve().parents[1]/'scripts'/'catalog_maintenance.py')
        script=importlib.util.module_from_spec(spec);spec.loader.exec_module(script)
        database=self.store.root/'workspace.sqlite3';before=database.read_bytes()
        output=self.base/'report.json'
        self.assertEqual(script.main(['assess','--data-dir',str(self.store.root),'--project',self.pid,'--output',str(output)]),0)
        self.assertTrue(json.loads(output.read_text())['clean'])
        self.assertEqual(database.read_bytes(),before)
        with self.assertRaisesRegex(SystemExit,'--yes'):script.main(['index','--data-dir',str(self.store.root),'--project',self.pid])
        planned=self.base/'plan.json'
        script.main(['plan','--data-dir',str(self.store.root),'--project',self.pid,'--yes','--output',str(planned)])
        self.assertEqual(json.loads(planned.read_text())['digest'],lifecycle.plan(self.store,self.owner,self.pid)['digest'])

    def test_dangling_project_location_is_reported(self):
        with self.store.connect() as db:
            db.execute('UPDATE project_locations SET path=? WHERE project_id=?',(str(self.base/'gone'),self.pid))
        self.assertIn('dangling_location',self.integrity()['counts'])


class LegacyIndexingTests(WorkspaceCase):
    def test_indexing_is_in_place_idempotent_and_leaves_legacy_results_unadoptable(self):
        rid,sid,output=self.legacy_run()
        files=tree(self.root)
        first=legacy_index.index_project(self.store,self.pid)
        self.assertEqual(tree(self.root),files)  # Nothing moved, renamed or rewritten.
        self.assertEqual(first['observed'],1);self.assertEqual(first['levels'].get('none'),1)
        with self.store.connect() as db:
            observed=db.execute('SELECT sha256,state FROM content_observations WHERE project_id=?',(self.pid,)).fetchall()
            published=db.execute('SELECT content_sha256 FROM artifact_instances WHERE project_id=? AND indexed_run_id=?',(self.pid,rid)).fetchall()
        self.assertEqual([tuple(row) for row in observed],[(hashlib.sha256(output.read_bytes()).hexdigest(),'observed')])
        # The observation is not promoted to a published digest.
        self.assertTrue(all(row[0] is None for row in published))
        second=legacy_index.index_project(self.store,self.pid)
        self.assertEqual((second['observed'],second['runs_described'],second['runs_derived']),(0,0,0))
        self.assertEqual(tree(self.root),files)
        stage=self.store.get_run(self.owner,rid)['stages'][0]
        self.assertFalse(reusable(stage))

    def test_interrupted_indexing_resumes_without_repeating_work(self):
        outputs=[self.legacy_run(f'pose {index}')[2] for index in range(4)]
        calls=[];real=legacy_index._observe

        def flaky(path,file_digest):
            calls.append(path)
            if len(calls)==3:raise KeyboardInterrupt
            return real(path,file_digest)
        with patch.object(legacy_index,'_observe',side_effect=flaky):
            with self.assertRaises(KeyboardInterrupt):legacy_index.index_project(self.store,self.pid,batch=1)
        with self.store.connect() as db:
            done=db.execute('SELECT COUNT(*) FROM content_observations WHERE project_id=?',(self.pid,)).fetchone()[0]
        self.assertEqual(done,2)
        resumed=legacy_index.index_project(self.store,self.pid,batch=1)
        self.assertEqual(resumed['observed'],2)
        with self.store.connect() as db:
            self.assertEqual(db.execute('SELECT COUNT(*) FROM content_observations WHERE project_id=?',(self.pid,)).fetchone()[0],len(outputs))

    def test_projects_of_earlier_releases_reopen_and_stay_accessible(self):
        from biomolexplorer.result_files import ResultFiles
        self.run_pipeline()  # A current run, with descriptors.
        rid,sid,output=self.legacy_run(name='B01__redocking__pose.pdbqt')  # No descriptors, legacy name.
        def visible(store):
            # Reopening adds descriptors to runs that had none; what the user
            # sees of each run is unchanged.
            return [(run['id'],run['status'],[(stage['id'],stage.get('status'),stage.get('artifacts')) for stage in
                    store.get_run(self.owner,run['id'])['stages']]) for run in store.list_runs(self.owner,self.pid)]
        files=tree(self.root);runs=visible(self.store)
        for attempt in range(2):
            store=WorkspaceStore(self.store.root)  # Reopening derives the catalog lazily.
            listed=[Path(item['path']).name for item in ResultFiles(store).files(self.owner,self.pid,rid,sid)]
            self.assertIn(output.name,listed)
            self.assertEqual(visible(store),runs)
            legacy_index.index_project(store,self.pid)
            rebuild_catalog(store,self.pid)
            self.assertEqual(tree(self.root),files)

    def test_rebuild_keeps_the_gaps_the_indexer_recorded(self):
        _,_,output=self.legacy_run();output.unlink()
        legacy_index.index_project(self.store,self.pid)
        rebuild_catalog(self.store,self.pid)
        summary=legacy_index.index_project(self.store,self.pid)
        self.assertEqual(summary['gaps'],{'missing':1});self.assertEqual(summary['missing'],0)  # Not observed twice.

    def test_missing_legacy_file_is_recorded_for_review(self):
        _,_,output=self.legacy_run();output.unlink()
        summary=legacy_index.index_project(self.store,self.pid)
        self.assertEqual(summary['missing'],1);self.assertEqual(summary['issues'].get('missing_file'),1)


class LifecycleTests(WorkspaceCase):
    def populate(self,seed=0):
        """Reclaimable files of each default class plus everything that must survive."""
        rng=random.Random(seed);made={'reclaimable':set(),'protected':set()}
        for folder in (('.biomolexplorer','cache','views'),('.biomolexplorer','cache','result-index')):
            for index in range(rng.randint(1,3)):
                path=self.root.joinpath(*folder,f'view-{index}.bin');path.parent.mkdir(parents=True,exist_ok=True)
                path.write_bytes(os.urandom(rng.randint(1,64)));made['reclaimable'].add(path)
        stale=self.root/'.input-cache'/'stale'/'data.csv';stale.parent.mkdir(parents=True,exist_ok=True)
        stale.write_text('old');made['reclaimable'].add(stale)
        orphan=self.root/'.biomolexplorer'/'store'/'objects'/'cd'/('cd'+'1'*62);orphan.parent.mkdir(parents=True,exist_ok=True)
        orphan.write_bytes(b'nothing refers to me');made['reclaimable'].add(orphan)
        leftover=self.root/'.history'/'.cleanup-old'/'0';leftover.parent.mkdir(parents=True,exist_ok=True)
        leftover.write_text('left behind');made['reclaimable'].add(leftover)
        # Protected: an upload, a legacy run's output, a referenced input view.
        asset=self.upload(f'kept-{seed}.csv')
        made['protected'].add(Path(self.store.asset_path(self.owner,self.pid,asset)).resolve())
        rid,sid,output=self.legacy_run();made['protected'].add(output.resolve())
        referenced=self.root/'.input-cache'/'used'/'input.csv';referenced.parent.mkdir(parents=True,exist_ok=True)
        referenced.write_text('used input');made['protected'].add(referenced)
        with self.store.connect() as db:
            stages=json.loads(db.execute('SELECT stages FROM runs WHERE id=?',(rid,)).fetchone()[0])
            stages[0]['input_manifest']={str(referenced):'e'*64}
            db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(stages),rid))
        export=self.root/'.exports'/'kept.bme.zip';export.parent.mkdir(parents=True,exist_ok=True)
        export.write_bytes(b'exported');made['protected'].add(export)
        # Calculation checkpoints, wherever calculation_cache put them.
        for checkpoint in (self.root/'.input-cache'/'.calculation-cache'/'index.sqlite3',
                           output.parent.parent/'.calculation-cache'/'objects'/'ab'/'checkpoint',
                           self.root/'.biomolexplorer'/'cache'/'calculations'/'ccd'/'ABC.cif'):
            checkpoint.parent.mkdir(parents=True,exist_ok=True);checkpoint.write_bytes(b'reusable work')
            made['protected'].add(checkpoint)
        return made

    def test_dry_run_and_application_agree_and_protected_content_survives(self):
        for seed in range(5):
            with self.subTest(seed=seed):
                # Even seeds use the default policy, odd ones every class.
                classes=None if seed%2==0 else list(lifecycle.CLASSES)
                made=self.populate(seed)
                protected={path:path.read_bytes() for path in made['protected']}
                planned=lifecycle.plan(self.store,self.owner,self.pid,classes)
                # Snapshots are rewritten in place (compacted), not removed.
                listed={(self.root/relative).resolve() for name,rows in planned['_listing'].items() if name!='history_snapshots'
                        for relative,_,_ in rows}
                self.assertTrue({path.resolve() for path in made['reclaimable']}<=listed,listed)
                self.assertFalse(listed&set(protected))
                with self.assertRaisesRegex(ValueError,'mudou'):
                    lifecycle.apply(self.store,self.owner,self.pid,'0'*64,classes)
                self.assertTrue(all(path.exists() for path in listed))  # A refused apply removes nothing.
                before=tree(self.root)
                summary=lifecycle.apply(self.store,self.owner,self.pid,planned['digest'],classes)
                after=tree(self.root)
                removed={(self.root/name).resolve() for name in set(before)-set(after)}
                self.assertEqual(removed,listed)  # Exactly the dry run, nothing else.
                self.assertEqual(summary['bytes'],planned['bytes'])
                for path,content in protected.items():self.assertEqual(path.read_bytes(),content)
                self.assertEqual(lifecycle.plan(self.store,self.owner,self.pid,classes)['bytes'],0)
                with self.store.connect() as db:
                    action=db.execute('SELECT action,plan_digest,finished FROM lifecycle_actions WHERE id=?',(summary['action_id'],)).fetchone()
                self.assertEqual((action[0],action[1]),('cleanup',planned['digest']));self.assertIsNotNone(action[2])
                self.assertTrue((self.root/'.history'/'cleanup'/(summary['action_id']+'.json')).is_file())

    def test_only_the_owner_can_plan_and_active_runs_block_cleanup(self):
        editor=self.store.register('Editor','editor-lifecycle@example.org','editor-password-2026')
        self.store.invite(self.owner,self.pid,'editor-lifecycle@example.org','editor')
        self.store.accept_invitation(editor,self.pid,expected_role='editor')
        with self.assertRaises(Exception):lifecycle.plan(self.store,editor,self.pid)
        self.populate()
        rid,_,_=self.legacy_run()
        with self.store.connect() as db:db.execute("UPDATE runs SET status='running' WHERE id=?",(rid,))
        planned=lifecycle.plan(self.store,self.owner,self.pid)
        self.assertTrue(planned['active_runs'])
        with self.assertRaisesRegex(ValueError,'execução'):lifecycle.apply(self.store,self.owner,self.pid,planned['digest'])

    def test_unknown_class_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'desconhecida'):lifecycle.plan(self.store,self.owner,self.pid,['everything'])

    def test_an_input_view_promises_only_the_bytes_its_removal_frees(self):
        """A view is a hard link, so its object is what holds the bytes (#40)."""
        from biomolexplorer.content_store import ContentStore
        from biomolexplorer.project_state import INPUT_OBJECTS
        store=ContentStore(self.root/'.input-cache'/INPUT_OBJECTS)
        payload=os.urandom(4096);source=self.root/'origin.bin';source.write_bytes(payload)
        digest=store.put(source);source.unlink()
        view=self.root/'.input-cache'/'abc'/'base_input_path'/'MeuAlvo'/'1ABC.pdb'
        store.materialize(digest,view,'shared',verify=False)
        planned=lifecycle.plan(self.store,self.owner,self.pid,['input_views'])
        # Only the view is listed: the object is in use while a view links it,
        # and removing the view returns no bytes on its own.
        self.assertEqual(planned['classes']['input_views']['files'],1)
        self.assertEqual(planned['classes']['input_views']['bytes'],0)
        lifecycle.apply(self.store,self.owner,self.pid,planned['digest'],['input_views'])
        self.assertFalse(view.exists());self.assertTrue(store.object_path(digest).is_file())
        # With no view left, the object is reclaimable for what it really holds.
        planned=lifecycle.plan(self.store,self.owner,self.pid,['input_views'])
        self.assertEqual(planned['classes']['input_views']['bytes'],len(payload))
        lifecycle.apply(self.store,self.owner,self.pid,planned['digest'],['input_views'])
        self.assertFalse(store.object_path(digest).exists())

    def test_the_script_applies_the_cleanup_it_showed_and_nothing_else(self):
        """The second of ADR-010's two steps, reachable (#40).

        ``plan`` had no counterpart: no path of the application called
        :func:`lifecycle.apply`, and the script applied one class only
        (``compact-history``).  This covers the whole dry run through the
        script, including the one cache root the measurement found worth
        removing -- ``cache/result-index``, derived and rebuilt on demand --
        while the computation checkpoints beside it stay.
        """
        import importlib.util
        spec=importlib.util.spec_from_file_location('catalog_maintenance',
            Path(__file__).resolve().parents[1]/'scripts'/'catalog_maintenance.py')
        script=importlib.util.module_from_spec(spec);spec.loader.exec_module(script)
        made=self.populate(0)
        protected={path:path.read_bytes() for path in made['protected']}
        base=['--data-dir',str(self.store.root),'--project',self.pid]
        planned=self.base/'cleanup-plan.json'
        script.main(['plan',*base,'--all-classes','--yes','--output',str(planned)])
        report=json.loads(planned.read_text())
        self.assertNotIn('_listing',report)  # The printed report carries bytes and examples.
        index=self.root/'.biomolexplorer'/'cache'/'result-index'
        self.assertGreater(report['classes']['derived_views']['files'],0)
        with self.assertRaisesRegex(SystemExit,'--yes'):
            script.main(['clean',*base,'--all-classes','--digest',report['digest']])
        with self.assertRaisesRegex(SystemExit,'--digest'):
            script.main(['clean',*base,'--all-classes','--yes'])
        with self.assertRaisesRegex(ValueError,'mudou'):
            script.main(['clean',*base,'--all-classes','--yes','--digest','0'*64])
        # A selection other than the one reviewed is refused by the digest.
        with self.assertRaisesRegex(ValueError,'mudou'):
            script.main(['clean',*base,'--classes','derived_views','--yes','--digest',report['digest']])
        self.assertTrue(index.is_dir())  # Nothing refused removed anything.
        before=tree(self.root)
        done=self.base/'cleanup-done.json'
        self.assertEqual(script.main(['clean',*base,'--all-classes','--yes',
                                      '--digest',report['digest'],'--output',str(done)]),0)
        summary=json.loads(done.read_text())
        self.assertEqual(summary['bytes'],report['bytes'])
        removed=set(before)-set(tree(self.root))
        self.assertTrue({str(path.relative_to(self.root)) for path in made['reclaimable']}<=removed)
        self.assertFalse(index.exists())  # The derived root goes, folder and all.
        for path,content in protected.items():self.assertEqual(path.read_bytes(),content)
        audit=self.root/'.history'/'cleanup'/(summary['action_id']+'.json')
        self.assertTrue(audit.is_file())
        self.assertEqual(json.loads(audit.read_text())['plan_digest'],report['digest'])
        with self.store.connect() as db:
            row=db.execute('SELECT action,plan_digest,finished FROM lifecycle_actions WHERE id=?',
                           (summary['action_id'],)).fetchone()
        self.assertEqual((row[0],row[1]),('cleanup',report['digest']));self.assertIsNotNone(row[2])
        # Applying the same digest again is refused: the project has changed.
        with self.assertRaisesRegex(ValueError,'mudou'):
            script.main(['clean',*base,'--all-classes','--yes','--digest',report['digest']])


class SnapshotCompactionTests(WorkspaceCase):
    def full_snapshot(self):
        """Rewrite one compact history snapshot in the full form of earlier releases."""
        self.run_pipeline()
        # A pipeline change records a snapshot of the state with the run.
        project=self.store.project(self.owner,self.pid)
        self.store.save_pipeline(self.owner,self.pid,project['pipeline'][:1],project['revision'],prune_results=True)
        for event in self.store.history(self.owner,self.pid):
            path=self.root/'.history'/'snapshots'/f"{event['id']}-before.json"
            if not path.is_file():continue
            state=read_snapshot(self.store,self.pid,event['id'])
            if not any(len(json.dumps(run['stages']))>history_compaction.MINIMUM for run in state.get('runs',[])):continue
            state.pop('_compact_runs',None)
            path.write_text(json.dumps(state,ensure_ascii=False),encoding='utf-8')
            return event['id'],path,state
        self.skipTest('no snapshot with runs large enough to compact')

    def test_a_finished_run_records_which_event_its_before_state_is(self):
        """#41: the audit of an execution names the previous event, not a copy of it."""
        self.run_pipeline()
        events=self.store.history(self.owner,self.pid)
        execution=next(event for event in events if event['action']=='execution')
        raw=json.loads((self.root/'.history'/'snapshots'/f"{execution['id']}-before.json").read_text())
        self.assertEqual(set(raw),{'_snapshot_reference','side'});self.assertEqual(raw['side'],'after')
        # ``retrieve_compounds`` and ``admet`` are not the heavy operations that
        # asked for this form before #41, and the reference resolves to exactly
        # the state the inline copy used to hold, so a rollback still has one.
        self.assertEqual(read_snapshot(self.store,self.pid,execution['id'],'before'),
                         read_snapshot(self.store,self.pid,raw['_snapshot_reference'],'after'))

    def test_compaction_round_trip_is_exact_and_rollback_still_works(self):
        event,path,state=self.full_snapshot()
        original=path.read_bytes()
        found=history_compaction.assess(path)
        self.assertIsNotNone(found);self.assertLess(found['compact_size'],found['size'])
        before,after,written=history_compaction.compact(path)
        self.assertEqual(before,len(original));self.assertEqual(after,path.stat().st_size);self.assertGreater(written,0)
        compacted=read_snapshot(self.store,self.pid,event)
        self.assertIs(compacted.pop('_compact_runs'),True);self.assertEqual(compacted,state)
        self.assertIsNone(history_compaction.compact(path))  # Already compact.
        rollback(self.store,self.owner,self.pid,event)
        self.assertEqual(len(self.store.project(self.owner,self.pid)['pipeline']),2)

    def test_failed_verification_leaves_the_original(self):
        event,path,state=self.full_snapshot()
        original=path.read_bytes()
        with patch.object(history_compaction,'_verify',side_effect=ValueError('broken')):
            with self.assertRaises(ValueError):history_compaction.compact(path)
        self.assertEqual(path.read_bytes(),original)
        self.assertEqual(list(path.parent.glob('.compact-*')),[])

    def test_snapshots_class_compacts_through_lifecycle(self):
        event,path,state=self.full_snapshot()
        alone=lifecycle.plan(self.store,self.owner,self.pid,['history_snapshots'])
        # Since #41 a save writes the compact form, so this is the project's
        # only full snapshot, and a snapshot whose runs appear once is not
        # worth compacting: the reference costs more than it returns.
        self.assertEqual(alone['classes']['history_snapshots']['files'],0)

        # Earlier releases repeated the same runs in every event.
        copies=[path.with_name(uuid4().hex+'-before.json') for _ in range(3)]
        for copy in copies:copy.write_bytes(path.read_bytes())
        planned=lifecycle.plan(self.store,self.owner,self.pid,['history_snapshots'])
        self.assertEqual(planned['classes']['history_snapshots']['files'],4)
        self.assertGreater(planned['classes']['history_snapshots']['bytes'],alone['classes']['history_snapshots']['bytes'])
        sizes=sum(item.stat().st_size for item in (path,*copies))
        summary=lifecycle.apply(self.store,self.owner,self.pid,planned['digest'],['history_snapshots'])
        self.assertEqual(summary['bytes'],planned['bytes'])
        after=sum(item.stat().st_size for item in (path,*copies))+sum(
            blob.stat().st_size for blob in (self.root/'.history'/'run-stages').glob('*.json'))
        self.assertLess(after,sizes)
        compacted=read_snapshot(self.store,self.pid,event);compacted.pop('_compact_runs',None)
        self.assertEqual(compacted,state)


    def test_the_script_migrates_the_snapshots_it_showed_and_nothing_else(self):
        """#41: dry run, digest confirmation, audit record, and no deletion."""
        import importlib.util
        event,path,state=self.full_snapshot()
        # Earlier releases repeated the same runs in every event.
        copies=[path.with_name(uuid4().hex+'-before.json') for _ in range(3)]
        for copy in copies:copy.write_bytes(path.read_bytes())
        spec=importlib.util.spec_from_file_location('catalog_maintenance',
            Path(__file__).resolve().parents[1]/'scripts'/'catalog_maintenance.py')
        script=importlib.util.module_from_spec(spec);spec.loader.exec_module(script)
        base=['--data-dir',str(self.store.root),'--project',self.pid]
        planned=self.base/'history-plan.json'
        script.main(['plan',*base,'--classes','history_snapshots','--yes','--output',str(planned)])
        report=json.loads(planned.read_text())
        self.assertEqual(list(report['classes']),['history_snapshots'])
        self.assertEqual(report['classes']['history_snapshots']['files'],4)
        with self.assertRaisesRegex(SystemExit,'--yes'):
            script.main(['compact-history',*base,'--digest',report['digest']])
        with self.assertRaisesRegex(SystemExit,'--digest'):
            script.main(['compact-history',*base,'--yes'])
        with self.assertRaisesRegex(ValueError,'simulação'):
            script.main(['compact-history',*base,'--yes','--digest','0'*64])
        files=tree(self.root)
        self.assertEqual(script.main(['compact-history',*base,'--yes','--digest',report['digest'],
                                      '--output',str(self.base/'done.json')]),0)
        summary=json.loads((self.base/'done.json').read_text())
        self.assertEqual(summary['classes']['history_snapshots']['files'],4)
        self.assertGreater(summary['bytes'],0)
        # Nothing was removed: the same names are there, the snapshots smaller,
        # and what is new is the stage blobs plus the audit record on disk.
        audit=self.root/'.history'/'cleanup'/(summary['action_id']+'.json')
        self.assertTrue(audit.is_file())
        self.assertEqual(set(tree(self.root)),set(files)|{str(audit.relative_to(self.root))}|{
            str(blob.relative_to(self.root)) for blob in (self.root/'.history'/'run-stages').glob('*')})
        for item in (path,*copies):
            self.assertTrue(item.read_bytes().startswith(b'{"_compact_runs": true, '))
        compacted=read_snapshot(self.store,self.pid,event);compacted.pop('_compact_runs',None)
        self.assertEqual(compacted,state)
        with self.store.connect() as db:
            row=db.execute('SELECT action,plan_digest,finished FROM lifecycle_actions WHERE project_id=?',(self.pid,)).fetchone()
        self.assertEqual(row['action'],'cleanup');self.assertEqual(row['plan_digest'],report['digest'])
        self.assertIsNotNone(row['finished'])
        # A second dry run has nothing left to list.
        self.assertEqual(lifecycle.plan(self.store,self.owner,self.pid,
                                        ['history_snapshots'])['classes']['history_snapshots']['files'],0)


class DeletedProjectRetentionTests(WorkspaceCase):
    def test_only_eligible_deleted_projects_are_purged_after_confirmation(self):
        old=self.store.create_project(self.owner,'Old deleted',directory=self.base/'old')['id']
        recent=self.store.create_project(self.owner,'Recently deleted',directory=self.base/'recent')['id']
        for pid in (old,recent):self.upload(pid=pid)
        now=time.time()
        with self.store.connect() as db:
            db.execute('UPDATE projects SET deleted=1,updated=? WHERE id=?',(now-40*86400,old))
            db.execute('UPDATE projects SET deleted=1,updated=? WHERE id=?',(now-2*86400,recent))
        planned=lifecycle.deleted_projects(self.store,self.owner,now=now)
        eligible={item['project_id']:item['eligible'] for item in planned['projects']}
        self.assertEqual(eligible,{old:True,recent:False})
        with self.assertRaisesRegex(ValueError,'mudaram'):
            lifecycle.purge_deleted_projects(self.store,self.owner,'0'*64,now=now)
        result=lifecycle.purge_deleted_projects(self.store,self.owner,planned['digest'],now=now)
        self.assertEqual([item['project_id'] for item in result['purged']],[old])
        self.assertFalse((self.base/'old').exists());self.assertTrue((self.base/'recent').is_dir())
        self.assertTrue(self.root.is_dir())
        with self.store.connect() as db:
            self.assertIsNone(db.execute('SELECT 1 FROM projects WHERE id=?',(old,)).fetchone())
            self.assertIsNotNone(db.execute("SELECT 1 FROM lifecycle_actions WHERE project_id=? AND action='purge_deleted_project'",(old,)).fetchone())


class ArchiveTests(WorkspaceCase):
    def manifest(self,archive):
        with zipfile.ZipFile(archive) as package:
            return json.loads(package.read('manifest.json')),package.namelist()

    def test_version_two_stores_each_content_once_and_round_trips(self):
        self.upload('first.csv');self.upload('second.csv')  # Same bytes.
        archive=self.store.export_project(self.owner,self.pid)
        manifest,names=self.manifest(archive)
        self.assertEqual(manifest['version'],2)
        shas=[info['sha256'] for info in manifest['files'].values()]
        self.assertEqual(len([name for name in names if name.startswith('objects/')]),len(set(shas)))
        self.assertLess(len(set(shas)),len(shas))
        imported=self.store.import_project(self.owner,archive,self.base/'copy')
        again,_=self.manifest(self.store.export_project(self.owner,imported['id']))
        # Asset identifiers are rebased on import; the content is the same.
        # History snapshots are recorded anew by the import.
        def contents(value):return sorted((name.split('/')[-1],info['sha256'],info['size']) for name,info in value['files'].items()
                                          if not name.startswith('.history/'))
        self.assertEqual(contents(again),contents(manifest))

    def test_version_one_archives_still_import(self):
        self.upload()
        archive=self.store.export_project(self.owner,self.pid,version=1)
        self.assertEqual(self.manifest(archive)[0]['version'],1)
        imported=self.store.import_project(self.owner,archive,self.base/'from-v1')
        asset=self.store.assets(self.owner,imported['id'])[0]['id']
        self.assertEqual(Path(self.store.asset_path(self.owner,imported['id'],asset)).read_text(),'name,smiles\nMOL1,CCO\nMOL2,CCN\n')

    def test_two_projects_sharing_content_import_into_one_workspace(self):
        self.upload('shared.csv')
        other=self.store.create_project(self.owner,'Second study',directory=self.base/'second')['id']
        self.upload('shared.csv',pid=other)
        archives=[self.store.export_project(self.owner,pid) for pid in (self.pid,other)]
        target=WorkspaceStore(self.base/'target');token=target.register('New','new-lifecycle@example.org','new-owner-password')
        projects=[target.import_project(token,archive,self.base/f'imported-{index}') for index,archive in enumerate(archives)]
        for project in projects:
            asset=target.assets(token,project['id'])[0]['id']
            self.assertEqual(Path(target.asset_path(token,project['id'],asset)).read_text(),'name,smiles\nMOL1,CCO\nMOL2,CCN\n')


if __name__=='__main__':
    unittest.main()


class WorkspaceMaintenanceTests(WorkspaceCase):
    """#77: two leftovers no path of the product reached."""

    def test_the_dry_run_measures_the_free_pages_and_the_vacuum_returns_them(self):
        from biomolexplorer import workspace_maintenance as maintenance
        database=self.store.root/'workspace.sqlite3'
        with self.store.connect() as db:
            db.execute('CREATE TABLE padding(id INTEGER PRIMARY KEY, blob BLOB)')
            db.executemany('INSERT INTO padding(blob) VALUES (?)',[(b'x'*4000,) for _ in range(4000)])
        with self.store.connect() as db:
            db.execute('DELETE FROM padding')
        planned=maintenance.free_pages(self.store.root)
        self.assertGreater(planned['free_pages'],0,'Apagar 4000 linhas tem de deixar páginas livres.')
        self.assertEqual(planned['free_bytes'],planned['free_pages']*planned['page_size'])
        self.assertEqual(planned['estimated_bytes_after'],
                         (planned['pages']-planned['free_pages'])*planned['page_size'])
        self.assertTrue(planned['enough_space'])
        self.assertEqual(planned['auto_vacuum'],'none')
        # The dry run only reads: not one byte of the database moves.
        before=database.stat()
        self.assertEqual(maintenance.free_pages(self.store.root)['digest'],planned['digest'])
        self.assertEqual((before.st_size,before.st_mtime_ns),(database.stat().st_size,database.stat().st_mtime_ns))

        with self.assertRaisesRegex(ValueError,'mudou desde a simulação'):
            maintenance.reclaim_free_pages(self.store.root,'0'*64)
        applied=maintenance.reclaim_free_pages(self.store.root,planned['digest'])
        self.assertEqual(applied['integrity'],'ok')
        self.assertEqual(applied['free_pages_after'],0)
        self.assertEqual(applied['rows_changed'],{},'Um VACUUM não pode mover uma linha.')
        self.assertGreater(applied['bytes_freed'],0)
        self.assertEqual(applied['bytes_after'],database.stat().st_size)
        with self.store.connect() as db:
            self.assertIsNotNone(db.execute(
                "SELECT 1 FROM lifecycle_actions WHERE action='reclaim_free_pages' AND project_id IS NULL").fetchone())
        # Nothing left to return, and it says so instead of rewriting 9 GB again.
        again=maintenance.free_pages(self.store.root)
        self.assertEqual(again['free_pages'],0)
        self.assertIn('skipped',maintenance.reclaim_free_pages(self.store.root,again['digest']))

    def test_a_vacuum_is_refused_when_the_temporary_space_is_not_there(self):
        from biomolexplorer import workspace_maintenance as maintenance
        planned=maintenance.free_pages(self.store.root)
        usage=type('Usage',(),dict(total=0,used=0,free=1))()
        with patch('biomolexplorer.workspace_maintenance.shutil.disk_usage',return_value=usage):
            short=maintenance.free_pages(self.store.root)
            self.assertFalse(short['enough_space'])
            with self.assertRaisesRegex(ValueError,'Espaço livre insuficiente'):
                maintenance.reclaim_free_pages(self.store.root,short['digest'])
        self.assertEqual(maintenance.free_pages(self.store.root)['digest'],planned['digest'])

    def _locations(self):
        """The two asymmetries, plus the two cases that must not be touched."""
        gone=self.store.create_project(self.owner,'Deleted, folder gone',directory=self.base/'gone')['id']
        kept=self.store.create_project(self.owner,'Deleted, folder kept',directory=self.base/'kept')['id']
        live=self.store.create_project(self.owner,'Live, folder gone',directory=self.base/'live')['id']
        implicit=self.store.create_project(self.owner,'No row, folder there',directory=self.base/'implicit')['id']
        import shutil as filesystem
        filesystem.rmtree(self.base/'gone');filesystem.rmtree(self.base/'live')
        default=self.store.projects_root/implicit
        default.parent.mkdir(parents=True,exist_ok=True)
        filesystem.move(str(self.base/'implicit'),str(default))
        with self.store.connect() as db:
            db.execute('UPDATE projects SET deleted=1 WHERE id IN (?,?)',(gone,kept))
            # The release that produced this project recorded no location at
            # all; it resolves by the default path.
            db.execute('DELETE FROM project_locations WHERE project_id=?',(implicit,))
            db.execute('UPDATE projects SET deleted=1 WHERE id=?',(implicit,))
        return gone,kept,live,implicit

    def test_each_location_inconsistency_gets_its_own_treatment(self):
        from biomolexplorer import workspace_maintenance as maintenance
        gone,kept,live,implicit=self._locations()
        planned=maintenance.locations(self.store)
        actions={item['project_id']:item['action'] for item in planned['projects']}
        self.assertEqual(actions[gone],'purge_rows')
        self.assertEqual(actions[implicit],'record_row')
        self.assertEqual(actions[live],'report_only')
        self.assertEqual(actions[kept],'none')
        self.assertEqual(actions[self.pid],'none')

        with self.assertRaisesRegex(ValueError,'mudaram desde a simulação'):
            maintenance.reconcile_locations(self.store,'0'*64)
        applied=maintenance.reconcile_locations(self.store,planned['digest'])
        self.assertEqual(applied['purged'],[gone])
        self.assertEqual(applied['recorded'],[implicit])
        self.assertEqual(applied['reported'],[live])
        with self.store.connect() as db:
            self.assertIsNone(db.execute('SELECT 1 FROM projects WHERE id=?',(gone,)).fetchone())
            self.assertIsNone(db.execute('SELECT 1 FROM project_locations WHERE project_id=?',(gone,)).fetchone())
            # Reported, never touched: a live project whose folder vanished is
            # the owner's decision.
            self.assertIsNotNone(db.execute('SELECT 1 FROM projects WHERE id=?',(live,)).fetchone())
            self.assertIsNotNone(db.execute('SELECT 1 FROM project_locations WHERE project_id=?',(live,)).fetchone())
            # The deleted project that still has its folder belongs to the
            # retention path, not to this one.
            self.assertIsNotNone(db.execute('SELECT 1 FROM projects WHERE id=?',(kept,)).fetchone())
            row=db.execute('SELECT path FROM project_locations WHERE project_id=?',(implicit,)).fetchone()
        self.assertEqual(Path(row['path']),self.store.projects_root/implicit)
        self.assertTrue((self.store.projects_root/implicit).is_dir(),'Gravar a linha não move pasta nenhuma.')
        self.assertEqual(self.store.project_dir(implicit),self.store.projects_root/implicit)
        # A fixed point: the reconciliation has nothing left to do.
        self.assertEqual(maintenance.locations(self.store)['summary']['purge_rows'],0)
        self.assertEqual(maintenance.locations(self.store)['summary']['record_row'],0)

    def test_removing_only_the_row_leaves_the_case_unactionable(self):
        """Why purge_rows and not a DELETE of the row alone (#77)."""
        from biomolexplorer import workspace_maintenance as maintenance
        gone,_,_,_=self._locations()
        with self.store.connect() as db:
            db.execute('DELETE FROM project_locations WHERE project_id=?',(gone,))
        # Resolution falls back to the default path, which is absent as well,
        # so the error does not go away -- and the case stops being decidable,
        # because that is also what a copy of the database looks like.
        self.assertEqual(self.store.project_dir(gone),self.store.projects_root/gone)
        self.assertFalse((self.store.projects_root/gone).is_dir())
        still=[item for item in maintenance.locations(self.store)['projects'] if item['project_id']==gone]
        self.assertEqual([item['action'] for item in still],['report_only'])
        self.assertIn('cópia',still[0]['reason'])

    def test_a_project_resolving_by_the_default_path_is_never_purged_from_a_copy(self):
        """The dry run on a copy proposed purging a project whose data was there."""
        import shutil as filesystem
        from biomolexplorer import workspace_maintenance as maintenance
        _,_,_,implicit=self._locations()
        self.assertEqual([item['action'] for item in maintenance.locations(self.store)['projects']
                          if item['project_id']==implicit],['record_row'])
        copy=self.base/'copy';copy.mkdir()
        with self.store.connect() as db:
            target=sqlite3.connect(str(copy/'workspace.sqlite3'))
            try:db.backup(target)
            finally:target.close()
        mirrored=WorkspaceStore(copy)
        seen=[item for item in maintenance.locations(mirrored)['projects'] if item['project_id']==implicit]
        self.assertEqual([item['action'] for item in seen],['report_only'],
                         'Na cópia o caminho padrão cai dentro dela; isto não autoriza remover nada.')
        self.assertTrue((self.store.projects_root/implicit).is_dir(),'A pasta real continua lá.')

    def test_a_folder_that_came_back_is_refused_by_the_digest(self):
        from biomolexplorer import workspace_maintenance as maintenance
        gone,_,_,_=self._locations()
        planned=maintenance.locations(self.store)
        (self.base/'gone').mkdir()
        with self.assertRaisesRegex(ValueError,'mudaram desde a simulação'):
            maintenance.reconcile_locations(self.store,planned['digest'])
        with self.store.connect() as db:
            self.assertIsNotNone(db.execute('SELECT 1 FROM projects WHERE id=?',(gone,)).fetchone())

    def test_the_reconciliation_rechecks_under_the_lock(self):
        """The digest is the first guard; this is the race it cannot cover."""
        from biomolexplorer import workspace_maintenance as maintenance
        gone,_,_,implicit=self._locations()
        planned=maintenance.locations(self.store)
        # The folder comes back after the dry run inside the call, so the
        # digest still matches and only the re-read under the lock can see it.
        (self.base/'gone').mkdir()
        with patch.object(maintenance,'locations',return_value=planned):
            applied=maintenance.reconcile_locations(self.store,planned['digest'])
        self.assertEqual(applied['purged'],[],'A pasta voltou: o projeto não pode ser apagado.')
        self.assertEqual(applied['recorded'],[implicit])
        with self.store.connect() as db:
            self.assertIsNotNone(db.execute('SELECT 1 FROM projects WHERE id=?',(gone,)).fetchone())

    def test_the_script_offers_both_maintenances_in_two_steps(self):
        import importlib.util
        spec=importlib.util.spec_from_file_location('catalog_maintenance',
            Path(__file__).resolve().parents[1]/'scripts'/'catalog_maintenance.py')
        script=importlib.util.module_from_spec(spec);spec.loader.exec_module(script)
        root=['--data-dir',str(self.store.root)]
        gone,_,live,implicit=self._locations()
        database=self.store.root/'workspace.sqlite3'

        # plan-vacuum only reads, so it needs no --yes, like assess.
        planned=self.base/'vacuum.json'
        before=database.stat()
        self.assertEqual(script.main(['plan-vacuum',*root,'--output',str(planned)]),0)
        report=json.loads(planned.read_text())
        self.assertIn('digest',report)
        self.assertEqual((before.st_size,before.st_mtime_ns),(database.stat().st_size,database.stat().st_mtime_ns))
        with self.assertRaisesRegex(SystemExit,'--yes'):script.main(['vacuum',*root,'--digest',report['digest']])
        with self.assertRaisesRegex(SystemExit,'--digest'):script.main(['vacuum',*root,'--yes'])

        with self.assertRaisesRegex(SystemExit,'--yes'):script.main(['plan-locations',*root])
        listing=self.base/'locations.json'
        self.assertEqual(script.main(['plan-locations',*root,'--yes','--output',str(listing)]),0)
        shown=json.loads(listing.read_text())
        self.assertEqual({item['project_id']:item['action'] for item in shown['projects']}[gone],'purge_rows')
        with self.assertRaisesRegex(SystemExit,'--digest'):script.main(['reconcile-locations',*root,'--yes'])
        with self.assertRaisesRegex(ValueError,'mudaram'):
            script.main(['reconcile-locations',*root,'--yes','--digest','0'*64])
        applied=self.base/'reconciled.json'
        self.assertEqual(script.main(['reconcile-locations',*root,'--yes','--digest',shown['digest'],
                                      '--output',str(applied)]),0)
        done=json.loads(applied.read_text())
        self.assertEqual((done['purged'],done['recorded'],done['reported']),([gone],[implicit],[live]))
        # Neither command needs --project: both are of the workspace, and the
        # other commands still demand one.
        with self.assertRaisesRegex(SystemExit,'--project'):script.main(['rebuild',*root,'--yes'])


class ArtifactRepairTests(WorkspaceCase):
    """#85: an index a consumer truncated in its producer's own folder."""

    HEADER='PDB_CODE,LIGAND,RESNUM,CHAIN,RESOLUTION\n'
    CANDIDATES=('PDB_CODE,LIGAND,LIGAND_NAME,RESNUM,CHAIN,RESOLUTION,RECOMMENDED,REASON\n'
                '4M0E,1YL,DIHYDROTANSHINONE I,604,A,2.0,True,recommended\n'
                '4M0E,1YL,DIHYDROTANSHINONE I,605,B,2.0,True,recommended\n'
                '4M0E,EDO,"1,2-ETHANEDIOL",605,A,2.0,False,additive\n')
    WHOLE=HEADER+'4M0E,1YL,604,A,2.0\n4M0E,1YL,605,B,2.0\n'
    #: What ``perform_redocking`` left behind: only the pair that prepared.
    TRUNCATED=HEADER+'4M0E,1YL,604,A,2.0\n'

    def producer(self,*,name='pdb_codes.csv',operation='retrieve_structures',neighbours=True,
                 whole=None,truncated=None,report=None):
        """A succeeded producer stage with a batch, and its folder on disk."""
        from biomolexplorer.stage_cache import artifact_manifest
        stage=new_stage(operation)
        rid=uuid4().hex
        folder=self.root/'runs'/rid/stage['id']/'artifacts'/'PDB'/'Estruturas'
        folder.mkdir(parents=True)
        index=folder/name
        index.write_text(whole or self.WHOLE)
        if neighbours:
            (folder/'ligand_candidates.csv').write_text(self.CANDIDATES)
            (folder/'retrieval_report.json').write_text(report if report is not None else json.dumps(
                {'filters':{'ligand_selection':'recommended'},'matched':['4M0E'],
                 'ligand_triage':{'selection':'recommended','candidates':3,'recommended':2,'selected':2}}))
        artifacts=[str(p.resolve()) for p in sorted(folder.iterdir())]
        # The manifest is taken while the file is still the producer's own, which
        # is what makes the later rewrite a divergence rather than a new record.
        batch=dict(label='AChE PDBs',artifacts=artifacts,artifact_manifest=artifact_manifest(artifacts),
                   status='succeeded',processing_version='identidade-de-novembro')
        # And the consumer truncates it before the stage closes, so the stage
        # level recorded the damage: that is the half this repair re-records.
        index.write_text(truncated or self.TRUNCATED)
        stages=[dict(stage,status='succeeded',configuration=copy.deepcopy(stage),artifacts=artifacts,
                     artifact_manifest=artifact_manifest(artifacts),batches=[batch],
                     artifact_records=[dict(path=str(index.resolve()),name=name,
                                            content_sha256=hashlib.sha256(index.read_bytes()).hexdigest())])]
        with self.store.connect() as db:
            uid=self.store.user(self.owner)['id']
            db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?)',
                       (rid,self.pid,uid,'succeeded',json.dumps(stages),time.time(),time.time(),None))
        return rid,stage['id'],index

    def test_the_producers_index_is_restored_and_both_halves_are_made_truthful(self):
        from biomolexplorer import artifact_repair
        from biomolexplorer.stage_cache import manifest_matches
        rid,sid,index=self.producer()
        original=hashlib.sha256(self.WHOLE.encode()).hexdigest()
        damaged=hashlib.sha256(self.TRUNCATED.encode()).hexdigest()

        def units():
            with self.store.connect() as db:
                stages=json.loads(db.execute('SELECT stages FROM runs WHERE id=?',(rid,)).fetchone()['stages'])
            return stages[0],stages[0]['batches'][0]

        stage,batch=units()
        self.assertFalse(manifest_matches(batch['artifact_manifest']),'O batch tem de estar irreusável.')
        self.assertTrue(manifest_matches(stage['artifact_manifest']),'E o stage, carregando o dano.')

        planned=artifact_repair.plan(self.store)
        self.assertEqual(planned['summary']['files'],1)
        self.assertEqual(planned['summary']['restore'],1)
        item=planned['files'][0]
        self.assertEqual((item['current'],item['target']),(damaged,original))
        self.assertEqual(item['rows'],2)
        self.assertEqual(sorted({ref['field'] for ref in item['re_record']}),
                         ['artifact_manifest','content_sha256'])
        # A dry run changes nothing, including the file it proposes to rewrite.
        self.assertEqual(index.read_text(),self.TRUNCATED)
        self.assertEqual(artifact_repair.plan(self.store)['digest'],planned['digest'])

        with self.assertRaisesRegex(ValueError,'mudaram'):artifact_repair.apply(self.store,'0'*64)
        applied=artifact_repair.apply(self.store,planned['digest'])
        self.assertEqual([entry['digest'] for entry in applied['restored']],[original])
        self.assertEqual(applied['entries_re_recorded'],len(item['re_record']))

        # The bytes are the producer's own again, byte for byte...
        self.assertEqual(index.read_text(),self.WHOLE)
        # ...and both halves of the record now say so, so both are reusable.
        stage,batch=units()
        self.assertTrue(manifest_matches(batch['artifact_manifest']))
        self.assertTrue(manifest_matches(stage['artifact_manifest']))
        self.assertEqual(stage['artifact_records'][0]['content_sha256'],original)
        # The restoration is not a re-record: nothing of the batch's identity moved.
        self.assertEqual(batch['processing_version'],'identidade-de-novembro')
        with self.store.connect() as db:
            self.assertTrue(db.execute(
                "SELECT 1 FROM lifecycle_actions WHERE action='repair_artifacts' AND project_id IS NULL").fetchone())
        # Nothing left to do, and the second application says so instead of
        # rewriting a file that is already right.
        again=artifact_repair.plan(self.store)
        self.assertEqual(again['summary'],dict(files=0,restore=0,report_only=0,units_unreusable=0,
                                               units_reusable_after=0,entries_re_recorded=0))
        self.assertIn('skipped',artifact_repair.apply(self.store,again['digest']))

    def test_nothing_is_written_on_bytes_that_cannot_be_proved(self):
        """Each refusal is its own situation, and none of them guesses."""
        from biomolexplorer import artifact_repair
        cases={}
        # A table of the same name under another operation: another writer.
        cases['not_repairable']=self.producer(operation='docking_vina')[2]
        # The intact files that make the reconstruction possible are not there.
        cases['neighbours_missing']=self.producer(neighbours=False)[2]
        # On disk is not the producer's table truncated, but something else.
        # What a reconstruction has to reproduce is the digest the damaged
        # units recorded, so here the producer's own table is one the candidates
        # beside it cannot explain.
        cases['rebuild_differs']=self.producer(whole=self.HEADER+'9XYZ,ZZZ,1,A,1.0\n')[2]
        # The shape found on the reference workspace: the digest matches the
        # reconstruction, and the file still holds a row the reconstruction
        # cannot account for -- in that case the published structure of the very
        # same folder.  Restoring would discard it.
        cases['rows_would_be_lost']=self.producer(truncated=self.WHOLE+'1P0I,BUA,606,A,2.0\n')[2]
        # And one folder whose neighbour cannot be read as the reconstruction
        # needs: one odd folder is a file to report, not the end of the dry run.
        # Malformed from the start, so the manifest recorded it as it is and the
        # only divergence in that folder is the index itself.
        cases['rebuild_failed']=self.producer(report='não é json')[2]
        before={path:path.read_bytes() for path in cases.values()}

        planned=artifact_repair.plan(self.store)
        self.assertEqual(planned['summary'],dict(files=5,restore=0,report_only=5,units_unreusable=5,
                                                 units_reusable_after=0,entries_re_recorded=0))
        kept=[item for item in planned['files'] if item.get('would_lose')]
        self.assertEqual([item['would_lose'] for item in kept],[[['1P0I','BUA','606','A','2.0']]])
        reasons={item['path']:item['reason'] for item in planned['files']}
        for detail,path in cases.items():
            self.assertEqual(reasons[str(path.resolve())],artifact_repair.REPORTS[detail],detail)
        applied=artifact_repair.apply(self.store,planned['digest'])
        self.assertIn('skipped',applied)
        self.assertEqual(sorted(applied['reported']),sorted(str(p.resolve()) for p in cases.values()))
        for path,data in before.items():
            self.assertEqual(path.read_bytes(),data,'Um caso reportado não é um caso escrito.')

    def test_a_second_name_for_the_file_stops_the_repair(self):
        """A published result is a link to an object of the store (ADR-013), and
        writing through one name would alter what the other one points at.
        """
        from biomolexplorer import artifact_repair
        rid,sid,index=self.producer()
        link=index.parent/'published.csv'
        os.link(index,link)
        planned=artifact_repair.plan(self.store)
        self.assertEqual(planned['summary']['report_only'],1)
        self.assertEqual(planned['files'][0]['reason'],artifact_repair.REPORTS['shared_inode'])
        artifact_repair.apply(self.store,planned['digest'])
        self.assertEqual(index.read_text(),self.TRUNCATED)
        # Unlinked, the same file is repairable, and the repair does not depend
        # on the dry run that refused it.
        link.unlink()
        fresh=artifact_repair.plan(self.store)
        self.assertNotEqual(fresh['digest'],planned['digest'])
        artifact_repair.apply(self.store,fresh['digest'])
        self.assertEqual(index.read_text(),self.WHOLE)

    def test_the_script_runs_both_steps_and_refuses_a_stale_digest(self):
        import importlib.util
        spec=importlib.util.spec_from_file_location('catalog_maintenance',
            Path(__file__).resolve().parents[1]/'scripts'/'catalog_maintenance.py')
        script=importlib.util.module_from_spec(spec);spec.loader.exec_module(script)
        rid,sid,index=self.producer()
        root=['--data-dir',str(self.store.root)]
        with self.assertRaisesRegex(SystemExit,'--yes'):script.main(['plan-artifact-repair',*root])
        listing=self.base/'repair.json'
        self.assertEqual(script.main(['plan-artifact-repair',*root,'--yes','--output',str(listing)]),0)
        shown=json.loads(listing.read_text())
        self.assertEqual(index.read_text(),self.TRUNCATED)
        with self.assertRaisesRegex(SystemExit,'--digest'):script.main(['repair-artifacts',*root,'--yes'])
        with self.assertRaisesRegex(SystemExit,'--yes'):
            script.main(['repair-artifacts',*root,'--digest',shown['digest']])
        with self.assertRaisesRegex(ValueError,'mudaram'):
            script.main(['repair-artifacts',*root,'--yes','--digest','0'*64])
        self.assertEqual(script.main(['repair-artifacts',*root,'--yes','--digest',shown['digest'],
                                      '--output',str(self.base/'repaired.json')]),0)
        self.assertEqual(index.read_text(),self.WHOLE)
