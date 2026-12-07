"""Publication brings a finished run's results under management by link (ADR-013).

Issue #59: the published path and the object in the project's store become two
names of one read-only inode, ``storage_ref`` stops being null, and leaving the
store -- an export, a working copy for an engine -- never hands anyone a file
they cannot write.
"""
import json
import stat
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch
from uuid import uuid4

import test_pipeline_execution as execution
from biomolexplorer.artifact_manager import ArtifactManager, STORE_FOLDER
from biomolexplorer.catalog import new_stage
from biomolexplorer.content_store import ContentStore
from biomolexplorer.pipeline import PipelineService


class RunAdoptionTests(unittest.TestCase):
    setUp = execution.PipelineExecutionTests.setUp
    tearDown = execution.PipelineExecutionTests.tearDown
    save = execution.PipelineExecutionTests.save
    wait = execution.PipelineExecutionTests.wait
    finish_selected = execution.PipelineExecutionTests.finish_selected
    immediate_manager = execution.PipelineExecutionTests.immediate_manager

    def store_of_project(self):
        return ContentStore(self.store.project_dir(self.project_id).joinpath(*STORE_FOLDER))

    def execute(self, *, fail_operations=()):
        stage = new_stage('retrieve_compounds')
        self.save([stage])
        manager, calls = self.immediate_manager(fail_operations=fail_operations)
        with patch('biomolexplorer.pipeline.JobManager', manager):
            service = PipelineService(self.store, worker_python=sys.executable)
            try:
                return self.finish_selected(service, service.submit(self.token, self.project_id))
            finally:
                service.close()

    def published(self):
        with self.store.connect() as db:
            return [dict(row) for row in db.execute('''SELECT storage_path,content_sha256,occurrence_id
                FROM artifact_instances WHERE project_id=?''', (self.project_id,))]

    def test_a_finished_run_adopts_every_result_it_published(self):
        run = self.execute()
        self.assertEqual(run['status'], 'succeeded', run['error'])
        store = self.store_of_project()
        rows = self.published()
        self.assertTrue(rows)
        for row in rows:
            path = Path(row['storage_path'])
            self.assertTrue(row['content_sha256'], row)
            object_path = store.object_path(row['content_sha256'])
            # One inode under two names, and the store's own mode on it.
            self.assertEqual(path.stat().st_ino, object_path.stat().st_ino, row['storage_path'])
            self.assertGreaterEqual(path.stat().st_nlink, 2)
            self.assertEqual(stat.S_IMODE(path.stat().st_mode), 0o444)
        with self.store.connect() as db:
            objects = [dict(r) for r in db.execute('SELECT sha256,size,storage_ref FROM content_objects')]
        self.assertTrue(objects)
        # Before #59 every one of these was null, in all 34,762 rows of the
        # reference workspace's large project.
        for row in objects:
            self.assertTrue(row['storage_ref'])
            self.assertGreater(row['size'], 0)
            self.assertTrue(store.has(row['sha256']))
        # One object per distinct content, however many names publish it.
        self.assertEqual(store.usage()['objects'], len({row['content_sha256'] for row in rows}))

    def test_the_sweep_keeps_what_the_catalog_still_references(self):
        self.execute()
        store = self.store_of_project()
        before = store.usage()
        self.assertEqual(ArtifactManager(self.store, self.project_id).sweep(), 0)
        self.assertEqual(store.usage(), before)

    def test_a_run_that_failed_is_not_adopted(self):
        run = self.execute(fail_operations=('retrieve_compounds',))
        self.assertEqual(run['status'], 'failed')
        # What a failed run left is for ADR-010 to classify and remove, not to
        # freeze read-only in a store.
        self.assertEqual(self.store_of_project().stored(), set())
        for row in self.published():
            path = Path(row['storage_path'])
            if path.is_file():
                self.assertTrue(path.stat().st_mode & 0o200, row['storage_path'])

    def test_a_storage_failure_does_not_undo_a_finished_run(self):
        with patch.object(ContentStore, 'adopt', side_effect=OSError('disco cheio')):
            run = self.execute()
        self.assertEqual(run['status'], 'succeeded', run['error'])
        rows = self.published()
        self.assertTrue(rows)
        # The results are where the run left them, and writable.
        for row in rows:
            path = Path(row['storage_path'])
            self.assertTrue(path.is_file())
            self.assertTrue(path.stat().st_mode & 0o200)

    def test_exporting_an_adopted_project_hands_out_files_the_reader_can_write(self):
        self.execute()
        from biomolexplorer.project_archive import export_project, import_project
        archive = export_project(self.store, self.token, self.project_id)
        with zipfile.ZipFile(archive) as opened:
            entries = [info for info in opened.infolist() if not info.is_dir()]
            self.assertTrue(entries)
            for info in entries:
                if info.filename == 'manifest.json':
                    continue
                # #40 shipped a published DOCK6 grid as -r--r--r-- once; an
                # archive of adopted results would do it to every file.
                self.assertTrue((info.external_attr >> 16) & 0o200, info.filename)
        with tempfile.TemporaryDirectory() as directory:
            imported = import_project(self.store, self.token, archive, Path(directory) / 'copy')
            root = self.store.project_dir(imported['id'])
            with self.store.connect() as db:
                rows = [dict(r) for r in db.execute('''SELECT storage_path,content_sha256
                    FROM artifact_instances WHERE project_id=?''', (imported['id'],))]
            self.assertTrue(rows)
            for row in rows:
                path = Path(row['storage_path'])
                if path.is_file():
                    self.assertTrue(path.stat().st_mode & 0o200, row['storage_path'])
            for path in (root.joinpath(*STORE_FOLDER, 'objects')).rglob('*'):
                # The managed objects of the copy are read-only, as the store
                # requires: the import sets the modes itself.
                if path.is_file():
                    self.assertEqual(stat.S_IMODE(path.stat().st_mode), 0o444)

    def test_a_project_of_an_earlier_release_still_opens_and_resolves(self):
        run = self.execute()
        store = self.store_of_project()
        rows = self.published()
        # An earlier release recorded the identity and managed no bytes: null
        # storage_ref, no object, the result a plain file on disk.
        for row in rows:
            path = Path(row['storage_path'])
            content = path.read_bytes()
            object_path = store.object_path(row['content_sha256'])
            path.unlink()
            object_path.replace(path)
            Path(path).chmod(0o644)
        with self.store.connect() as db:
            db.execute('UPDATE content_objects SET storage_ref=NULL,size=0')
        manager = ArtifactManager(self.store, self.project_id)
        self.assertEqual(store.stored(), set())
        for row in rows:
            resolved = manager.resolve(row['occurrence_id'])
            self.assertEqual(resolved.read_bytes(), content)
            self.assertEqual(str(resolved), row['storage_path'])
        # And it can be brought under management afterwards, which is what the
        # migration of existing results will do, one project at a time.
        self.assertTrue(manager.register(rows[0]['occurrence_id']))
        self.assertEqual(Path(rows[0]['storage_path']).stat().st_ino,
                         store.object_path(rows[0]['content_sha256']).stat().st_ino)

    def test_the_checkpoint_roots_are_the_ones_a_job_is_given(self):
        from biomolexplorer.artifact_manager import checkpoint_stores
        cache = self.store.project_dir(self.project_id) / '.biomolexplorer/cache'
        # The two roots jobs.py names: the calculation cache beside the ligand
        # preparation, and the cache directory's own receptor store.
        self.assertEqual(checkpoint_stores(cache), [])
        for root in (cache / 'calculations' / 'objects', cache / 'store' / 'objects'):
            root.mkdir(parents=True)
        self.assertEqual([str(found.root) for found in checkpoint_stores(cache)],
                         [str(cache / 'calculations'), str(cache / 'store')])
        # An explicit preparation cache moves the calculation root with it.
        elsewhere = self.store.project_dir(self.project_id) / 'other'
        (elsewhere / 'calculations' / 'objects').mkdir(parents=True)
        self.assertIn(str(elsewhere / 'calculations'),
                      [str(found.root) for found in
                       checkpoint_stores(cache, elsewhere / 'ligand-preparation')])

    def test_a_result_the_engine_cache_holds_is_adopted_by_borrowing_it(self):
        """#40, correction 2: one inode for the cache's object and the result."""
        from biomolexplorer.artifact_manager import checkpoint_stores
        self.execute()
        store = self.store_of_project()
        row = self.published()[0]
        path = Path(row['storage_path'])
        content = path.read_bytes()
        # Undo this one result's adoption, and let the run's calculation cache
        # hold its bytes, as a DOCK6 site checkpoint does.
        store.object_path(row['content_sha256']).unlink()
        path.unlink()
        path.write_bytes(content)
        path.chmod(0o644)
        cache = self.store.project_dir(self.project_id) / '.biomolexplorer/cache'
        checkpoint = ContentStore(cache / 'calculations')
        kept = cache / 'input'
        kept.mkdir(parents=True)
        (kept / path.name).write_bytes(content)
        held = checkpoint.put(kept / path.name)
        self.assertNotEqual(path.stat().st_ino, checkpoint.object_path(held).stat().st_ino)
        manager = ArtifactManager(self.store, self.project_id, donors=checkpoint_stores(cache))
        self.assertEqual(manager.register(row['occurrence_id']), held)
        inode = checkpoint.object_path(held).stat().st_ino
        self.assertEqual(path.stat().st_ino, inode)
        self.assertEqual(store.object_path(held).stat().st_ino, inode)
        self.assertEqual(stat.S_IMODE(path.stat().st_mode), 0o444)
        self.assertTrue(store.verify(held))
        self.assertTrue(checkpoint.verify(held))


if __name__ == '__main__':
    unittest.main()
