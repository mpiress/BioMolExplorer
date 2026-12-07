"""Results already on disk are brought under management in two steps (ADR-013).

Issue #59: a run adopts what it publishes, but every result of an earlier
release is still a plain file with a null ``storage_ref``.  ``store_adoption``
closes that gap for one project, as a dry run whose digest confirms what is
applied, and the lifecycle accounting has to keep telling the truth about bytes
once a published result has two names.
"""
import json
import stat
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import test_pipeline_execution as execution
from biomolexplorer import store_adoption
from biomolexplorer.artifact_manager import ArtifactManager, STORE_FOLDER
from biomolexplorer.catalog import new_stage
from biomolexplorer.content_store import ContentStore
from biomolexplorer.pipeline import PipelineService


class StoreAdoptionMigrationTests(unittest.TestCase):
    setUp = execution.PipelineExecutionTests.setUp
    tearDown = execution.PipelineExecutionTests.tearDown
    save = execution.PipelineExecutionTests.save
    wait = execution.PipelineExecutionTests.wait
    finish_selected = execution.PipelineExecutionTests.finish_selected
    immediate_manager = execution.PipelineExecutionTests.immediate_manager

    def store_of_project(self):
        return ContentStore(self.store.project_dir(self.project_id).joinpath(*STORE_FOLDER))

    def execute(self):
        self.save([new_stage('retrieve_compounds')])
        manager, _ = self.immediate_manager()
        with patch('biomolexplorer.pipeline.JobManager', manager):
            service = PipelineService(self.store, worker_python=sys.executable)
            try:
                return self.finish_selected(service, service.submit(self.token, self.project_id))
            finally:
                service.close()

    def rows(self):
        with self.store.connect() as db:
            return [dict(row) for row in db.execute('''SELECT DISTINCT storage_path,content_sha256,occurrence_id
                FROM artifact_instances WHERE project_id=? AND content_sha256 IS NOT NULL''', (self.project_id,))]

    def legacy(self):
        """Undo the adoption, leaving the project exactly as a release before #59.

        The published result is a plain writable file, the store holds nothing
        and ``storage_ref`` is null -- the state measured in all 34,762 rows of
        the reference workspace.
        """
        run = self.execute()
        self.assertEqual(run['status'], 'succeeded', run['error'])
        store = self.store_of_project()
        rows = self.rows()
        self.assertTrue(rows)
        for row in rows:
            path = Path(row['storage_path'])
            object_path = store.object_path(row['content_sha256'])
            if object_path.is_file():
                path.unlink()
                object_path.replace(path)
            path.chmod(0o644)
        with self.store.connect() as db:
            db.execute('UPDATE content_objects SET storage_ref=NULL')
        self.assertEqual(store.stored(), set())
        return rows

    # -- the dry run ------------------------------------------------------

    def test_the_dry_run_lists_what_is_not_managed_and_only_reads(self):
        rows = self.legacy()
        before = {Path(row['storage_path']).stat().st_ino for row in rows}
        plan = store_adoption.plan(self.store, self.project_id)
        self.assertEqual(plan['adoptable'], len(rows))
        self.assertEqual(plan['managed'], 0)
        self.assertEqual(plan['missing'], 0)
        self.assertTrue(plan['bytes_managed'] > 0)
        self.assertTrue(plan['examples'])
        # Nothing moved, nothing was adopted and nothing became read-only.
        self.assertEqual({Path(row['storage_path']).stat().st_ino for row in rows}, before)
        self.assertEqual(self.store_of_project().stored(), set())
        for row in rows:
            self.assertTrue(Path(row['storage_path']).stat().st_mode & 0o200)
        self.assertEqual(plan['digest'], store_adoption.plan(self.store, self.project_id)['digest'])

    def test_the_dry_run_of_an_adopted_project_has_nothing_to_do(self):
        rows = self.execute() and self.rows()
        plan = store_adoption.plan(self.store, self.project_id)
        self.assertEqual(plan['adoptable'], 0)
        self.assertEqual(plan['managed'], len(rows))
        self.assertEqual(plan['bytes_managed'], 0)
        self.assertEqual(plan['bytes_reclaimed'], 0)

    # -- the application --------------------------------------------------

    def test_the_application_adopts_exactly_what_the_dry_run_listed(self):
        rows = self.legacy()
        plan = store_adoption.plan(self.store, self.project_id)
        summary = store_adoption.apply(self.store, self.project_id, plan['digest'])
        self.assertEqual(summary['adopted'], plan['adoptable'])
        self.assertEqual(summary['refused'], {})
        self.assertEqual(summary['bytes_managed'], plan['bytes_managed'])
        self.assertEqual(summary['bytes_reclaimed'], plan['bytes_reclaimed'])
        store = self.store_of_project()
        for row in rows:
            path = Path(row['storage_path'])
            object_path = store.object_path(row['content_sha256'])
            self.assertEqual(path.stat().st_ino, object_path.stat().st_ino, row['storage_path'])
            self.assertGreaterEqual(path.stat().st_nlink, 2)
            self.assertEqual(stat.S_IMODE(path.stat().st_mode), 0o444)
        with self.store.connect() as db:
            objects = [dict(r) for r in db.execute('SELECT sha256,size,storage_ref FROM content_objects')]
        for row in objects:
            self.assertTrue(row['storage_ref'], row)
            self.assertGreater(row['size'], 0)
        # Running it again finds nothing left to do, and changes nothing.
        again = store_adoption.plan(self.store, self.project_id)
        self.assertEqual(again['adoptable'], 0)
        self.assertEqual(store_adoption.apply(self.store, self.project_id, again['digest'])['adopted'], 0)

    def test_the_application_records_the_action_and_writes_the_audit(self):
        self.legacy()
        plan = store_adoption.plan(self.store, self.project_id)
        summary = store_adoption.apply(self.store, self.project_id, plan['digest'])
        with self.store.connect() as db:
            action = db.execute('''SELECT * FROM lifecycle_actions WHERE project_id=? AND action=?''',
                                (self.project_id, 'adopt_published')).fetchone()
        self.assertIsNotNone(action)
        self.assertEqual(action['id'], summary['action_id'])
        self.assertEqual(action['plan_digest'], plan['digest'])
        self.assertIsNotNone(action['finished'])
        audit = json.loads(Path(summary['audit']).read_text())
        self.assertEqual(audit['plan_digest'], plan['digest'])
        self.assertEqual(len(audit['items']), plan['adoptable'])
        self.assertEqual(audit['summary']['adopted'], summary['adopted'])

    def test_a_stale_digest_is_refused(self):
        self.legacy()
        with self.assertRaises(ValueError):
            store_adoption.apply(self.store, self.project_id, 'f' * 64)

    def test_a_result_whose_bytes_diverged_is_refused_and_left_alone(self):
        rows = self.legacy()
        victim = Path(rows[0]['storage_path'])
        victim.write_text(victim.read_text() + '\nalterado fora do BioMolExplorer\n')
        plan = store_adoption.plan(self.store, self.project_id)
        summary = store_adoption.apply(self.store, self.project_id, plan['digest'])
        self.assertIn(rows[0]['occurrence_id'], summary['refused'])
        # The file stays where it is, writable, with the bytes it has now: the
        # migration is the wrong moment to decide what a divergence means.
        self.assertTrue(victim.stat().st_mode & 0o200)
        self.assertIn('alterado fora', victim.read_text())
        self.assertFalse(self.store_of_project().has(rows[0]['content_sha256']))

    def test_a_second_name_of_one_content_is_relinked_and_frees_its_bytes(self):
        rows = self.legacy()
        source = Path(rows[0]['storage_path'])
        store = self.store_of_project()
        digest = rows[0]['content_sha256']
        # The store already holds this content, as a legacy indexing would have
        # left it: adopting the published name replaces it with a link.
        store.put(source)
        size = source.stat().st_size
        plan = store_adoption.plan(self.store, self.project_id)
        self.assertGreaterEqual(plan['bytes_reclaimed'], size)
        summary = store_adoption.apply(self.store, self.project_id, plan['digest'])
        self.assertGreaterEqual(summary['bytes_reclaimed'], size)
        self.assertEqual(source.stat().st_ino, store.object_path(digest).stat().st_ino)

    def test_more_occurrences_of_one_file_free_it_once(self):
        rows = self.legacy()
        shared = rows[0]
        with self.store.connect() as db:
            columns = [item[1] for item in db.execute('PRAGMA table_info(artifact_instances)')]
            original = dict(db.execute('SELECT * FROM artifact_instances WHERE project_id=? AND occurrence_id=?',
                                       (self.project_id, shared['occurrence_id'])).fetchone())
            # The same published file, indexed by another run: one more
            # occurrence over one inode, which is work to do and nothing to free.
            for suffix in ('-b', '-c'):
                extra = dict(original, occurrence_id=original['occurrence_id'] + suffix)
                db.execute('INSERT INTO artifact_instances VALUES (' + ','.join('?' * len(columns)) + ')',
                           [extra[name] for name in columns])
        plan = store_adoption.plan(self.store, self.project_id)
        self.assertEqual(plan['adoptable'], len(rows) + 2)
        self.assertEqual(plan['files'], len(rows))
        self.assertEqual(plan['duplicates'], 0)
        self.assertEqual(plan['bytes_reclaimed'], 0)
        # Each file's bytes are charged once, however many occurrences name it.
        self.assertEqual(plan['bytes_managed'],
                         sum(Path(row['storage_path']).stat().st_size for row in rows))
        summary = store_adoption.apply(self.store, self.project_id, plan['digest'])
        self.assertEqual(summary['adopted'], len(rows) + 2)
        self.assertEqual(summary['bytes_managed'], plan['bytes_managed'])
        self.assertEqual(summary['bytes_reclaimed'], 0)

    def test_the_migration_waits_for_a_running_execution(self):
        self.legacy()
        plan = store_adoption.plan(self.store, self.project_id)
        with self.store.connect() as db:
            db.execute("UPDATE runs SET status='running'")
        with self.assertRaises(ValueError):
            store_adoption.apply(self.store, self.project_id, plan['digest'])

    def test_a_result_that_is_gone_is_counted_and_not_adopted(self):
        rows = self.legacy()
        Path(rows[0]['storage_path']).unlink()
        plan = store_adoption.plan(self.store, self.project_id)
        self.assertEqual(plan['missing'], 1)
        self.assertEqual(plan['adoptable'], len(rows) - 1)
        self.assertEqual(store_adoption.apply(self.store, self.project_id, plan['digest'])['adopted'],
                         len(rows) - 1)

    # -- the bytes the lifecycle reports ---------------------------------

    def test_the_protected_set_reports_the_bytes_the_project_holds(self):
        from biomolexplorer.lifecycle import plan_project
        self.legacy()
        before = plan_project(self.store, self.project_id)['protected']['referenced']
        self.assertGreater(before['bytes'], 0)
        store_adoption.apply(self.store, self.project_id,
                             store_adoption.plan(self.store, self.project_id)['digest'])
        after = plan_project(self.store, self.project_id)['protected']['referenced']
        # Adoption adds a name, not bytes.  Counting what deleting one name
        # frees would report a project full of results as holding none.
        self.assertEqual(after['bytes'], before['bytes'])
        self.assertEqual(after['inodes'], before['inodes'])
        # And the part the store now holds under its own address is named.
        self.assertGreater(after['shared'], 0)
        self.assertEqual(before['shared'], 0)

    def test_a_deleted_project_reports_the_bytes_its_purge_would_free(self):
        from biomolexplorer.lifecycle import deleted_projects
        self.legacy()

        def measured():
            report = deleted_projects(self.store, self.token, retention_days=0)
            return next(item for item in report['projects'] if item['project_id'] == self.project_id)

        with self.store.connect() as db:
            db.execute('UPDATE projects SET deleted=1 WHERE id=?', (self.project_id,))
        before = measured()
        self.assertGreater(before['bytes'], 0)
        summary = store_adoption.apply(self.store, self.project_id,
                                       store_adoption.plan(self.store, self.project_id)['digest'])
        after = measured()
        audit = Path(summary['audit'])
        # The whole folder goes, both names of each result with it, so the
        # purge frees the result bytes it freed before the adoption; the only
        # thing added is the migration's own audit file, one new inode.
        self.assertEqual(after['bytes'] - before['bytes'], audit.stat().st_size)
        self.assertEqual(after['inodes'] - before['inodes'], 1)
        # Each adopted result gained a name, and the report counts the names.
        self.assertGreater(after['files'] - before['files'], 1)

    def test_a_reclaim_class_still_reports_what_deleting_one_name_frees(self):
        from biomolexplorer.lifecycle import _entry
        self.execute()
        store = self.store_of_project()
        row = self.rows()[0]
        # The object and the published result are one inode: removing either
        # name alone frees nothing, and the class says so.
        self.assertEqual(_entry(store.object_path(row['content_sha256']))[0], 0)
        self.assertEqual(_entry(Path(row['storage_path']))[0], 0)


if __name__ == '__main__':
    unittest.main()
