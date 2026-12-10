"""A consumer may read a finished result; it may not rewrite one.

The handoff that #89 is about is the one ``_materialize_inputs`` makes by
reference: when a block reads a single table identical to the producer's
artifact, its ``base_input_path`` *is* the producer's artifact folder.  The
comment there called it a read-only handoff and nothing enforced it, which is
how #85 cost the reference workspace 57 reusable units.

These tests fix the line: inside a folder the running operation does not own,
a pre-existing file may not be overwritten, a new file may be created, and the
operation's own output is unrestricted.  They also record *why* the barrier is
not in the file system, and that the owner is not a consumer.
"""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd
from kernel.utilities import fileHandling

from biomolexplorer import artifact_barrier, worker
from biomolexplorer.artifact_barrier import ProtectedArtifact
from biomolexplorer.storage import copy_out, write_dataframe, write_json, write_text

INDEX = 'PDB_CODE,LIGAND,RESNUM,CHAIN,RESOLUTION\n1ABC,LIG,1,A,2.0\n2ABC,LIG,2,A,2.1\n'


class BarrierCase(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.addCleanup(artifact_barrier.disarm)
        self.root = Path(temporary.name)
        # The producer: a finished retrieval, as the catalog recorded it.
        self.producer = self.root / 'jobs' / 'producer' / 'artifacts' / 'PDB' / 'Estruturas'
        self.producer.mkdir(parents=True)
        self.index = self.producer / 'pdb_codes.csv'
        self.index.write_text(INDEX)
        self.index.chmod(0o444)
        (self.producer / '4M0E.pdb').write_text('ATOM\n')
        # The consumer: its own job folder.
        self.output = self.root / 'jobs' / 'consumer' / 'artifacts'
        self.output.mkdir(parents=True)

    def arm(self, operation='redocking'):
        return artifact_barrier.arm([self.output, self.output.parent],
                                    watch=[self.producer], operation=operation)


class WriteBarrierTests(BarrierCase):
    def test_the_write_of_issue_85_is_refused_through_the_seam_the_wrapper_uses(self):
        self.arm()
        frame = pd.DataFrame([{'PDB_CODE': '1ABC', 'LIGAND': 'LIG', 'RESNUM': 1, 'CHAIN': 'A'}])
        with self.assertRaises(ProtectedArtifact) as refused:
            # Exactly the call ``perform_redocking`` used to make: the legacy
            # file handler publishes through ``storage.write_dataframe``.
            fileHandling(input_path=str(self.producer),
                         output_path=str(self.producer)).dataframe_to_csv('pdb_codes', frame)
        self.assertIn('pdb_codes.csv', str(refused.exception))
        self.assertIn('redocking', str(refused.exception))
        self.assertEqual(self.index.read_text(), INDEX)

    def test_every_publishing_function_of_the_seam_asks(self):
        self.arm()
        for write in (lambda: write_dataframe(pd.DataFrame([{'a': 1}]), self.index),
                      lambda: write_text('x', self.index),
                      lambda: write_json({'a': 1}, self.index),
                      lambda: copy_out(self.producer / '4M0E.pdb', self.index)):
            with self.subTest(write=write), self.assertRaises(ProtectedArtifact):
                write()
        self.assertEqual(self.index.read_text(), INDEX)

    def test_creating_a_file_beside_what_it_reads_is_allowed_and_so_is_writing_it_again(self):
        self.arm()
        # This is how the redocking preparation works: ``Prepared/`` is written
        # inside the folder the complexes are read from.  Refusing it would
        # break the pipeline, so only pre-existing bytes are protected.
        prepared = self.producer / 'Prepared' / '1ABC.dockprep.pdb'
        write_text('first', prepared)
        write_text('second', prepared)
        self.assertEqual(prepared.read_text(), 'second')

    def test_the_operations_own_output_is_not_restricted(self):
        self.arm()
        own = self.output / 'Target' / 'pdb_codes.csv'
        write_text(INDEX, own)
        write_text('rewritten', own)
        self.assertEqual(own.read_text(), 'rewritten')
        # And so is the rest of its job folder: progress, ledger, logs.
        write_json({'stage': 'done'}, self.output.parent / 'progress.json')

    def test_a_cache_inside_a_folder_it_reads_is_not_a_recorded_artifact(self):
        self.arm()
        for name in ('.calculation-cache', 'logs', '__pycache__'):
            cached = self.producer / name / 'entry'
            cached.parent.mkdir(parents=True, exist_ok=True)
            cached.write_text('old')
            with self.subTest(name=name):
                write_text('new', cached)
                self.assertEqual(cached.read_text(), 'new')

    def test_nothing_is_guarded_when_no_operation_is_running(self):
        # The owner's paths run unarmed, in the UI process: the ligand
        # curation rewrites this very file on purpose and re-records the
        # manifest in the same transaction, and the maintenance of #85
        # restores bytes against a proof.  Neither is a consumer.
        self.assertIsNone(artifact_barrier.current())
        self.index.chmod(0o644)
        write_text('curado', self.index)
        self.assertEqual(self.index.read_text(), 'curado')


class CensusTests(BarrierCase):
    def test_a_write_that_bypasses_the_seam_is_named_before_the_result_is_recorded(self):
        barrier = self.arm()
        self.index.chmod(0o644)
        with self.index.open('w') as stream:
            stream.write('PDB_CODE,LIGAND,RESNUM,CHAIN,RESOLUTION\n')
        with self.assertRaises(ProtectedArtifact) as refused:
            barrier.verify()
        self.assertIn('pdb_codes.csv', str(refused.exception))
        self.assertIn('alterado', json.dumps(barrier.differences()))

    def test_a_removed_file_is_named_too(self):
        barrier = self.arm()
        self.index.unlink()
        self.assertEqual([item['state'] for item in barrier.differences()], ['removido'])
        with self.assertRaises(ProtectedArtifact):
            barrier.verify()

    def test_an_untouched_folder_passes_and_a_new_file_is_not_a_difference(self):
        barrier = self.arm()
        write_text('first', self.producer / 'Prepared' / '1ABC.dockprep.pdb')
        self.assertEqual(barrier.differences(), [])
        self.assertEqual(barrier.verify(), [])

    def test_a_folder_given_whole_does_not_make_the_run_fail_on_its_own_files(self):
        """What the full suite found: ``base_input_path`` can be the workspace.

        ``test_application`` submits ``admet`` with the workspace root as its
        input folder, and the operation's own ``execution.log`` grows inside it
        while it runs.  Its own files are not a change to a finished result,
        and neither are the artifacts another job is writing at the same time.
        """
        jobs = self.root / 'jobs'
        own_log = self.output.parent / 'execution.log'
        own_log.write_text('start\n')
        neighbour = jobs / 'outro' / 'artifacts' / 'compounds.csv'
        neighbour.parent.mkdir(parents=True)
        neighbour.write_text('a\n')
        asset = self.root / 'input.csv'
        asset.write_text('molecule_chembl_id\n')
        barrier = artifact_barrier.arm([self.output, self.output.parent],
                                       watch=[self.root], operation='admet')
        own_log.write_text('start\nmore\n')
        neighbour.write_text('a\nb\n')
        self.assertEqual(barrier.differences(), [])
        # The owner's own file, outside the job tree, is still watched.
        self.assertIn(asset.resolve(), barrier.census)
        asset.write_text('molecule_chembl_id\nx\n')
        self.assertEqual([item['state'] for item in barrier.differences()], ['alterado'])

    def test_a_producers_artifact_folder_is_censused_even_though_it_sits_under_jobs(self):
        # The pruning above must not reach the normal case: the watched root is
        # the producer's own artifact folder, which lives under ``jobs`` too.
        barrier = self.arm()
        self.assertIn(self.index.resolve(), barrier.census)

    def test_the_census_skips_the_caches_and_reports_its_own_limit(self):
        cached = self.producer / '.calculation-cache' / 'index.sqlite3'
        cached.parent.mkdir()
        cached.write_text('x')
        barrier = self.arm()
        self.assertNotIn(cached.resolve(), barrier.census)
        self.assertEqual(barrier.over_limit, [])
        with patch.object(artifact_barrier, 'CENSUS_LIMIT', 0):
            self.assertEqual(artifact_barrier.Barrier([self.output]).watch([self.producer]).over_limit,
                             [str(self.producer.resolve())])


class FileSystemTests(BarrierCase):
    def test_a_read_only_artifact_does_not_stop_the_products_own_publication(self):
        """Why the barrier is not a chmod.

        ``os.replace`` needs write permission on the *directory*, and knows
        nothing about the mode of the file it replaces.  The ``pdb_codes.csv``
        of #85 was ``0444`` and was rewritten anyway -- and came out with the
        temporary file's mode, not its own.
        """
        self.assertEqual(self.index.stat().st_mode & 0o777, 0o444)
        write_text('truncado\n', self.index)
        self.assertEqual(self.index.read_text(), 'truncado\n')
        self.assertNotEqual(self.index.stat().st_mode & 0o777, 0o444)


class WorkerScopeTests(BarrierCase):
    def request(self):
        return {'operation': 'fingerprints', 'output_path': str(self.output),
                'parameters': {'base_input_path': str(self.producer)}}

    def test_the_worker_arms_the_barrier_around_the_operation_and_disarms_after(self):
        seen = {}

        def operation(**request):
            barrier = artifact_barrier.current()
            seen['operation'] = barrier.operation
            seen['owns_output'] = barrier.owns(self.output / 'compounds.csv')
            seen['watches_producer'] = self.index.resolve() in barrier.census
            with self.assertRaises(ProtectedArtifact):
                write_text('x', self.index)
            return type('Result', (), {'to_dict': lambda self: {'artifacts': []}})()

        request = self.root / 'request.json'
        request.write_text(json.dumps(self.request()))
        result = self.root / 'result.json'
        environment = {'BIOMOL_LOG_DIR': str(self.root / 'logs'),
                       'BIOMOL_PROGRESS_FILE': str(self.root / 'progress.json')}
        with patch.dict(os.environ, environment), \
                patch.object(worker, 'execute_operation', operation), \
                patch.object(worker.sys, 'argv', ['worker', str(request), str(result)]):
            self.assertEqual(worker.main(), 0)
        self.assertEqual(seen, {'operation': 'fingerprints', 'owns_output': True, 'watches_producer': True})
        self.assertIsNone(artifact_barrier.current())
        self.assertEqual(self.index.read_text(), INDEX)

    def test_a_stage_that_changed_a_finished_result_fails_and_writes_no_result(self):
        def operation(**request):
            self.index.chmod(0o644)
            self.index.write_text('truncado\n')
            return type('Result', (), {'to_dict': lambda self: {'artifacts': []}})()

        request = self.root / 'request.json'
        request.write_text(json.dumps(self.request()))
        result = self.root / 'result.json'
        environment = {'BIOMOL_LOG_DIR': str(self.root / 'logs'),
                       'BIOMOL_PROGRESS_FILE': str(self.root / 'progress.json')}
        with patch.dict(os.environ, environment), \
                patch.object(worker, 'execute_operation', operation), \
                patch.object(worker.sys, 'argv', ['worker', str(request), str(result)]):
            self.assertEqual(worker.main(), 1)
        reported = json.loads(result.read_text())
        self.assertIn('ProtectedArtifact', reported['error'])
        self.assertIn('pdb_codes.csv', reported['error'])
        self.assertNotIn('artifacts', reported)

    def test_the_log_and_cache_folders_the_supervisor_points_at_are_owned(self):
        environment = {'BIOMOL_LOG_DIR': str(self.root / 'logs'), 'BIOMOL_CACHE_DIR': str(self.root / 'cache'),
                       'MPLCONFIGDIR': str(self.root / 'mpl')}
        with patch.dict(os.environ, environment):
            owned, watch = worker.barrier_scope(self.request())
        self.assertEqual(watch, [str(self.producer)])
        barrier = artifact_barrier.Barrier(owned, operation='fingerprints')
        for name in ('logs/backend.log', 'cache/views/x.json', 'mpl/fontlist.json'):
            with self.subTest(name=name):
                self.assertTrue(barrier.owns((self.root / name).resolve()))
        self.assertFalse(barrier.owns(self.index.resolve()))


if __name__ == '__main__':
    unittest.main()
