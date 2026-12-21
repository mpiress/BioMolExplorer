"""Reading GNINA without GNINA installed, and without a GPU.

Every test here runs on recorded output and on stand-in executables. The engine
is optional, and an optional engine whose tests need it is untestable on the
machines that do not have it -- which is most of them.

The fixtures are not invented. Their labels, their precision and their data tags
were taken from GNINA's own source: gninasrc/main/main.cpp writes the standard
output, gninasrc/lib/result_info.cpp writes the pose files. The project's
documentation describes neither.
"""
import contextlib
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from biomolexplorer.consensus_model import ASCENDING, DESCENDING
from biomolexplorer.gnina_engine import (CNN_SCORING_VALUES, CORRELATED, METRICS, metric_sources,
                                         pose_metrics, run_capturing, score_command, score_metrics)
from biomolexplorer.gnina_tools import ENVIRONMENT_VARIABLE, gnina_executable, gnina_source, runnable
from biomolexplorer.processes import ScientificToolError

FIXTURES = Path(__file__).parent/'fixtures'/'gnina'


@contextlib.contextmanager
def no_engine_anywhere():
    """A machine where GNINA is not installed, stated instead of assumed.

    These tests used to describe absence by emptying the PATH alone, which was
    true of every machine until one of us installed the engine: resolution also
    walks the usual build directories under the home, so a developer who ran
    the installer started failing three tests that are about absence and not
    about their machine. The home is pointed at an empty directory here, which
    is what "not installed" has to mean for a test that may run anywhere.
    """
    import os
    with tempfile.TemporaryDirectory() as home, \
            mock.patch.dict(os.environ, {'PATH': os.path.join(home, 'nowhere')}, clear=False), \
            mock.patch.object(Path, 'home', return_value=Path(home)):
        os.environ.pop(ENVIRONMENT_VARIABLE, None)
        yield Path(home)


class ScoreOutputTests(unittest.TestCase):
    def test_the_three_metrics_are_read_under_their_canonical_names(self):
        """The empirical affinity has two spellings and one meaning.

        On the standard output GNINA prints it as `Affinity:`; in a pose file
        the same quantity is tagged `minimizedAffinity`. A result that recorded
        whichever spelling it happened to read would not be comparable with
        itself, so the name is normalized and the reader never sees the
        difference.
        """
        found = score_metrics((FIXTURES/'score_only.txt').read_text())
        self.assertEqual(found['minimizedAffinity'], -7.33142)
        self.assertEqual(found['CNNscore'], 0.77465)
        self.assertEqual(found['CNNaffinity'], 6.07873)
        self.assertEqual(found['CNNvariance'], 0.00123)
        self.assertEqual(found['intramolecular_energy'], -0.12345)
        self.assertNotIn('Affinity', found)

    def test_an_absent_variance_is_not_a_malformed_output(self):
        """GNINA prints the variance only when it is positive.

        A single-model run has none, and demanding it would make an ordinary
        run look broken. A CNN score of exactly zero, on the other hand, is a
        value: it is read and kept.
        """
        found = score_metrics((FIXTURES/'score_only_no_variance.txt').read_text())
        self.assertEqual(found['CNNscore'], 0.)
        self.assertNotIn('CNNvariance', found)
        self.assertEqual(sorted(set(METRICS)-set(found)), [])

    def test_output_that_is_not_gninas_is_refused_rather_than_read_as_empty(self):
        """Nothing read is not the same as nothing to say.

        An empty dictionary would travel downstream looking like a molecule
        about which the engine had no opinion. It is a failure to read, and it
        says so.
        """
        for text in ('', 'segmentation fault', 'Commandline: gnina\nUsing random seed: 1\n'):
            with self.assertRaisesRegex(ValueError, 'nenhuma métrica conhecida'):
                score_metrics(text)

    def test_a_partial_output_names_what_is_missing(self):
        """Two of three is not a result; the message says which one is absent."""
        partial = 'Affinity: -7.00000 (kcal/mol)\nCNNscore: 0.50000 \n'
        with self.assertRaisesRegex(ValueError, 'CNNaffinity'):
            score_metrics(partial)

    def test_a_value_that_cannot_be_ranked_is_reported_as_such(self):
        """nan is written by GNINA, not missing from it.

        Read as absent it would be reported as a metric the engine never wrote.
        It wrote one, and it cannot be ranked, which is a different thing to
        tell whoever is looking at the run.
        """
        text = 'Affinity: nan (kcal/mol)\nCNNscore: 0.50000 \nCNNaffinity: 6.00000\n'
        with self.assertRaisesRegex(ValueError, 'não finito'):
            score_metrics(text)


class PoseFileTests(unittest.TestCase):
    def test_sdf_data_tags_are_read_pose_by_pose(self):
        """One dictionary per record, in file order, by GNINA's own tag names."""
        poses = pose_metrics(FIXTURES/'poses.sdf')
        self.assertEqual(len(poses), 2)
        self.assertEqual(poses[0]['minimizedAffinity'], -7.33142)
        self.assertEqual(poses[0]['CNNscore'], 0.7746526003)
        self.assertEqual(poses[0]['CNNaffinity'], 6.0787324905)
        self.assertEqual(poses[1]['minimizedAffinity'], -5.21)

    def test_a_metric_gnina_did_not_write_is_absent_and_not_zero(self):
        """A missing number must never read as a confident bad one.

        The second pose of the fixture carries no CNN affinity. Zero would rank
        it as the worst candidate in the set; absent says the engine did not
        answer, which is what happened.
        """
        poses = pose_metrics(FIXTURES/'poses.sdf')
        self.assertNotIn('CNNaffinity', poses[1])
        # Zero itself survives, because a CNN score may legitimately be zero.
        self.assertEqual(poses[1]['CNNscore'], 0.)

    def test_pdbqt_remarks_are_read_model_by_model(self):
        poses = pose_metrics(FIXTURES/'poses.pdbqt')
        self.assertEqual(len(poses), 2)
        self.assertEqual(poses[0]['CNNscore'], 0.774653)
        self.assertEqual(poses[0]['minimizedAffinity'], -7.33142)
        self.assertNotIn('CNNaffinity', poses[1])

    def test_text_is_accepted_beside_a_path(self):
        self.assertEqual(pose_metrics((FIXTURES/'poses.sdf').read_text()),
                         pose_metrics(FIXTURES/'poses.sdf'))

    def test_an_unreadable_value_is_refused(self):
        with self.assertRaisesRegex(ValueError, 'ilegível'):
            pose_metrics('> <CNNscore>\nmuito bom\n\n$$$$\n')

    def test_a_file_with_no_poses_reads_as_no_poses(self):
        self.assertEqual(pose_metrics('$$$$\n'), [])


class CommandTests(unittest.TestCase):
    def test_scoring_leaves_the_pose_where_it_was_and_asks_for_no_gpu(self):
        """Rescoring must not move the pose, and must not need a card.

        `--score_only` is what makes the evaluation a rescoring rather than a
        new docking, and `--no_gpu` is there by default because the absence of
        a GPU is a configuration, not a failure.
        """
        command = score_command('/opt/gnina', 'receptor.pdbqt', 'pose.sdf')
        self.assertIn('--score_only', command)
        self.assertIn('--no_gpu', command)
        self.assertEqual(command[command.index('--cnn_scoring')+1], 'rescore')
        self.assertEqual(command[command.index('--receptor')+1], 'receptor.pdbqt')

    def test_a_gpu_is_used_only_when_it_is_asked_for(self):
        command = score_command('/opt/gnina', 'r.pdbqt', 'l.sdf', use_gpu=True, cpu_count=4)
        self.assertNotIn('--no_gpu', command)
        self.assertEqual(command[command.index('--cpu')+1], '4')

    def test_an_unknown_scoring_strategy_is_refused(self):
        self.assertIn('rescore', CNN_SCORING_VALUES)
        with self.assertRaisesRegex(ValueError, 'estratégia de escore'):
            score_command('/opt/gnina', 'r.pdbqt', 'l.sdf', cnn_scoring='best')


class CorrelatedMetricTests(unittest.TestCase):
    def test_the_declared_direction_is_the_one_each_metric_reads_in(self):
        """A CNN score reads upward; an empirical affinity reads downward."""
        self.assertEqual(METRICS['CNNscore']['direction'], DESCENDING)
        self.assertEqual(METRICS['CNNaffinity']['direction'], DESCENDING)
        self.assertEqual(METRICS['minimizedAffinity']['direction'], ASCENDING)

    def test_two_metrics_of_one_engine_are_refused_until_someone_says_so(self):
        """One engine is one source of evidence unless a person decides otherwise.

        The three metrics come from the same model evaluated once. Averaged as
        independent sources they would let that one model outvote the engines
        beside it, which is overrepresentation and not consensus.
        """
        self.assertEqual(sorted(CORRELATED), sorted(METRICS))
        single = metric_sources(['CNNaffinity'])
        self.assertEqual(single, [{'name': 'gnina', 'metric': 'CNNaffinity', 'direction': DESCENDING}])
        with self.assertRaisesRegex(ValueError, 'correlacionadas'):
            metric_sources(['CNNscore', 'CNNaffinity'])
        declared = metric_sources(['CNNscore', 'minimizedAffinity'], allow_correlated=True)
        self.assertEqual([source['name'] for source in declared], ['gnina_CNNscore', 'gnina_minimizedAffinity'])

    def test_an_unknown_or_empty_selection_is_refused(self):
        with self.assertRaisesRegex(ValueError, 'métrica desconhecida'):
            metric_sources(['CNNfeeling'])
        with self.assertRaisesRegex(ValueError, 'nenhuma métrica'):
            metric_sources([])


class ExecutionTests(unittest.TestCase):
    """Failures become the errors the rest of the pipeline already knows."""

    def test_a_missing_executable_raises_the_projects_tool_error(self):
        with self.assertRaises(ScientificToolError) as raised:
            run_capturing(['/nao/existe/gnina', '--version'])
        self.assertEqual(raised.exception.error_code, 'TOOL_NOT_FOUND')

    def test_a_non_zero_exit_carries_the_output_that_explains_it(self):
        with self.assertRaises(ScientificToolError) as raised:
            run_capturing(['/bin/sh', '-c', 'echo erro de verdade >&2; exit 3'])
        self.assertEqual(raised.exception.error_code, 'TOOL_EXIT_FAILED')
        self.assertIn('erro de verdade', str(raised.exception))

    def test_a_run_that_does_not_end_is_stopped_and_labelled(self):
        with self.assertRaises(subprocess.TimeoutExpired) as raised:
            run_capturing(['/bin/sleep', '5'], timeout=.3)
        self.assertEqual(raised.exception.error_code, 'TOOL_TIMEOUT')

    def test_the_standard_output_is_what_comes_back(self):
        self.assertEqual(run_capturing(['/bin/echo', 'Affinity: -1.00000 (kcal/mol)']).strip(),
                         'Affinity: -1.00000 (kcal/mol)')


class DiscoveryTests(unittest.TestCase):
    def test_an_absent_engine_is_absent_and_not_an_error(self):
        with no_engine_anywhere():
            self.assertIsNone(gnina_executable(worker_python='/nonexistent/python'))

    def test_a_configured_path_that_does_not_run_is_not_replaced_by_another(self):
        """Somebody named that engine; running a different one would be a lie."""
        self.assertIsNone(gnina_executable('/nao/existe/gnina'))

    def test_a_configured_file_or_folder_is_accepted(self):
        import os
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            executable = Path(directory)/'gnina'
            executable.write_text('#!/bin/sh\necho gnina v1.3\n')
            os.chmod(executable, 0o755)
            self.assertTrue(runnable(executable))
            self.assertEqual(gnina_executable(str(executable)), executable.resolve())
            self.assertEqual(gnina_executable(directory), executable.resolve())

    def test_the_report_names_the_right_variable_for_this_engine(self):
        """Not DOCK6's: those messages name --dock6-path and BIOMOL_DOCK6_ROOT."""
        self.assertEqual(gnina_source('/opt/gnina'), 'gnina.source.configured')
        self.assertEqual(gnina_source(), 'gnina.source.detected')
        from biomolexplorer.i18n import runtime_catalog
        for language in ('pt', 'en'):
            catalog = runtime_catalog(language)
            for key in ('gnina.source.configured', 'gnina.source.environment', 'gnina.source.detected',
                        'gnina.absent', 'gnina.version', 'gnina.unknown', 'gnina.configured.missing',
                        'hint.gnina'):
                self.assertIn('check.'+key, catalog, language+' '+key)


class EnvironmentCheckTests(unittest.TestCase):
    def test_the_check_reports_the_engine_without_blocking_anything(self):
        """An optional engine may never make a ready machine look unready."""
        from biomolexplorer.environment_check import ERROR, INFO, WARN, check_gnina, readiness
        with no_engine_anywhere():
            absent = check_gnina()
        self.assertTrue(all(check.group == 'optional' for check in absent))
        self.assertTrue(all(check.status != ERROR for check in absent))
        self.assertEqual(readiness(list(absent)), {'core': True, 'prep': True, 'dock6': True, 'amber': True})
        configured = check_gnina('/nao/existe/gnina')
        self.assertEqual([check.status for check in configured], [WARN])
        self.assertEqual([check.key for check in configured], ['gnina.configured.missing'])
        self.assertEqual([check.status for check in absent], [INFO])

    def test_the_rendered_report_speaks_the_chosen_language(self):
        from biomolexplorer.environment_check import check_gnina, render
        with no_engine_anywhere():
            checks = list(check_gnina())
        for language, expected in (('en', 'GNINA not found'), ('pt', 'GNINA não encontrado')):
            self.assertIn(expected, render(checks, None, None, language))


if __name__ == '__main__':
    unittest.main()
