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
from biomolexplorer.gnina_engine import (CNN_SCORING_VALUES, CORRELATED, METRICS, answered_poses,
                                         extract_model, extract_record, metric_sources, model_count,
                                         pose_metrics, readable_ligand, record_count, run_capturing,
                                         score_command, score_metrics)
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


#: Two conformations of one compound, as Vina writes them.  The real file that
#: exposed this had ten; two is enough to tell the first from the rest.
PUBLISHED = ('MODEL 1\n'
             'REMARK VINA RESULT:    -8.839      0.000      0.000\n'
             'ROOT\n'
             'ATOM      1  C1  LIG A   1       1.000   2.000   3.000  1.00  0.00    +0.000 C\n'
             'ENDROOT\n'
             'TORSDOF 3\n'
             'ENDMDL\n'
             'MODEL 2\n'
             'REMARK VINA RESULT:    -8.155      1.203      3.410\n'
             'ROOT\n'
             'ATOM      1  C1  LIG A   1       4.000   5.000   6.000  1.00  0.00    +0.000 C\n'
             'ENDROOT\n'
             'TORSDOF 3\n'
             'ENDMDL\n')


class PublishedPoseTests(unittest.TestCase):
    """Reading one conformation out of a file that holds many.

    GNINA reads a single conformation per ligand file and answers a MODEL tag
    with "Unknown or inappropriate tag", so a pose as Vina publishes it cannot
    reach the engine unchanged.  What may not change is the geometry: these
    tests watch the atoms, not just the tags.
    """

    def test_the_conformations_are_counted(self):
        self.assertEqual(model_count(PUBLISHED), 2)
        self.assertEqual(model_count('ATOM      1  C1  LIG A   1\n'), 0)

    def test_the_first_conformation_is_the_one_read_by_default(self):
        extracted = extract_model(PUBLISHED)
        self.assertIn('1.000   2.000   3.000', extracted)
        self.assertNotIn('4.000   5.000   6.000', extracted)
        self.assertIn('-8.839', extracted)

    def test_a_later_conformation_can_be_named(self):
        extracted = extract_model(PUBLISHED, 2)
        self.assertIn('4.000   5.000   6.000', extracted)
        self.assertNotIn('1.000   2.000   3.000', extracted)

    def test_the_wrapper_goes_and_everything_else_stays(self):
        extracted = extract_model(PUBLISHED)
        self.assertNotIn('MODEL', extracted)
        self.assertNotIn('ENDMDL', extracted)
        for kept in ('ROOT', 'ENDROOT', 'TORSDOF 3', 'REMARK VINA RESULT'):
            self.assertIn(kept, extracted)

    def test_the_atom_lines_are_copied_character_for_character(self):
        # Rescoring reports a pose where it already is.  A reformatted column,
        # a rounded coordinate or a dropped charge would all be a moved pose
        # reported as an original one.
        original = [line for line in PUBLISHED.splitlines() if line.startswith('ATOM')][0]
        self.assertIn(original, extract_model(PUBLISHED).splitlines())

    def test_a_conformation_the_file_does_not_have_is_refused_with_both_numbers(self):
        with self.assertRaises(ValueError) as refusal:
            extract_model(PUBLISHED, 7)
        self.assertIn('7', str(refusal.exception))
        self.assertIn('2', str(refusal.exception))

    def test_a_wrapped_file_is_rewritten_and_an_unwrapped_one_is_not(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            staging = base/'staging'; staging.mkdir()
            wrapped = base/'pose.pdbqt'; wrapped.write_text(PUBLISHED)
            handed = readable_ligand(wrapped, 1, staging)
            self.assertEqual(handed.parent, staging)
            self.assertNotEqual(handed, wrapped)
            self.assertNotIn('MODEL', handed.read_text())
            self.assertEqual(wrapped.read_text(), PUBLISHED)

            plain = base/'plain.pdbqt'; plain.write_text('ATOM      1  C1  LIG A   1\n')
            self.assertEqual(readable_ligand(plain, 1, base), plain)

    def test_a_format_gnina_reads_whole_is_left_alone(self):
        # DOCK6 publishes mol2, one pose per file, and GNINA reads it as it is.
        with tempfile.TemporaryDirectory() as folder:
            pose = Path(folder)/'pose.mol2'
            pose.write_text('@<TRIPOS>MOLECULE\nLIG\n')
            self.assertEqual(readable_ligand(pose, 1, folder), pose)


#: Three poses of one compound in an SD file, as GNINA's own docking publishes
#: them.  The coordinate on each record's first atom names the record.
DOCKED = ''.join('LIG-%d\n  generated\n\n  1  0  0  0  0  0 V2000\n'
                 '    %d.0000    0.0000    0.0000 C   0  0\nM  END\n'
                 '> <minimizedAffinity>\n-%d.5\n\n$$$$\n' % (index, index, index)
                 for index in (1, 2, 3))


class DockedRecordTests(unittest.TestCase):
    """Reading one record out of an SD file that holds several.

    This is the quieter half of the same defect.  A wrapped PDBQT makes GNINA
    fail loudly; a multi-record SD file makes it succeed three times, and a
    caller with one row to fill reads the first block and publishes it.  The
    numbers are real, they just belong to a pose nobody asked about.
    """

    def test_the_records_are_counted(self):
        self.assertEqual(record_count(DOCKED), 3)
        self.assertEqual(record_count('LIG\nM  END\n'), 0)

    def test_each_record_can_be_named_and_comes_back_whole(self):
        for index in (1, 2, 3):
            extracted = extract_record(DOCKED, index)
            self.assertEqual(record_count(extracted), 1)
            self.assertIn('LIG-%d' % index, extracted)
            self.assertIn('    %d.0000    0.0000' % index, extracted)
            for other in {1, 2, 3}-{index}:
                self.assertNotIn('LIG-%d' % other, extracted)

    def test_a_record_the_file_does_not_have_is_refused_with_both_numbers(self):
        with self.assertRaises(ValueError) as refusal:
            extract_record(DOCKED, 9)
        self.assertIn('9', str(refusal.exception))
        self.assertIn('3', str(refusal.exception))

    def test_a_multi_record_file_is_cut_down_and_a_single_one_is_not(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            many = base/'docked.sdf'; many.write_text(DOCKED)
            handed = readable_ligand(many, 2, base)
            self.assertNotEqual(handed, many)
            self.assertIn('LIG-2', handed.read_text())
            self.assertEqual(many.read_text(), DOCKED)

            one = base/'single.sdf'; one.write_text(extract_record(DOCKED, 1))
            self.assertEqual(readable_ligand(one, 1, base), one)

    def test_an_answer_about_several_poses_is_refused_and_not_read(self):
        # The last defence: whatever the file looked like, if the engine came
        # back describing five poses then four of them were not the question,
        # and there is no column on a row to say which one the number is from.
        from biomolexplorer.gnina_engine import score_pose
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            engine = base/'gnina'
            engine.write_text('#!/bin/sh\nfor i in 1 2 3; do\n'
                              '  echo "Affinity: -6.0$i (kcal/mol)"\n  echo "CNNscore: 0.40$i "\n'
                              '  echo "CNNaffinity: 5.5$i"\ndone\n')
            engine.chmod(0o755)
            pose = base/'pose.mol2'; pose.write_text('@<TRIPOS>MOLECULE\nLIG\n')
            receptor = base/'r.pdb'; receptor.write_text('ATOM\n')
            with self.assertRaises(ValueError) as refusal:
                score_pose(str(engine), str(receptor), str(pose))
            self.assertIn('3', str(refusal.exception))
            self.assertIn('pose.mol2', str(refusal.exception))

    def test_an_answer_about_several_poses_is_counted_from_the_output(self):
        # GNINA prints one Affinity line per pose it was handed, so the count
        # comes from what the engine did, not from what the caller believes.
        one = 'Affinity: -6.04914 (kcal/mol)\nCNNscore: 0.40865 \nCNNaffinity: 5.51710\n'
        self.assertEqual(answered_poses(one), 1)
        self.assertEqual(answered_poses(one*5), 5)
        self.assertEqual(answered_poses(''), 0)


if __name__ == '__main__':
    unittest.main()
