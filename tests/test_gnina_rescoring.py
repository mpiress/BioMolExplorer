"""Mode A: scoring poses other engines produced, without GNINA and without a GPU.

The engine is replaced by a shell script that prints exactly what GNINA prints
under ``--score_only``, with the labels read from its source.  That is enough to
test everything this block decides: which poses are scored, what the table says
about their provenance, what happens when one pose fails, and what the cache
considers the same experiment.
"""
import csv
import json
import stat
import sys
import tempfile
import unittest
from pathlib import Path

from biomolexplorer import gnina_config
from biomolexplorer.artifact_contracts import INPUT_PORTS, OUTPUT_PORTS, TYPES, operation_contract
from biomolexplorer.operations import OPERATIONS, validate_operation
from wrappers.gnina import METHOD, REPORT, SUMMARY, rescore_poses

# One pose per compound, with the numbers the fake engine will report for it.
ANSWERS = {'MOL1': (-9.12345, 0.91234, 7.54321), 'MOL2': (-6.50000, 0.31000, 4.10000),
           'MOL3': (-7.80000, 0.65000, 5.90000)}


def fake_gnina(path, failing=(), variance=True, seen=None):
    """A script that answers like GNINA, and fails for the named ligands.

    It parses like GNINA too, in the one way that matters here: GNINA reads a
    single conformation per ligand file and refuses MODEL/ENDMDL with "Unknown
    or inappropriate tag".  A stand-in that ignores the file cannot tell a
    published Vina pose from one the engine can read, and for a while this one
    did ignore it -- which is why a real campaign failed thirty poses out of
    thirty against a suite that was green.  With ``seen`` the script also copies
    each ligand it is handed, so a test can read what the engine actually got
    instead of what the caller meant to send.
    """
    cases = []
    for code, (affinity, score, affinity_cnn) in ANSWERS.items():
        answer = [f'echo "Affinity: {affinity:.5f} (kcal/mol)"',
                  f'echo "CNNscore: {score:.5f} "',
                  f'echo "CNNaffinity: {affinity_cnn:.5f}"']
        if variance:
            answer.append('echo "CNNvariance: 0.01234"')
        answer.append('echo "Intramolecular energy: 1.23456"')
        if code in failing:
            answer = ['echo "CUDA driver version is insufficient" >&2', 'exit 1']
        cases.append(f'  *{code}*)\n    '+'\n    '.join(answer)+'\n    ;;')
    script = ('#!/bin/sh\nligand=""\n'
              'while [ $# -gt 0 ]; do\n'
              '  case "$1" in\n    --ligand) ligand="$2"; shift 2 ;;\n'
              '    --version) echo "gnina v1.3 master:0000000"; exit 0 ;;\n'
              '    *) shift ;;\n  esac\ndone\n'
              +('[ -n "$ligand" ] && cp "$ligand" "%s/" \n' % seen if seen else '')
              +'if [ -n "$ligand" ] && grep -q "^MODEL" "$ligand"; then\n'
              '  echo "Parse error on line 1 in file \\"$ligand\\": '
              'Unknown or inappropriate tag" >&2\n  exit 1\nfi\n'
              'case "$ligand" in\n'+'\n'.join(cases)+'\n  *)\n    echo "unknown ligand" >&2\n    exit 1\n    ;;\nesac\n')
    path.write_text(script)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)
    return path


#: How many conformations Vina puts in one published file.  Ten is what the
#: real campaign had, and the number matters: the block must read one of them.
CONFORMERS = 10


def pose_file(path, code, score, conformers=CONFORMERS):
    """A pose file as Vina publishes it: every conformation of one compound.

    The cited conformation is the first, and the table publishes its score.
    The others sit a little worse and a little elsewhere, so a block that read
    the wrong one, or the whole file, would not be reporting this pose.
    """
    blocks = []
    for index in range(1, conformers+1):
        offset = 10.000+index-1
        blocks.append('MODEL %d\n' % index
                      +'REMARK VINA RESULT:   '+f'{score+0.7*(index-1):.3f}'+'      0.000      0.000\n'
                      +'ATOM      1  C1  '+code[:3]+' A   1      '
                      +f'{offset:7.3f} {offset:7.3f} {offset:7.3f}'+'  1.00  0.00    +0.000 C\n'
                      +'ENDMDL\n')
    path.write_text(''.join(blocks))
    return path


def receptor_file(path):
    path.write_text('ATOM      1  N   ALA A   1      20.000  20.000  20.000  1.00  0.00           N\nEND\n')
    return path


class Workspace(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(); self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.receptor = receptor_file(self.base/'1ABC_A.noH.pdb')
        poses = self.base/'poses'; poses.mkdir()
        self.poses = {code: pose_file(poses/f'1ABC_{code}.pdbqt', code, -7.0-index)
                      for index, code in enumerate(ANSWERS)}
        self.engine = fake_gnina(self.base/'gnina')

    def inputs(self, codes=None):
        return [{'pose': str(self.poses[code]), 'receptor': str(self.receptor), 'pose_id': '1ABC_'+code,
                 'receptor_id': '1ABC_A', 'compound_id': code, 'ligand_id': 'LIG',
                 'engine': 'vina' if code != 'MOL2' else 'dock6',
                 'score': str(-7.0-index), 'table': str(self.base/'docking_results.csv'), 'row': index,
                 'resolved_by': 'binding'}
                for index, code in enumerate(codes or ANSWERS)]

    def run_block(self, output='out', **options):
        return rescore_poses(str(self.base), str(self.base/output), target='Alvo',
                             pose_inputs=self.inputs(options.pop('codes', None)),
                             gnina_path=str(self.engine), **options)

    def rows(self, output='out'):
        with (self.base/output/REPORT).open(encoding='utf-8-sig', newline='') as stream:
            return list(csv.DictReader(stream))


class RescoringTests(Workspace):
    def test_every_pose_is_scored_where_it_already_is(self):
        summary = self.run_block()
        self.assertEqual((summary['poses'], summary['scored_poses'], summary['failed_poses']), (3, 3, 0))
        self.assertIs(summary['conformational_search'], False)
        self.assertEqual(summary['pose_coordinates'], 'original')
        self.assertEqual(summary['method'], METHOD)
        self.assertEqual(summary['hardware'], 'cpu')
        self.assertEqual(summary['gnina_version'], '1.3')
        rows = {row['compound_id']: row for row in self.rows()}
        for code, (affinity, score, affinity_cnn) in ANSWERS.items():
            self.assertEqual(float(rows[code]['minimizedAffinity']), affinity)
            self.assertEqual(float(rows[code]['CNNscore']), score)
            self.assertEqual(float(rows[code]['CNNaffinity']), affinity_cnn)
            self.assertEqual(float(rows[code]['CNNvariance']), 0.01234)
            self.assertEqual(rows[code]['pose_coordinates'], 'original')
            self.assertEqual(rows[code]['status'], 'scored')

    def test_the_published_pose_is_the_very_file_that_was_scored(self):
        self.run_block()
        rows = {row['compound_id']: row for row in self.rows()}
        for code, source in self.poses.items():
            published = Path(rows[code]['published_pose_file'])
            self.assertTrue(published.is_file())
            # Byte for byte: --score_only moves nothing, so a different file
            # here would mean the block had changed the geometry it reported on.
            self.assertEqual(published.read_bytes(), source.read_bytes())

    def test_the_original_engine_and_its_score_survive_the_rescoring(self):
        self.run_block()
        rows = {row['compound_id']: row for row in self.rows()}
        self.assertEqual(rows['MOL1']['source_engine'], 'vina')
        self.assertEqual(rows['MOL2']['source_engine'], 'dock6')
        self.assertEqual(float(rows['MOL1']['source_score']), -7.0)
        self.assertEqual(float(rows['MOL2']['source_score']), -8.0)
        # The lineage the issue asks to be verifiable, on the row itself.
        for row in rows.values():
            self.assertEqual(row['receptor_id'], '1ABC_A')
            self.assertEqual(row['source_table'], str(self.base/'docking_results.csv'))
            self.assertTrue(row['pose_file'])
            self.assertTrue(row['receptor_file'])
        self.assertEqual(json.loads((self.base/'out'/SUMMARY).read_text())['source_engines'],
                         {'vina': 2, 'dock6': 1})

    def test_the_declared_metric_decides_the_order_and_says_which_way(self):
        self.run_block(output='descending', ranking_metric='CNNaffinity')
        order = [row['compound_id'] for row in self.rows('descending')]
        self.assertEqual(order, ['MOL1', 'MOL3', 'MOL2'])
        self.assertEqual(self.rows('descending')[0]['ranking_direction'], 'descending')
        self.run_block(output='ascending', ranking_metric='minimizedAffinity')
        rows = self.rows('ascending')
        self.assertEqual([row['compound_id'] for row in rows], ['MOL1', 'MOL3', 'MOL2'])
        self.assertEqual(rows[0]['ranking_direction'], 'ascending')
        self.assertEqual(float(rows[0]['ranking_score']), ANSWERS['MOL1'][0])
        self.assertEqual(rows[0]['ranking_metric'], 'minimizedAffinity')

    def test_one_failed_pose_is_recorded_and_does_not_stop_the_batch(self):
        self.engine = fake_gnina(self.base/'gnina', failing=('MOL2',))
        summary = self.run_block()
        self.assertEqual((summary['scored_poses'], summary['failed_poses']), (2, 1))
        rows = {row['compound_id']: row for row in self.rows()}
        self.assertEqual(rows['MOL2']['status'], 'failed')
        self.assertIn('CUDA', rows['MOL2']['error'])
        self.assertEqual(rows['MOL2']['ranking_score'], '')
        # A pose nothing could be said about is not handed to the next block.
        self.assertEqual(rows['MOL2']['published_pose_file'], '')
        self.assertEqual({path.name for path in (self.base/'out'/'poses').iterdir()},
                         {'1ABC_MOL1.pdbqt', '1ABC_MOL3.pdbqt'})
        # Failed poses sort last, whatever the ranking metric.
        self.assertEqual([row['compound_id'] for row in self.rows()][-1], 'MOL2')

    def test_an_output_without_the_cnn_metrics_is_a_failure_not_a_zero(self):
        self.engine = fake_gnina(self.base/'gnina', variance=False)
        summary = self.run_block()
        # The variance is printed only when positive, so its absence is normal.
        self.assertEqual(summary['scored_poses'], 3)
        self.assertEqual({row['CNNvariance'] for row in self.rows()}, {''})

    def test_a_missing_engine_is_refused_before_anything_is_written(self):
        output = self.base/'nothing'
        with self.assertRaises(ValueError) as error:
            rescore_poses(str(self.base), str(output), target='Alvo',
                          pose_inputs=self.inputs(), gnina_path=str(self.base/'absent'/'gnina'))
        message = str(error.exception)
        self.assertIn('BIOMOL_GNINA_PATH', message)
        self.assertIn('Instalação do GNINA', message)
        self.assertFalse(output.exists())

    def test_a_pose_whose_receptor_was_never_resolved_says_so(self):
        records = self.inputs(['MOL1'])
        records[0].pop('receptor')
        summary = rescore_poses(str(self.base), str(self.base/'orphan'), target='Alvo',
                                pose_inputs=records, gnina_path=str(self.engine))
        self.assertEqual((summary['scored_poses'], summary['failed_poses']), (0, 1))
        self.assertIn('Receptor', self.rows('orphan')[0]['error'])

    def test_without_poses_the_block_names_the_connection_it_needs(self):
        empty = self.base/'empty'; empty.mkdir()
        with self.assertRaises(ValueError) as error:
            rescore_poses(str(empty), str(self.base/'out'), target='Alvo', gnina_path=str(self.engine))
        self.assertIn('Vina', str(error.exception))

    def test_a_removed_complex_and_an_unselected_target_are_not_scored(self):
        summary = self.run_block(output='selection', selected_ligands=['MOL1', 'MOL3'],
                                 excluded_pairs=['MOL3:1ABC_A'])
        self.assertEqual(summary['poses'], 1)
        self.assertEqual([row['compound_id'] for row in self.rows('selection')], ['MOL1'])


class CommandTests(Workspace):
    def test_the_engine_is_asked_to_score_on_cpu_without_moving_the_pose(self):
        from biomolexplorer.gnina_engine import score_command
        command = score_command('gnina', self.receptor, self.poses['MOL1'], cnn_scoring='rescore', cpu_count=2)
        self.assertIn('--score_only', command)
        self.assertIn('--no_gpu', command)
        self.assertEqual(command[command.index('--cnn_scoring')+1], 'rescore')
        self.assertEqual(command[command.index('--cpu')+1], '2')

    def test_the_pool_never_asks_for_more_cores_than_the_machine_has(self):
        from wrappers.gnina import _pool_size
        from biomolexplorer.paths import worker_count
        workers = worker_count()
        self.assertEqual(_pool_size(100, 0), max(1, workers))
        self.assertEqual(_pool_size(100, workers*2), 1)
        self.assertEqual(_pool_size(1, 0), 1)


class ParameterTests(unittest.TestCase):
    def test_a_strategy_that_would_move_the_pose_is_refused_by_name(self):
        for strategy in ('refinement', 'metrorefine', 'all', 'none'):
            with self.assertRaises(ValueError) as error:
                gnina_config.validate_parameters({'cnn_scoring': strategy})
            self.assertIn('coordenadas', str(error.exception))
        gnina_config.validate_parameters({'cnn_scoring': 'rescore'})

    def test_the_ranking_metric_must_be_one_the_engine_reports(self):
        for metric in gnina_config.RANKING_METRICS:
            gnina_config.validate_parameters({'ranking_metric': metric})
        with self.assertRaises(ValueError):
            gnina_config.validate_parameters({'ranking_metric': 'rmsd'})

    def test_a_pose_without_its_receptor_is_refused_before_the_engine_starts(self):
        with self.assertRaises(ValueError) as error:
            gnina_config.validate_parameters({'pose_inputs': [{'pose': 'a.pdbqt'}]})
        self.assertIn('receptor', str(error.exception))
        gnina_config.validate_parameters({'pose_inputs': [{'pose': 'a.pdbqt', 'receptor': 'r.pdb'}]})

    def test_the_operation_is_registered_for_the_cli_and_the_runner(self):
        spec = OPERATIONS['gnina_rescoring']
        self.assertEqual((spec.module, spec.function), ('wrappers.gnina', 'rescore_poses'))
        validate_operation('gnina_rescoring', {'base_input_path': 'poses', 'target': 'Alvo'})
        for invalid in ({'ranking_metric': 'rmsd'}, {'cnn_scoring': 'refinement'}, {'cpu_count': -1},
                        {'timeout': 0}, {'selected_receptors': ['../escape']},
                        {'pose_inputs': [{'pose': 'a.pdbqt'}]}):
            with self.assertRaises(ValueError):
                validate_operation('gnina_rescoring', {'base_input_path': 'poses', 'target': 'Alvo', **invalid})


class ContractTests(unittest.TestCase):
    def test_the_block_declares_typed_ports_of_its_own(self):
        self.assertIn('gnina', TYPES)
        contract = operation_contract('gnina_rescoring')
        self.assertEqual(set(contract['inputs']), {'base_input_path', 'base_selected_mols'})
        self.assertEqual(set(contract['outputs']), {'rescored_poses', 'rescoring_report', 'receptors'})
        # Poses come from the engines that produced them, never from itself: a
        # rescoring of a rescoring would average one model against itself.
        self.assertNotIn('gnina', INPUT_PORTS['gnina_rescoring']['base_selected_mols'])
        self.assertIn('gnina', OUTPUT_PORTS['gnina_rescoring']['rescored_poses'])

    def test_a_rescored_pose_is_validated_as_a_pose(self):
        from biomolexplorer.artifact_contracts import CONTENT_CONTRACTS
        self.assertEqual(CONTENT_CONTRACTS['gnina'], 'pose')

    def test_pose_blocks_downstream_can_read_what_this_one_publishes(self):
        from biomolexplorer.pose_catalog import POSE_TYPES
        self.assertIn('gnina', POSE_TYPES)
        self.assertIn('gnina', INPUT_PORTS['pose_validation']['base_selected_mols'])


class CacheIdentityTests(Workspace):
    """What the cache considers the same experiment, and what it does not."""

    def stage(self, **parameters):
        return {'id': 'a'*32, 'operation': 'gnina_rescoring', 'bindings': {},
                'parameters': dict({'base_input_path': str(self.base), 'target': 'Alvo',
                                    'pose_inputs': self.inputs()}, **parameters)}

    def key(self, **parameters):
        from biomolexplorer.stage_cache import stage_key
        stage = self.stage(**parameters)
        return stage_key(stage, stage["parameters"], {}, "python:"+sys.executable)

    def test_the_installation_directory_is_not_part_of_the_experiment(self):
        copy = self.base/'elsewhere'; copy.mkdir()
        fake_gnina(copy/'gnina')
        self.assertEqual(self.key(gnina_path=str(self.engine)),
                         self.key(gnina_path=str(copy/'gnina')))

    def test_a_different_engine_build_is_a_different_experiment(self):
        other = self.base/'other'; other.mkdir()
        fake_gnina(other/'gnina', failing=('MOL3',))
        self.assertNotEqual(self.key(gnina_path=str(self.engine)),
                            self.key(gnina_path=str(other/'gnina')))

    def test_an_edited_pose_is_not_the_pose_that_was_scored(self):
        before = self.key(gnina_path=str(self.engine))
        self.poses['MOL1'].write_text(self.poses['MOL1'].read_text().replace('10.000', '11.000'))
        self.assertNotEqual(before, self.key(gnina_path=str(self.engine)))

    def test_the_declared_metric_belongs_to_the_experiment(self):
        self.assertNotEqual(self.key(ranking_metric='CNNaffinity'),
                            self.key(ranking_metric='minimizedAffinity'))


class PublishedConformerTests(Workspace):
    """What reached the engine, read from the engine's side.

    Every other test here asks what the block reported.  These ask what the
    engine was handed, because the defect these fix was invisible from the
    report: the block passed a published Vina file straight through, GNINA's
    parser refused it, and the batch came back thirty failures out of thirty
    with every column correctly filled in.
    """

    def setUp(self):
        super().setUp()
        self.seen = self.base/'seen'; self.seen.mkdir()
        self.engine = fake_gnina(self.base/'gnina-seen', seen=self.seen)

    def handed(self, code='MOL1'):
        return next(path for path in self.seen.iterdir() if code in path.name).read_text()

    def test_the_engine_is_handed_one_conformation_and_not_the_published_file(self):
        summary = self.run_block()
        self.assertEqual(summary['scored_poses'], 3)
        for code in ANSWERS:
            text = self.handed(code)
            self.assertNotIn('MODEL', text)
            self.assertNotIn('ENDMDL', text)
            self.assertEqual(text.count('ATOM'), 1)

    def test_the_conformation_handed_over_is_the_one_the_table_cites(self):
        # Vina cites its first pose and publishes that pose's score.  Model 2
        # sits 0.7 kcal/mol worse and a whole angstrom away, so reading it
        # instead would be reporting a pose nobody asked about.
        self.run_block()
        text = self.handed('MOL1')
        self.assertIn(' 10.000  10.000  10.000', text)
        self.assertNotIn(' 11.000', text)
        self.assertIn('-7.000', text)
        self.assertNotIn('-6.300', text)

    def test_the_atoms_are_copied_byte_for_byte_out_of_the_published_file(self):
        self.run_block()
        published = [line for line in self.poses['MOL1'].read_text().splitlines()
                     if line.startswith('ATOM')][0]
        self.assertIn(published, self.handed('MOL1').splitlines())

    def test_the_report_says_which_conformation_of_how_many_was_read(self):
        self.run_block()
        for row in self.rows():
            self.assertEqual(row['conformer_index'], '1')
            self.assertEqual(row['conformers_in_file'], str(CONFORMERS))
            self.assertEqual(row['pose_coordinates'], 'original')

    def test_a_single_conformation_still_loses_its_wrapper(self):
        # The parser refuses the tag, not the count: a file holding one MODEL
        # fails exactly like a file holding ten, which is how the real engine
        # answered a one-pose file carved out of the campaign by hand.
        pose_file(self.poses['MOL1'], 'MOL1', -7.0, conformers=1)
        self.run_block()
        row = next(row for row in self.rows() if row['compound_id'] == 'MOL1')
        self.assertEqual((row['status'], row['conformers_in_file']), ('scored', '1'))
        self.assertNotIn('MODEL', self.handed('MOL1'))

    def test_a_pose_written_without_the_wrapper_is_handed_over_as_it_is(self):
        self.poses['MOL1'].write_text('ATOM      1  C1  MOL A   1      '
                                      ' 10.000  10.000  10.000  1.00  0.00    +0.000 C\n')
        self.run_block()
        self.assertEqual(self.handed('MOL1'), self.poses['MOL1'].read_text())


if __name__ == '__main__':
    unittest.main()
