"""Mode B: docking with GNINA, without GNINA installed and without a GPU.

The engine is replaced by a shell script that writes the pose file GNINA writes:
an SDF whose data fields carry ``minimizedAffinity``, ``CNNscore`` and
``CNNaffinity``, with the tag names read from ``gninasrc/lib/result_info.cpp``.
Two binding modes per run, deliberately disagreeing about which is best, so the
tests can tell whether the block ranks by the metric it was told to rank by.

Ligand preparation is replaced as well: what it produces is Chimera's business
and is already tested where it lives. Everything else here is real, including
the prepared receptor bundle, the binding centre read from ``centers.csv``, the
accounting of unprocessed pairs and the published table.
"""
import csv
import json
import stat
import sys
import tempfile
import unittest
from pathlib import Path

from biomolexplorer import docking_data, gnina_docking_config
from biomolexplorer.artifact_contracts import INPUT_PORTS, OUTPUT_PORTS, TYPES, operation_contract
from biomolexplorer.consensus_model import ASCENDING, DESCENDING
from biomolexplorer.gnina_engine import SORT_ORDERS, dock_command
from biomolexplorer.operations import OPERATIONS, validate_operation
from wrappers.gnina_docking import ENGINE, METHOD, SUMMARY, perform_docking_gnina

# Two modes, each with its own metrics. Mode 1 wins on minimizedAffinity (lower
# is better) and on CNNscore; mode 2 wins on CNNaffinity (higher is better).
MODES = ({'minimizedAffinity': -9.12345, 'CNNscore': 0.91234, 'CNNaffinity': 7.54321},
         {'minimizedAffinity': -6.00000, 'CNNscore': 0.50000, 'CNNaffinity': 8.90000})
COMPOUNDS = ('MOL1', 'MOL2')


def _sdf(code, modes):
    blocks = []
    for mode in modes:
        fields = ''.join(f'> <{name}>\n{value}\n\n' for name, value in mode.items())
        blocks.append(f'{code}\n     GNINA\n\n'
                      '  1  0  0  0  0  0  0  0  0  0999 V2000\n'
                      '   10.0000   10.0000   10.0000 C   0  0  0  0  0  0\n'
                      'M  END\n'+fields+'$$$$\n')
    return ''.join(blocks)


def fake_gnina(path, failing=(), log=None, modes=MODES):
    """A script that writes GNINA's pose file, and fails for the named ligands."""
    cases = []
    for code in COMPOUNDS:
        if code in failing:
            body = 'echo "CUDA driver version is insufficient" >&2\nexit 1\n'
        else:
            # The heredoc body and its terminator stay at column zero: an
            # indented terminator is not a terminator in /bin/sh.
            body = 'cat > "$out" <<\'SDF\'\n'+_sdf(code, modes).rstrip('\n')+'\nSDF\n'
        cases.append(f'  *{code}*)\n{body};;')
    script = ('#!/bin/sh\nligand=""\nout=""\n'
              + (f'printf "%s\\n" "$*" >> "{log}"\n' if log else '')
              + 'while [ $# -gt 0 ]; do\n'
                '  case "$1" in\n'
                '    --ligand) ligand="$2"; shift 2 ;;\n'
                '    --out) out="$2"; shift 2 ;;\n'
                '    --version) echo "gnina v1.3 master:0000000"; exit 0 ;;\n'
                '    *) shift ;;\n  esac\ndone\n'
                'case "$ligand" in\n'+'\n'.join(cases)
              + '\n  *)\n    echo "unknown ligand" >&2\n    exit 1\n    ;;\nesac\n')
    path.write_text(script)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)
    return path


class Workspace(unittest.TestCase):
    """A prepared receptor bundle and a compound table, both real."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory(); self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.structures = self.base/'structures'
        prepared = self.structures/'Alvo'/'Prepared'; prepared.mkdir(parents=True)
        (self.structures/'Alvo'/'pdb_codes.csv').write_text(
            'PDB_CODE,LIGAND,RESNUM,CHAIN\n1ABC,LIG,1,A\n')
        (prepared/'1ABC_A.dockprep.pdbqt').write_text(
            'ATOM      1  N   ALA A   1      20.000  20.000  20.000  1.00  0.00    -0.300 N\nEND\n')
        (prepared/'1ABC_LIG_1A.lig.pdb').write_text(
            'HETATM    1  C1  LIG A   1      21.000  21.000  21.000  1.00  0.00           C\nEND\n')
        (prepared/'centers.csv').write_text('1ABC_LIG_1A\n21.5\n22.5\n23.5\n')
        self.compounds = self.base/'compounds'; self.compounds.mkdir()
        (self.compounds/'molecules.csv').write_text(
            'molecule_chembl_id,canonical_smiles\n'+''.join(
                f'{code},C{"C"*index}O\n' for index, code in enumerate(COMPOUNDS, 1)))
        self.output = self.base/'out'
        self.engine = fake_gnina(self.base/'gnina')
        self.commands = self.base/'commands.log'
        # Preparation belongs to Chimera and is tested there; here it only has
        # to hand the engine the files Vina would get.
        self.addCleanup(setattr, docking_data, 'prepare_ligands', docking_data.prepare_ligands)
        docking_data.prepare_ligands = self._prepare

    def _prepare(self, dataset, destination, format, **kwargs):
        destination = Path(destination); destination.mkdir(parents=True, exist_ok=True)
        outputs = []
        for code in COMPOUNDS:
            path = destination/(code+'.lig.'+format)
            path.write_text('ROOT\nATOM      1  C1  LIG A   1      21.000  21.000  21.000  '
                            '1.00  0.00    +0.000 C\nENDROOT\nTORSDOF 0\n')
            outputs.append(path)
        (destination/'compounds.csv').write_text(Path(dataset).read_text())
        return outputs

    def dock(self, **parameters):
        options = dict(base_input_path=str(self.structures), target='Alvo',
                       base_output_path=str(self.output), base_selected_mols=str(self.compounds),
                       mol_filename='molecules', gnina_path=str(self.engine))
        options.update(parameters)
        return perform_docking_gnina(**options)

    def table(self):
        with (self.output/'docking_results.csv').open(encoding='utf-8-sig', newline='') as stream:
            return list(csv.DictReader(stream))

    def summary(self):
        return json.loads((self.output/SUMMARY).read_text())


class DockingTests(Workspace):
    def test_every_selected_pair_is_docked_and_reported_as_this_engine(self):
        details = self.dock()
        rows = self.table()
        self.assertEqual({row['molecule_chembl_id'] for row in rows}, set(COMPOUNDS))
        self.assertEqual({row['receptor_id'] for row in rows}, {'1ABC_A'})
        self.assertEqual({row['engine'] for row in rows}, {ENGINE})
        self.assertEqual(details['gnina_completed'], len(COMPOUNDS))
        self.assertEqual(details['docking_failures'], 0)

    def test_the_table_carries_the_identities_of_the_compounds_it_docked(self):
        self.dock()
        smiles = {row['molecule_chembl_id']: row['canonical_smiles'] for row in self.table()}
        self.assertEqual(smiles, {'MOL1': 'CCO', 'MOL2': 'CCCO'})

    def test_score_is_the_metric_the_row_says_it_ranked_by(self):
        self.dock(ranking_metric='CNNaffinity')
        for row in self.table():
            self.assertEqual(row['ranking_metric'], 'CNNaffinity')
            self.assertEqual(row['ranking_direction'], DESCENDING)
            self.assertEqual(float(row['score']), float(row['CNNaffinity']))

    def test_each_metric_selects_its_own_best_mode(self):
        self.dock(ranking_metric='CNNaffinity')
        by_affinity = {row['molecule_chembl_id']: row for row in self.table()}
        self.dock(ranking_metric='minimizedAffinity')
        by_energy = {row['molecule_chembl_id']: row for row in self.table()}
        # Mode 2 is the better CNN affinity, mode 1 the better empirical one.
        self.assertEqual(int(by_affinity['MOL1']['conformer_index']), 2)
        self.assertEqual(int(by_energy['MOL1']['conformer_index']), 1)
        self.assertEqual(float(by_affinity['MOL1']['CNNaffinity']), MODES[1]['CNNaffinity'])
        self.assertEqual(float(by_energy['MOL1']['minimizedAffinity']), MODES[0]['minimizedAffinity'])
        self.assertEqual(by_energy['MOL1']['ranking_direction'], ASCENDING)

    def test_every_generated_pose_is_kept_and_counted(self):
        self.dock()
        rows = self.table()
        for row in rows:
            self.assertEqual(int(row['poses_generated']), len(MODES))
            pose = self.output/row['conformer_file']
            self.assertTrue(pose.is_file())
            # The published file holds all the modes, not only the ranked one.
            self.assertEqual(pose.read_text().count('$$$$'), len(MODES))

    def test_the_receptor_travels_with_the_result(self):
        self.dock()
        for row in self.table():
            self.assertTrue((self.output/row['receptor_file']).is_file())
            self.assertTrue((self.output/row['reference_file']).is_file())

    def test_rows_are_ordered_by_the_ranking_metric_in_its_own_direction(self):
        self.dock(ranking_metric='CNNaffinity')
        scores = [float(row['score']) for row in self.table()]
        self.assertEqual(scores, sorted(scores, reverse=True))
        self.dock(ranking_metric='minimizedAffinity')
        scores = [float(row['score']) for row in self.table()]
        self.assertEqual(scores, sorted(scores))

    def test_the_result_records_where_and_how_it_ran(self):
        self.dock(seed=7, cnn_model='dense', scoring='vinardo', cnn_scoring='refinement')
        summary = self.summary()
        self.assertEqual(summary['method'], METHOD)
        self.assertTrue(summary['conformational_search'])
        self.assertEqual(summary['pose_coordinates'], 'docked')
        self.assertEqual(summary['hardware'], 'cpu')
        self.assertEqual(summary['seed'], 7)
        self.assertEqual(summary['cnn_model'], 'dense')
        self.assertEqual(summary['empirical_scoring'], 'vinardo')
        self.assertEqual(summary['cnn_scoring'], 'refinement')
        self.assertEqual(summary['gnina_version'], '1.3')
        self.assertEqual({row['pose_coordinates'] for row in self.table()}, {'docked'})

    def test_a_seed_alone_is_not_published_as_a_repeatable_run(self):
        """A seed pins GNINA's search only alongside a single thread.

        Measured against the real engine: seed 42 on one thread gives two
        identical runs; the same seed across sixteen threads, or on the GPU,
        moves four compounds out of five to different minima and changes the
        published order.  So the row carries the thread count beside the seed,
        and says outright whether this combination pins anything -- a reader
        who sees only ``seed 42`` concludes more than the number supports.
        """
        self.dock(seed=42)
        self.assertEqual({row['repeatable'] for row in self.table()}, {'False'})
        self.assertIs(self.summary()['repeatable'], False)

        self.dock(seed=42, cpu_count=1)
        self.assertEqual({row['repeatable'] for row in self.table()}, {'True'})
        self.assertEqual({row['cpu_threads'] for row in self.table()}, {'1'})
        self.assertIs(self.summary()['repeatable'], True)
        self.assertEqual(self.summary()['cpu_threads'], 1)

    def test_a_single_thread_without_a_seed_pins_nothing_either(self):
        self.dock(cpu_count=1)
        self.assertEqual({row['repeatable'] for row in self.table()}, {'False'})

    def test_the_gpu_device_is_recorded_only_when_the_gpu_was_used(self):
        self.dock(seed=42, cpu_count=1, use_gpu=True, gpu_device=1)
        rows = self.table()
        self.assertEqual({row['gpu_device'] for row in rows}, {'1'})
        self.assertEqual({row['hardware'] for row in rows}, {'gpu'})
        # A thread count cannot pin a search the GPU is running.
        self.assertEqual({row['repeatable'] for row in rows}, {'False'})
        self.dock(seed=42, cpu_count=1)
        self.assertEqual({row['gpu_device'] for row in self.table()}, {''})

    def test_a_run_without_a_seed_says_so_instead_of_reporting_zero(self):
        self.dock()
        self.assertIsNone(self.summary()['seed'])
        self.assertEqual({row['seed'] for row in self.table()}, {''})


class FailureTests(Workspace):
    def test_one_failed_compound_does_not_stop_the_batch(self):
        self.engine = fake_gnina(self.base/'gnina', failing=('MOL2',))
        details = self.dock()
        codes = {row['molecule_chembl_id'] for row in self.table()}
        self.assertEqual(codes, {'MOL1'})
        self.assertEqual(details['docking_failures'], 1)

    def test_the_failed_pair_is_accounted_with_the_engines_own_message(self):
        self.engine = fake_gnina(self.base/'gnina', failing=('MOL2',))
        self.dock()
        with (self.output/'docking_unprocessed.csv').open(encoding='utf-8-sig', newline='') as stream:
            missing = {row['molecule_chembl_id']: row for row in csv.DictReader(stream)}
        self.assertEqual(set(missing), {'MOL2'})
        self.assertEqual(missing['MOL2']['status'], 'docking_failed')
        self.assertIn('CUDA', missing['MOL2']['reason'])

    def test_every_compound_failing_leaves_a_readable_refusal_not_a_crash(self):
        self.engine = fake_gnina(self.base/'gnina', failing=COMPOUNDS)
        details = self.dock()
        self.assertIn('skipped_reason', details)
        self.assertEqual(self.table(), [])
        self.assertTrue((self.output/'docking_accounting.json').is_file())

    def test_a_missing_engine_is_refused_before_anything_is_written(self):
        output = self.base/'absent'
        with self.assertRaises(ValueError) as refusal:
            perform_docking_gnina(base_input_path=str(self.structures), target='Alvo',
                                  base_output_path=str(output), base_selected_mols=str(self.compounds),
                                  mol_filename='molecules', gnina_path=str(self.base/'nowhere'))
        self.assertIn('BIOMOL_GNINA_PATH', str(refusal.exception))
        self.assertFalse(output.exists())


class CommandTests(Workspace):
    def issued(self):
        """Every command line the fake engine was started with."""
        return [line for line in self.commands.read_text().splitlines()
                if line.strip() and line.strip() != '--version']

    def test_the_declared_box_reaches_the_engine(self):
        self.engine = fake_gnina(self.base/'gnina', log=self.commands)
        self.dock(sizeof_box=[18, 19, 20])
        for line in self.issued():
            for flag, value in (('--center_x', '21.5'), ('--center_y', '22.5'), ('--center_z', '23.5'),
                                ('--size_x', '18.0'), ('--size_y', '19.0'), ('--size_z', '20.0')):
                self.assertIn(flag+' '+value, line)

    def test_the_search_effort_and_the_sort_order_reach_the_engine(self):
        self.engine = fake_gnina(self.base/'gnina', log=self.commands)
        self.dock(exhaustiveness=32, num_modes=5, ranking_metric='minimizedAffinity', seed=11)
        for line in self.issued():
            self.assertIn('--exhaustiveness 32', line)
            self.assertIn('--num_modes 5', line)
            self.assertIn('--seed 11', line)
            self.assertIn('--pose_sort_order Energy', line)

    def test_the_gpu_is_opt_in_in_both_directions(self):
        self.engine = fake_gnina(self.base/'gnina', log=self.commands)
        self.dock()
        self.assertTrue(all('--no_gpu' in line for line in self.issued()))
        self.commands.write_text('')
        self.dock(use_gpu=True, gpu_device=2)
        for line in self.issued():
            self.assertNotIn('--no_gpu', line)
            self.assertIn('--device 2', line)
        self.assertEqual(self.summary()['hardware'], 'gpu')
        self.assertEqual(self.summary()['gpu_device'], 2)

    def test_the_empirical_scoring_function_is_only_named_when_chosen(self):
        self.engine = fake_gnina(self.base/'gnina', log=self.commands)
        self.dock()
        self.assertTrue(all('--scoring' not in line for line in self.issued()))
        self.commands.write_text('')
        self.dock(scoring='vinardo')
        self.assertTrue(all('--scoring vinardo' in line for line in self.issued()))

    def test_the_metric_names_the_engine_uses_to_sort_are_gninas_own(self):
        self.assertEqual(SORT_ORDERS, {'CNNscore': 'CNNscore', 'CNNaffinity': 'CNNaffinity',
                                       'minimizedAffinity': 'Energy'})

    def test_a_box_that_is_not_a_box_is_refused_before_the_engine_starts(self):
        for center, size in (([1, 2], [10, 10, 10]), ([1, 2, 3], [0, 10, 10]),
                             ([1, 2, 3], [10, 10]), ([float('nan'), 2, 3], [10, 10, 10])):
            with self.assertRaises(ValueError):
                dock_command('gnina', 'r.pdbqt', 'l.pdbqt', 'o.sdf', center=center, size=size)

    def test_an_unknown_strategy_or_scoring_function_never_reaches_the_engine(self):
        for options in ({'cnn_scoring': 'bogus'}, {'scoring': 'bogus'}, {'sort_order': 'bogus'}):
            with self.assertRaises(ValueError):
                dock_command('gnina', 'r.pdbqt', 'l.pdbqt', 'o.sdf',
                             center=[0, 0, 0], size=[10, 10, 10], **options)


class ParameterTests(unittest.TestCase):
    def base(self, **extra):
        return dict({'base_input_path': '/tmp/in', 'target': 'Alvo', 'base_selected_mols': '/tmp/mols',
                     'mol_filename': 'molecules'}, **extra)

    def test_docking_accepts_the_strategies_rescoring_refuses(self):
        for strategy in ('refinement', 'metrorescore', 'metrorefine', 'all'):
            validate_operation('docking_gnina', self.base(cnn_scoring=strategy))
        from biomolexplorer import gnina_config
        with self.assertRaises(ValueError):
            gnina_config.validate_parameters({'cnn_scoring': 'refinement'})

    def test_ranking_by_a_cnn_metric_without_the_network_is_refused_by_name(self):
        with self.assertRaises(ValueError) as refusal:
            validate_operation('docking_gnina', self.base(cnn_scoring='none', ranking_metric='CNNscore'))
        self.assertIn('none', str(refusal.exception))
        # The empirical metric is the one that still exists without the network.
        validate_operation('docking_gnina', self.base(cnn_scoring='none',
                                                      ranking_metric='minimizedAffinity'))

    def test_resources_and_search_effort_are_bounded(self):
        for bad in ({'cpu_count': -1}, {'gpu_device': -1}, {'timeout': 0.0}, {'exhaustiveness': 0},
                    {'num_modes': 0}, {'use_gpu': 'sim'}, {'sizeof_box': [10, 10]},
                    {'sizeof_box': [10, 0, 10]}):
            with self.assertRaises(ValueError):
                validate_operation('docking_gnina', self.base(**bad))

    def test_the_search_space_refuses_a_lost_binding_site(self):
        with self.assertRaises(ValueError):
            gnina_docking_config.search_space(None, [10, 10, 10])
        with self.assertRaises(ValueError):
            gnina_docking_config.search_space([1, 2], [10, 10, 10])
        self.assertEqual(gnina_docking_config.search_space([1, 2, 3], None),
                         ([1.0, 2.0, 3.0], [24.0, 24.0, 24.0]))


class ContractTests(unittest.TestCase):
    def test_the_block_publishes_poses_of_its_own_engine_and_a_docking_table(self):
        self.assertIn('gnina_docking', TYPES)
        self.assertEqual(TYPES['gnina_docking'].entity_kind, 'pose')
        self.assertEqual(OUTPUT_PORTS['docking_gnina']['docking_results'],
                         ('gnina_docking', 'molecular_poses'))
        self.assertEqual(operation_contract('docking_gnina')['inputs']['base_input_path']['types'],
                         ('structures', 'prepared_structures'))

    def test_rescoring_a_gnina_pose_with_gnina_is_not_offered(self):
        accepted = INPUT_PORTS['gnina_rescoring']['base_selected_mols']
        self.assertNotIn('gnina_docking', accepted)
        self.assertNotIn('gnina', accepted)
        # Validating one is another matter: that is a different measurement.
        self.assertIn('gnina_docking', INPUT_PORTS['pose_validation']['base_selected_mols'])

    def test_the_operation_declares_the_parameters_the_wrapper_accepts(self):
        spec = OPERATIONS['docking_gnina']
        self.assertEqual(spec.module, 'wrappers.gnina_docking')
        self.assertEqual(spec.function, 'perform_docking_gnina')
        for name in ('sizeof_box', 'exhaustiveness', 'num_modes', 'cnn_scoring', 'cnn_model',
                     'scoring', 'use_gpu', 'gpu_device', 'cpu_count', 'seed', 'timeout'):
            self.assertIn(name, spec.optional)


class InteroperabilityTests(Workspace):
    def test_the_published_table_is_a_ranking_source_for_the_consensus(self):
        from biomolexplorer.consensus_io import read_scores
        from biomolexplorer.consensus_model import Source, ranked_consensus
        self.dock(ranking_metric='CNNaffinity')
        rows = list(read_scores(self.output, ENGINE))
        self.assertEqual({row['engine'] for row in rows}, {ENGINE})
        vina = [{'molecule_chembl_id': code, 'canonical_smiles': '', 'receptor_id': '1ABC_A',
                 'engine': 'vina', 'score': -7.0-index} for index, code in enumerate(COMPOUNDS)]
        consensus = ranked_consensus([Source('vina', vina, ASCENDING),
                                      Source(ENGINE, rows, DESCENDING)], 1.0)
        self.assertEqual({row['molecule_chembl_id'] for row in consensus}, set(COMPOUNDS))

    def test_a_bare_pose_file_reports_the_comparable_number(self):
        self.dock()
        pose = self.output/self.table()[0]['conformer_file']
        # Not a CNN metric: a bare file states no ranking, so the empirical
        # affinity is what can be compared with the other engines.
        self.assertEqual(docking_data.score(pose, ENGINE), MODES[0]['minimizedAffinity'])

    def test_the_pose_contract_accepts_this_engines_output_and_refuses_an_unscored_one(self):
        from biomolexplorer.input_validation import validate_file
        self.dock()
        pose = self.output/self.table()[0]['conformer_file']
        validate_file(pose, 'gnina_docking')
        stripped = self.base/'nometrics.sdf'
        stripped.write_text('MOL1\n     GNINA\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n'
                            '   10.0000   10.0000   10.0000 C   0  0  0  0  0  0\nM  END\n$$$$\n')
        with self.assertRaises(ValueError):
            validate_file(stripped, 'gnina_docking')


class CacheIdentityTests(Workspace):
    def configuration(self, **parameters):
        from biomolexplorer.stage_cache import stage_key
        stage = {'id': 'S1', 'operation': 'docking_gnina', 'parameters': {}, 'bindings': {}}
        options = dict(base_input_path=str(self.structures), target='Alvo',
                       base_selected_mols=str(self.compounds), mol_filename='molecules',
                       gnina_path=str(self.engine), sizeof_box=[24, 24, 24], exhaustiveness=20,
                       num_modes=10, ranking_metric='CNNaffinity', cnn_scoring='rescore')
        options.update(parameters)
        return stage_key(stage, options, {}, 'python:'+sys.executable)

    def test_where_the_engine_is_installed_is_not_part_of_the_experiment(self):
        moved = self.base/'elsewhere'; moved.mkdir()
        copy = fake_gnina(moved/'gnina')
        copy.write_bytes(Path(self.engine).read_bytes())
        copy.chmod(copy.stat().st_mode | stat.S_IXUSR)
        self.assertEqual(self.configuration(), self.configuration(gnina_path=str(copy)))

    def test_a_different_engine_build_is_a_different_experiment(self):
        other = fake_gnina(self.base/'gnina2', modes=({'minimizedAffinity': -1.0},))
        self.assertNotEqual(self.configuration(), self.configuration(gnina_path=str(other)))

    def test_the_search_space_and_the_ranking_are_part_of_the_experiment(self):
        reference = self.configuration()
        for change in ({'sizeof_box': [20, 24, 24]}, {'exhaustiveness': 32}, {'num_modes': 5},
                       {'ranking_metric': 'CNNscore'}, {'cnn_scoring': 'refinement'},
                       {'cnn_model': 'dense'}, {'scoring': 'vinardo'}, {'seed': 3}):
            self.assertNotEqual(reference, self.configuration(**change), change)

    def test_the_hardware_choice_is_part_of_the_experiment(self):
        self.assertNotEqual(self.configuration(), self.configuration(use_gpu=True))


if __name__ == '__main__':
    unittest.main()
