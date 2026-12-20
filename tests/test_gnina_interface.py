"""The interface of the GNINA engine: availability, metric and consensus port.

Nothing here runs GNINA. What is under test is what a person sees and what the
platform will let them ask for:

* the engine's availability is reported and never blocks a form;
* the executable that runs is the host's, not one a project names;
* the metric that cannot exist is refused where it is chosen;
* a consensus names the engines it combined, whichever they were;
* a GNINA pose is something the results service will serve.
"""
import copy
import csv
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from biomolexplorer.catalog import ENUMS, LABELS, new_stage, operation_fields
from biomolexplorer.consensus_model import ASCENDING, DESCENDING
from biomolexplorer.gnina_docking_config import ranks_by_absent_network
from biomolexplorer.pose_sources import ENGINE_POSE_COLUMNS, consensus_table
from biomolexplorer.workspace import AccessDenied, WorkspaceStore

try:
    import flet as ft
    from biomolexplorer.ui.guided import GuidedForm
    from biomolexplorer.ui.consensus_settings import ConsensusSettings
    from biomolexplorer.ui.gnina_settings import GninaSettings
    from biomolexplorer.ui import docking_results as viewer
except ImportError:
    GuidedForm = None

ENGINE = '#!/bin/sh\necho "gnina v1.3 master:0000000"\n'


def executable(directory, name='gnina'):
    """A file that answers --version, which is all availability asks of it."""
    path = Path(directory)/name
    path.write_text(ENGINE)
    path.chmod(0o755)
    return path


class AvailabilityTests(unittest.TestCase):
    """GNINA is optional, and which GNINA runs is the administrator's answer."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.store = WorkspaceStore(self.temp.name)
        self.binaries = tempfile.TemporaryDirectory()

    def tearDown(self):
        for service in getattr(self, 'services', []):
            service.close()
        self.temp.cleanup(); self.binaries.cleanup()

    def service(self, gnina_path=None, store=None):
        """One service per workspace: the workspace lock allows no second one."""
        from biomolexplorer.pipeline import PipelineService
        service = PipelineService(store or self.store, gnina_path=gnina_path)
        self.services = getattr(self, 'services', [])+[service]
        return service

    def elsewhere(self):
        """A second workspace, for a host configured differently."""
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        return WorkspaceStore(temp.name)

    def test_an_absent_engine_is_reported_and_blocks_nothing(self):
        service = self.service(gnina_path=Path(self.binaries.name)/'absent')
        self.assertIsNone(service.gnina_path)
        self.assertIsNone(service.gnina_version)
        stage = new_stage('docking_gnina')
        # A stage that names no executable stays that way: the engine is
        # optional and the wrapper reports its absence with the installation
        # hint, instead of the host inventing a path.
        self.assertNotIn('gnina_path', service._runtime_parameters(stage))

    def test_the_host_binary_is_the_one_that_runs(self):
        engine = executable(self.binaries.name)
        service = self.service(gnina_path=engine)
        self.assertEqual(service.gnina_path, engine.resolve())
        self.assertEqual(service.gnina_version, '1.3')
        stage = new_stage('docking_gnina')
        stage['parameters']['gnina_path'] = '/somewhere/else/gnina'
        self.assertEqual(service._runtime_parameters(stage)['gnina_path'], str(engine.resolve()))

    def test_a_project_may_not_run_an_executable_of_its_own(self):
        """Two ways the host stays in charge, for the two states it can be in.

        With an engine configured, a path a project carries is replaced by the
        host's before anything reads it. With none configured there is nothing
        to replace it with, and the path is refused rather than run: that is the
        case that matters, because a project could otherwise name any file on
        the server and have the worker execute it.
        """
        engine = executable(self.binaries.name)
        configured = self.service(gnina_path=engine)
        other = self.elsewhere()
        unconfigured = self.service(gnina_path=Path(self.binaries.name)/'absent', store=other)
        project = self.store.create_project(
            self.store.register('Owner', 'owner@example.org', 'owner-password'), 'Engines')
        inputs = self.store.project_dir(project['id'])/'inputs'
        inputs.mkdir(parents=True, exist_ok=True)
        elsewhere = other.create_project(
            other.register('Owner', 'owner@example.org', 'owner-password'), 'Engines')
        elsewhere_inputs = other.project_dir(elsewhere['id'])/'inputs'
        elsewhere_inputs.mkdir(parents=True, exist_ok=True)
        for operation in ('docking_gnina', 'gnina_rescoring'):
            with self.subTest(operation=operation):
                stage = new_stage(operation)
                for field in ('base_input_path', 'base_selected_mols'):
                    stage['parameters'][field] = str(inputs)
                stage['parameters']['gnina_path'] = '/tmp/mine/gnina'
                self.assertEqual(configured._runtime_parameters(stage)['gnina_path'],
                                 str(engine.resolve()))
                configured._validate_parameters(project['id'], stage)
                unbound = copy.deepcopy(stage)
                for field in ('base_input_path', 'base_selected_mols'):
                    unbound['parameters'][field] = str(elsewhere_inputs)
                with self.assertRaises(AccessDenied):
                    unconfigured._validate_parameters(elsewhere['id'], unbound)

    def test_the_engine_is_asked_for_its_version_once(self):
        """Not once per form: the answer belongs to the installation."""
        counter = Path(self.binaries.name)/'calls'
        engine = Path(self.binaries.name)/'gnina'
        engine.write_text('#!/bin/sh\necho call >> '+str(counter)+'\necho "gnina v1.3"\n')
        engine.chmod(0o755)
        service = self.service(gnina_path=engine)
        self.assertEqual(service.gnina_version, '1.3')
        for _ in range(3):
            service._runtime_parameters(new_stage('docking_gnina'))
        self.assertEqual(counter.read_text().count('call'), 1)


@unittest.skipIf(GuidedForm is None, 'Install the ui extra to test Flet controls')
class EngineFormTests(unittest.TestCase):
    """What the GNINA blocks say about the engine and about the metric."""

    def form(self, operation, gnina_path=None, version=None):
        stage = new_stage(operation)
        ui = SimpleNamespace(current={'pipeline': [stage]},
            service=SimpleNamespace(dock6_path=None, gnina_path=gnina_path, gnina_version=version),
            page=SimpleNamespace(update=lambda: None))
        form = GuidedForm(ui, stage, [], True)
        form.layout()
        return form

    def test_both_modes_have_the_engine_panel(self):
        for operation in ('docking_gnina', 'gnina_rescoring'):
            with self.subTest(operation=operation):
                form = self.form(operation)
                self.assertIsInstance(form.gnina_settings, GninaSettings)

    def test_an_absent_engine_is_said_and_the_block_still_configures(self):
        form = self.form('docking_gnina')
        self.assertIn('indisponível', form.gnina_settings.readiness.value)
        form.field_controls['exhaustiveness'].value = '32'
        self.assertEqual(form.read()['parameters']['exhaustiveness'], 32)

    def test_an_available_engine_names_its_version_and_path(self):
        form = self.form('docking_gnina', gnina_path=Path('/opt/gnina/bin/gnina'), version='1.3')
        self.assertIn('1.3', form.gnina_settings.readiness.value)
        self.assertIn('/opt/gnina/bin/gnina', form.gnina_settings.readiness.value)

    def test_the_installation_is_shown_and_not_offered_for_editing(self):
        form = self.form('gnina_rescoring', gnina_path=Path('/opt/gnina/bin/gnina'), version='1.3')
        control = form.field_controls['gnina_path']
        self.assertTrue(control.read_only)
        self.assertEqual(control.value, '/opt/gnina/bin/gnina')

    def test_the_correlation_of_the_three_metrics_is_on_the_screen(self):
        form = self.form('docking_gnina')
        text = form.gnina_settings.correlation.value
        for metric in ('CNNscore', 'CNNaffinity', 'minimizedAffinity'):
            self.assertIn(metric, text)
        self.assertIn('não são evidências independentes', text)

    def test_a_cnn_metric_without_the_network_is_named_while_it_can_be_changed(self):
        form = self.form('docking_gnina')
        settings = form.gnina_settings
        self.assertFalse(settings.without_network.visible)
        form.field_controls['cnn_scoring'].value = 'none'
        settings.sync()
        self.assertTrue(settings.without_network.visible)
        form.field_controls['ranking_metric'].value = 'minimizedAffinity'
        settings.sync()
        self.assertFalse(settings.without_network.visible)

    def test_the_screen_and_the_contract_refuse_the_same_combination(self):
        from biomolexplorer.gnina_docking_config import validate_parameters
        for strategy in ENUMS['cnn_scoring_docking']:
            for metric in ENUMS['ranking_metric']:
                parameters = {'cnn_scoring': strategy, 'ranking_metric': metric}
                refused_by_contract = False
                try:
                    validate_parameters(parameters)
                except ValueError:
                    refused_by_contract = True
                with self.subTest(strategy=strategy, metric=metric):
                    self.assertEqual(refused_by_contract, ranks_by_absent_network(strategy, metric))

    def test_only_mode_b_offers_the_strategies_that_move_the_pose(self):
        docking = {f['name']: f for f in operation_fields('docking_gnina')}
        rescoring = {f['name']: f for f in operation_fields('gnina_rescoring')}
        self.assertEqual(rescoring['cnn_scoring']['choices'], ['rescore'])
        self.assertIn('refinement', docking['cnn_scoring']['choices'])


@unittest.skipIf(GuidedForm is None, 'Install the ui extra to test Flet controls')
class ConsensusFormTests(unittest.TestCase):
    """One port per engine, and a coverage policy that names its own choices."""

    def form(self, connected=()):
        blocks = {name: new_stage(operation) for name, operation in
                  (('vina', 'docking_vina'), ('dock6', 'docking_dock6'), ('gnina', 'docking_gnina'))}
        stage = new_stage('consensus')
        stage['bindings'] = {'base_'+name+'_path': {'stage': blocks[name]['id']} for name in connected}
        ui = SimpleNamespace(current={'pipeline': list(blocks.values())+[stage]},
            service=SimpleNamespace(dock6_path=None, gnina_path=None, gnina_version=None),
            page=SimpleNamespace(update=lambda: None))
        form = GuidedForm(ui, stage, [], True)
        form.layout()
        return form

    def test_the_canvas_offers_a_port_for_every_engine(self):
        from biomolexplorer.flow import INPUTS
        self.assertEqual(set(INPUTS['consensus']),
                         {'base_vina_path', 'base_dock6_path', 'base_gnina_path'})
        self.assertEqual(INPUTS['consensus']['base_gnina_path'], {'gnina_docking', 'gnina'})

    def test_the_connected_engines_are_named_on_the_screen(self):
        settings = self.form(('vina', 'gnina')).consensus_settings
        self.assertIn('AutoDock Vina', settings.sources.value)
        self.assertIn('GNINA', settings.sources.value)
        self.assertNotIn('DOCK6', settings.sources.value)

    def test_one_engine_is_not_a_consensus_and_says_so(self):
        self.assertTrue(self.form(('vina',)).consensus_settings.warning.visible)
        self.assertFalse(self.form(('vina', 'dock6')).consensus_settings.warning.visible)

    def test_the_correlation_is_declared_only_where_gnina_is_read(self):
        self.assertTrue(self.form(('vina', 'gnina')).consensus_settings.correlation.visible)
        self.assertFalse(self.form(('vina', 'dock6')).consensus_settings.correlation.visible)

    def test_coverage_is_a_named_choice_and_not_a_typed_word(self):
        control = self.form(('vina', 'dock6', 'gnina')).field_controls['pairing']
        self.assertIsInstance(control, ft.Dropdown)
        self.assertEqual([option.key for option in control.options], ['all', 'any-two'])
        self.assertEqual(control.value, 'all')
        self.assertEqual(LABELS['pairing'], 'Cobertura exigida por composto')

    def test_pose_precedence_offers_the_connected_engines_and_a_default(self):
        form = self.form(('vina', 'gnina'))
        settings = form.consensus_settings
        self.assertEqual([option.key for option in settings.pose_order.options], ['', 'vina', 'gnina'])
        # Nothing chosen leaves the model's own precedence in force.
        self.assertNotIn('pose_order', form.read()['parameters'])
        settings.pose_order.value = 'gnina'
        self.assertEqual(form.read()['parameters']['pose_order'], ['gnina'])

    def test_the_declared_source_list_is_not_a_text_field(self):
        """`ranking_sources` is the CLI spelling; the canvas says it with ports."""
        form = self.form(('vina', 'dock6'))
        self.assertNotIn('ranking_sources', form.field_controls)


class ConsensusSourceTests(unittest.TestCase):
    """What `consensus_sources` reads, and where each direction comes from."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def table(self, folder, **row):
        directory = self.root/folder
        directory.mkdir(parents=True, exist_ok=True)
        path = directory/'docking_results.csv'
        with path.open('w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row))
            writer.writeheader(); writer.writerow(row)
        return directory

    def test_an_unconnected_port_keeps_the_two_engine_campaign(self):
        from wrappers.docking import consensus_sources
        self.table('Gnina', molecule_chembl_id='M1', score=-7.5, ranking_direction=DESCENDING)
        declared = consensus_sources(str(self.root))
        self.assertEqual([source['name'] for source in declared], ['vina', 'dock6'])

    def test_a_connected_port_adds_the_engine(self):
        from wrappers.docking import consensus_sources
        folder = self.table('Gnina', molecule_chembl_id='M1', score=7.5, ranking_metric='CNNaffinity',
                            ranking_direction=DESCENDING)
        declared = consensus_sources(str(self.root), base_gnina_path=str(folder))
        self.assertEqual([source['name'] for source in declared], ['vina', 'dock6', 'gnina'])
        self.assertEqual(declared[-1]['path'], str(folder))

    def test_the_direction_comes_from_the_table_that_declared_it(self):
        from wrappers.docking import consensus_sources, gnina_direction
        ranked_by_network = self.table('Cnn', molecule_chembl_id='M1', score=7.5,
                                       ranking_metric='CNNaffinity', ranking_direction=DESCENDING)
        ranked_by_energy = self.table('Empirical', molecule_chembl_id='M1', score=-7.5,
                                      ranking_metric='minimizedAffinity', ranking_direction=ASCENDING)
        self.assertEqual(gnina_direction(ranked_by_network), DESCENDING)
        self.assertEqual(gnina_direction(ranked_by_energy), ASCENDING)
        declared = consensus_sources(str(self.root), base_gnina_path=str(ranked_by_network))
        self.assertEqual(declared[-1]['direction'], DESCENDING)

    def test_a_directory_without_a_table_reads_as_the_comparable_affinity(self):
        from wrappers.docking import gnina_direction
        empty = self.root/'Bare'; empty.mkdir()
        self.assertEqual(gnina_direction(empty), ASCENDING)

    def test_a_consensus_without_vina_is_still_a_consensus(self):
        """Two sources, not two particular ones.

        Before the third port, every consensus had to be Vina with DOCK6, and
        the campaign root the block reads its sibling folders from was mirrored
        from Vina's port alone. A DOCK6 + GNINA campaign therefore arrived with
        no root at all, and asking for the Vina folder of a campaign that has
        none is what this guards against.
        """
        from wrappers.docking import consensus_sources
        declared = consensus_sources(None, base_dock6_path='/results/Dock6',
                                     base_gnina_path='/results/Gnina')
        self.assertEqual([source['name'] for source in declared], ['dock6', 'gnina'])

    def test_the_declared_form_still_takes_any_number_of_sources(self):
        from wrappers.docking import consensus_sources
        declared = consensus_sources(str(self.root), ranking_sources=[
            {'name': 'vina', 'direction': ASCENDING},
            {'name': 'gnina_CNNscore', 'direction': DESCENDING, 'metric': 'CNNscore'},
            {'name': 'gnina_minimizedAffinity', 'direction': ASCENDING, 'metric': 'minimizedAffinity'}])
        self.assertEqual([source['metric'] for source in declared],
                         ['', 'CNNscore', 'minimizedAffinity'])


@unittest.skipIf(GuidedForm is None, 'Install the ui extra to test Flet controls')
class ResultsViewTests(unittest.TestCase):
    """The table reads its sources from the columns, not from a fixed pair."""

    def test_a_consensus_names_whichever_engines_it_combined(self):
        properties = ['molecule_chembl_id', 'vina', 'gnina', 'normalized_score',
                      'vina_raw', 'gnina_raw', 'consensus_model']
        self.assertEqual(viewer.consensus_sources(properties), ['vina', 'gnina'])

    def test_all_three_engines_are_read(self):
        properties = ['molecule_chembl_id', 'vina', 'dock6', 'gnina',
                      'vina_raw', 'dock6_raw', 'gnina_raw', 'normalized_score']
        self.assertEqual(viewer.consensus_sources(properties), ['vina', 'dock6', 'gnina'])

    def test_a_table_published_before_the_generalization_still_reads(self):
        self.assertEqual(viewer.consensus_sources(['molecule_chembl_id', 'vina', 'dock6']),
                         ['vina', 'dock6'])

    def test_a_single_engine_table_is_not_a_consensus(self):
        self.assertEqual(viewer.consensus_sources(['molecule_chembl_id', 'engine', 'score']), [])

    def test_every_engine_has_a_label_a_reader_recognizes(self):
        self.assertEqual([viewer.engine_label(name) for name in ('vina', 'dock6', 'gnina')],
                         ['Vina', 'DOCK6', 'GNINA'])
        # An unknown source is shown under its own name rather than hidden.
        self.assertEqual(viewer.engine_label('gnina_CNNscore'), 'gnina_CNNscore')

    def test_the_residue_view_reads_the_pose_the_row_actually_has(self):
        self.assertEqual(viewer.contact_column({'molecule_chembl_id': 'M1', 'gnina_pose': 'p.sdf',
                                                'gnina_raw': 1}), 'gnina_pose')
        self.assertEqual(viewer.contact_column({'molecule_chembl_id': 'M1', 'vina_pose': 'p.pdbqt',
                                                'gnina_pose': 'p.sdf'}), 'vina_pose')
        self.assertEqual(viewer.contact_column({'conformer_file': 'p.mol2'}), 'conformer_file')


class AuthorizationTests(unittest.TestCase):
    """A GNINA pose is a pose the results service will serve."""

    def test_the_pose_columns_of_every_engine_are_authorized(self):
        from biomolexplorer.docking_results import POSE_COLUMNS
        self.assertEqual(set(POSE_COLUMNS), {'conformer_file'}|set(ENGINE_POSE_COLUMNS))
        self.assertIn('gnina_pose', POSE_COLUMNS)

    def test_one_declaration_of_which_column_speaks_for_which_engine(self):
        self.assertEqual(ENGINE_POSE_COLUMNS,
                         {'dock6_pose': 'dock6', 'vina_pose': 'vina', 'gnina_pose': 'gnina'})

    def test_a_pose_column_routes_to_its_own_engine_port(self):
        import inspect
        from biomolexplorer import consensus_targets
        source = inspect.getsource(consensus_targets.target_route)
        self.assertIn('ENGINE_POSE_COLUMNS', source)

    def test_a_consensus_is_recognized_by_what_the_model_writes(self):
        self.assertTrue(consensus_table(['molecule_chembl_id', 'vina', 'gnina', 'normalized_score']))
        self.assertTrue(consensus_table(['molecule_chembl_id', 'vina', 'dock6']))
        self.assertFalse(consensus_table(['molecule_chembl_id', 'engine', 'score']))


class LocalizationTests(unittest.TestCase):
    """Nothing this fraction added is readable in one language only."""

    def phrases(self):
        root = Path('src/biomolexplorer/resources/i18n')
        return (json.loads((root/'en.json').read_text(encoding='utf-8')),
                json.loads((root/'pt.json').read_text(encoding='utf-8')),
                json.loads((root/'patterns.json').read_text(encoding='utf-8')))

    def test_the_new_interface_speaks_both_languages(self):
        english, portuguese, patterns = self.phrases()
        for phrase in ('Resultados GNINA', 'Cobertura exigida por composto',
                       'Motor cuja pose representa a linha', 'Precedência padrão da campanha',
                       'Nenhum motor conectado ainda.',
                       'Combine os motores de docking conectados: Vina, DOCK6 e GNINA, dois ou os três.'):
            with self.subTest(phrase=phrase):
                self.assertIn(phrase, english)
                self.assertEqual(portuguese.get(english[phrase]), phrase)

    def test_the_availability_line_is_a_pattern_and_keeps_its_slots(self):
        english, portuguese, patterns = self.phrases()
        for pattern in ('GNINA {0} disponível em {1}.',
                        'GNINA em {0} não informa a versão: os resultados não seriam reproduzíveis.'):
            with self.subTest(pattern=pattern):
                translated = patterns[pattern]
                self.assertEqual(sorted(set(translated.split('{')[1:])and
                                        [part.split('}')[0] for part in translated.split('{')[1:]]),
                                 sorted(part.split('}')[0] for part in pattern.split('{')[1:]))


if __name__ == '__main__':
    unittest.main()
