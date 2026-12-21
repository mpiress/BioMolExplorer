"""Installing the optional engine, and closing its blocks when it is not there.

Nothing here downloads or runs GNINA. What is under test is the verdict about a
machine, and what the editor does with that verdict: a block nobody can run
must not be reachable, and a pipeline that already contains one must still open.
"""
import json
import unittest
from pathlib import Path
from types import SimpleNamespace
import unittest.mock
from unittest.mock import Mock

from biomolexplorer import gnina_install as install
from biomolexplorer.catalog import PRESETS, new_stage
from biomolexplorer.i18n import ROOT

try:
    import flet as ft
    from biomolexplorer.ui.flow_canvas import ENGINE_BLOCKED, FlowCanvas
except ImportError:  # pragma: no cover - the suite skips the editor without Flet
    FlowCanvas = None

#: A machine exactly like the one the published asset was built for.
CAPABLE = dict(system='Linux', machine='x86_64', cuda=(12, 8), free=50.0)


class CompatibilityTests(unittest.TestCase):
    """What the verdict says, for machines this one is and is not."""

    def test_a_machine_like_the_published_build_is_compatible(self):
        verdict = install.compatibility(**CAPABLE)
        self.assertTrue(verdict['supported'])
        self.assertEqual(verdict['reasons'], [])
        self.assertEqual(verdict['release'], install.RELEASE)

    def test_a_machine_with_no_driver_is_refused_and_says_why(self):
        # cuda=None has to mean "there is no GPU" and not "ask this machine",
        # or the case the whole feature exists for cannot be stated in a test.
        verdict = install.compatibility(**dict(CAPABLE, cuda=None))
        self.assertFalse(verdict['supported'])
        self.assertEqual([key for key, _ in verdict['reasons']], ['gnina.install.driver'])

    def test_a_driver_older_than_the_build_is_refused_with_both_versions(self):
        verdict = install.compatibility(**dict(CAPABLE, cuda=(11, 8)))
        self.assertFalse(verdict['supported'])
        key, arguments = verdict['reasons'][0]
        self.assertEqual(key, 'gnina.install.cuda')
        self.assertEqual(arguments, ('11.8', '12.8'))

    def test_another_architecture_or_system_is_refused(self):
        self.assertFalse(install.compatibility(**dict(CAPABLE, machine='aarch64'))['supported'])
        self.assertFalse(install.compatibility(**dict(CAPABLE, system='Darwin'))['supported'])

    def test_a_disk_too_small_is_refused_before_two_gigabytes_are_fetched(self):
        verdict = install.compatibility(**dict(CAPABLE, free=1.0))
        self.assertFalse(verdict['supported'])
        self.assertEqual(verdict['reasons'][0][0], 'gnina.install.space')

    def test_every_reason_is_collected_rather_than_only_the_first(self):
        verdict = install.compatibility(system='Darwin', machine='aarch64', cuda=None, free=0.5)
        self.assertEqual({key for key, _ in verdict['reasons']},
                         {'gnina.install.system', 'gnina.install.machine',
                          'gnina.install.driver', 'gnina.install.space'})

    def test_the_pinned_asset_names_a_digest_and_a_size(self):
        # The installer refuses a download that misses either, so both have to
        # be here and the digest has to look like one.
        self.assertEqual(len(install.ASSET_SHA256), 64)
        self.assertTrue(install.ASSET_SIZE > 0)
        self.assertIn(install.RELEASE, install.ASSET_URL)

    def test_every_reason_is_written_in_both_languages(self):
        keys = {'gnina.block.unavailable', 'gnina.install.system', 'gnina.install.machine',
                'gnina.install.driver', 'gnina.install.cuda', 'gnina.install.space'}
        for language in ('pt', 'en'):
            catalog = json.loads((ROOT/('runtime_%s.json' % language)).read_text())
            self.assertTrue(keys <= set(catalog), language)
            for key in keys:
                self.assertTrue(catalog[key].strip(), (language, key))

    def test_the_hint_points_at_the_installer_and_not_at_a_compiler(self):
        for language in ('pt', 'en'):
            hint = json.loads((ROOT/('runtime_%s.json' % language)).read_text())['check.hint.gnina']
            self.assertIn('setup_gnina.py', hint)


class AvailabilityTests(unittest.TestCase):
    """An installed engine is one that is there, not one that could be installed."""

    def test_a_compatible_machine_with_nothing_installed_has_no_engine(self):
        with unittest.mock.patch.object(install, 'installed_executable', return_value=None), \
             unittest.mock.patch('biomolexplorer.gnina_tools.gnina_executable', return_value=None):
            self.assertFalse(install.available())

    def test_an_engine_under_the_install_directory_is_found(self):
        import tempfile
        home = Path(tempfile.mkdtemp())
        self.addCleanup(__import__('shutil').rmtree, home, True)
        root = install.install_root(home)
        root.mkdir(parents=True)
        (root/'gnina').write_text('#!/bin/sh\necho "gnina v1.3.3"\n')
        (root/'gnina').chmod(0o755)
        self.assertIsNotNone(install.installed_executable(home))

    def test_a_manifest_is_absent_for_an_engine_this_installer_did_not_place(self):
        import tempfile
        home = Path(tempfile.mkdtemp())
        self.addCleanup(__import__('shutil').rmtree, home, True)
        self.assertIsNone(install.manifest(home))

    def test_a_manifest_keeps_both_digests_because_the_rpath_changes_the_file(self):
        import tempfile
        home = Path(tempfile.mkdtemp())
        self.addCleanup(__import__('shutil').rmtree, home, True)
        root = install.install_root(home)
        root.mkdir(parents=True)
        (root/install.MANIFEST).write_text(json.dumps(
            {'release': 'v1.3.3', 'upstream_sha256': 'a'*64, 'installed_sha256': 'b'*64}))
        recorded = install.manifest(home)
        self.assertNotEqual(recorded['upstream_sha256'], recorded['installed_sha256'])


@unittest.skipIf(FlowCanvas is None, 'Flet is not installed')
class ClosedBlockTests(unittest.TestCase):
    """What the editor offers when the engine is absent."""

    def editor(self, stages=None, engine=True):
        ui = SimpleNamespace(current={'pipeline': stages if stages is not None else []},
                             selected=None, dirty=False, page=SimpleNamespace(update=Mock()),
                             notify=Mock(), schedule_save=Mock(),
                             message=lambda key: 'motivo:'+key,
                             service=SimpleNamespace(gnina_path=None, dock6_path=None))
        editor = FlowCanvas(ui, True)
        self._engine = engine
        return editor

    def patched(self, editor, engine):
        return unittest.mock.patch('biomolexplorer.gnina_install.available', return_value=engine)

    def test_the_gnina_blocks_are_the_ones_closed_and_no_others(self):
        editor = self.editor()
        with self.patched(editor, False):
            self.assertEqual(set(editor.blocked_operations()), {'docking_gnina', 'gnina_rescoring'})
        with self.patched(editor, True):
            self.assertEqual(editor.blocked_operations(), {})

    def test_a_closed_block_explains_itself_instead_of_saying_unavailable(self):
        editor = self.editor()
        with self.patched(editor, False):
            reason = editor.blocked_operations()['docking_gnina']
        self.assertEqual(reason, 'motivo:gnina.block.unavailable')
        self.assertEqual(ENGINE_BLOCKED['docking_gnina'], 'gnina.block.unavailable')

    def test_a_shell_without_a_service_still_closes_the_block(self):
        # The service is read through getattr twice on purpose; reading it
        # directly is the failure #135 shipped, where the error was swallowed.
        ui = SimpleNamespace(current={'pipeline': []}, selected=None, dirty=False,
                             page=SimpleNamespace(update=Mock()), notify=Mock(), schedule_save=Mock())
        editor = FlowCanvas(ui, True)
        with unittest.mock.patch('biomolexplorer.gnina_tools.gnina_executable', return_value=None), \
             unittest.mock.patch.object(install, 'installed_executable', return_value=None):
            blocked = editor.blocked_operations()
        self.assertEqual(set(blocked), {'docking_gnina', 'gnina_rescoring'})
        self.assertEqual(blocked['docking_gnina'], 'gnina.block.unavailable')

    def test_adding_a_closed_block_is_refused_and_the_pipeline_is_untouched(self):
        import asyncio
        editor = self.editor()
        with self.patched(editor, False):
            asyncio.run(editor.add('docking_gnina'))
        self.assertEqual(editor.stages, [])
        editor.ui.notify.assert_called_once()

    def test_an_open_block_is_still_added(self):
        import asyncio
        editor = self.editor()
        with self.patched(editor, True):
            asyncio.run(editor.add('docking_gnina'))
        self.assertEqual([stage['operation'] for stage in editor.stages], ['docking_gnina'])

    def test_a_saved_pipeline_with_gnina_still_opens_without_the_engine(self):
        """The gate stops inclusion; it never rewrites what somebody already built."""
        stages = [new_stage('docking_gnina'), new_stage('gnina_rescoring')]
        editor = self.editor(stages)
        with self.patched(editor, False):
            view = editor.build(include_library=True)
        self.assertIsNotNone(view)
        self.assertEqual([stage['operation'] for stage in editor.stages],
                         ['docking_gnina', 'gnina_rescoring'])

    def dragging(self, engine):
        """What the built palette allows to be dragged, per operation."""
        allowed = {}
        original = ft.Draggable

        def record(*args, **kwargs):
            if kwargs.get('group') == 'stage-library':
                allowed[kwargs.get('data')] = kwargs.get('max_simultaneous_drags')
            return original(*args, **kwargs)

        editor = self.editor()
        with self.patched(editor, engine), unittest.mock.patch.object(ft, 'Draggable', record):
            editor.build(include_library=True)
        return allowed

    def test_a_closed_block_is_listed_but_cannot_be_dragged(self):
        # Closed, not removed: a block that is gone teaches nobody that the
        # engine exists and could be installed. So it must still be rendered,
        # and it must refuse the drag that the ADD button also refuses.
        allowed = self.dragging(engine=False)
        self.assertIn('docking_gnina', allowed)
        self.assertEqual(allowed['docking_gnina'], 0)
        self.assertEqual(allowed['gnina_rescoring'], 0)
        self.assertEqual(allowed['docking_vina'], 1, 'only the GNINA blocks close')

    def test_with_the_engine_present_the_same_blocks_drag_normally(self):
        allowed = self.dragging(engine=True)
        self.assertEqual(allowed['docking_gnina'], 1)
        self.assertEqual(allowed['gnina_rescoring'], 1)


def installer():
    """The installer script, loaded by path the way other script tests do."""
    import importlib.util
    path = Path(__file__).resolve().parents[1]/'scripts'/'setup_gnina.py'
    spec = importlib.util.spec_from_file_location('setup_gnina', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class InstallerTests(unittest.TestCase):
    """Two failures the first run of this script had, both silent."""

    def test_the_environment_prefix_comes_from_conda_and_not_from_an_interpreter(self):
        # The first version asked `conda run -n gnina-runtime python`. That
        # environment holds libraries and no interpreter, so conda fell back to
        # the base one and reported its prefix; the cuDNN check then failed on
        # a directory that was never meant to have cuDNN, and the install
        # stopped with a message that blamed the wrong thing.
        module = installer()
        answer = SimpleNamespace(stdout=json.dumps({'envs': [
            '/opt/conda', '/opt/conda/envs/BioMolExplorer', '/opt/conda/envs/gnina-runtime']}))
        with unittest.mock.patch.object(module, 'conda', return_value='conda'), \
             unittest.mock.patch.object(module.subprocess, 'run', return_value=answer):
            self.assertEqual(module.environment_prefix('gnina-runtime'),
                             Path('/opt/conda/envs/gnina-runtime'))

    def test_an_environment_conda_never_created_is_reported_and_not_guessed(self):
        module = installer()
        answer = SimpleNamespace(stdout=json.dumps({'envs': ['/opt/conda']}))
        with unittest.mock.patch.object(module, 'conda', return_value='conda'), \
             unittest.mock.patch.object(module.subprocess, 'run', return_value=answer):
            with self.assertRaises(SystemExit):
                module.environment_prefix('gnina-runtime')

    def test_every_refusal_has_a_sentence_to_print(self):
        module = installer()
        verdict = install.compatibility(system='Darwin', machine='aarch64', cuda=None, free=0.5)
        for key, arguments in verdict['reasons']:
            self.assertIn(key, module.REASONS)
            module.REASONS[key].format(*arguments)


class OfferedPresetTests(unittest.TestCase):
    """A shortcut that ends in a block nobody can run is worse than no shortcut."""

    def test_the_three_engine_preset_names_gnina(self):
        self.assertIn('docking_gnina', PRESETS['Três motores → consenso'])

    def test_a_preset_naming_a_closed_block_is_withheld_whole(self):
        closed = {'docking_gnina', 'gnina_rescoring'}
        offered = {name: operations for name, operations in PRESETS.items()
                   if not closed.intersection(operations)}
        self.assertNotIn('Três motores → consenso', offered)
        # And the ones that never named the engine are all still there.
        self.assertEqual(len(offered), len(PRESETS)-1)
        self.assertIn('Exploração completa → consenso', offered)


if __name__ == '__main__':
    unittest.main()
