"""The environment check reports what the application itself would find."""
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from biomolexplorer import environment_check as check
from biomolexplorer.environment_check import AMBER_SCORE_TOOLS, DOCK6_DOCKING_TOOLS, DOCK6_PARAMETER_FILE

ROOT = Path(__file__).resolve().parents[1]


def dock6_installation(root, version='6.11', skip=()):
    for name in set(DOCK6_DOCKING_TOOLS + AMBER_SCORE_TOOLS) - set(skip):
        file = root / 'bin' / name
        file.parent.mkdir(parents=True, exist_ok=True)
        body = f'echo "DOCK v{version}"' if name == 'dock6' else 'exit 0'
        file.write_text('#!/bin/sh\n' + body + '\n')
        file.chmod(0o755)
    parameters = root / DOCK6_PARAMETER_FILE
    parameters.parent.mkdir(parents=True, exist_ok=True)
    parameters.write_text('parameters')
    return root.resolve()


class VersionSpecTests(unittest.TestCase):
    def test_conda_prefix_pip_exact_and_ranges(self):
        self.assertTrue(check.satisfies('2023.9.6', '=2023.09.6'))
        self.assertTrue(check.satisfies('26.2.2', '=26.2'))
        self.assertFalse(check.satisfies('26.3', '=26.2'))
        self.assertTrue(check.satisfies('1.0.3', '==1.0.3'))
        self.assertFalse(check.satisfies('1.0.3.1', '==1.0.3'))
        self.assertTrue(check.satisfies('0.7.5', '>=0.7,<0.8'))
        self.assertFalse(check.satisfies('0.8.0', '>=0.7,<0.8'))

    def test_every_pin_of_the_shipped_requirements_is_read(self):
        pins = check.requirement_pins(ROOT / 'requirements.yml')
        self.assertEqual(pins['numpy'], '=1.26.4')
        self.assertEqual(pins['meeko'], '>=0.7.1,<0.8')
        self.assertEqual(pins['flet'], '==1.0.3')
        self.assertEqual(pins['c-compiler'], '')
        self.assertNotIn('name', pins)
        self.assertNotIn('conda-forge', pins.get('pip', ''))


class Dock6CheckTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        environment = patch.dict(os.environ, {'BIOMOL_DOCK6_ROOT': '', 'PATH': '/usr/bin:/bin'})
        environment.start()
        self.addCleanup(environment.stop)
        home = patch('pathlib.Path.home', return_value=self.folder / 'home')
        home.start()
        self.addCleanup(home.stop)

    def statuses(self, checks):
        return {(c.group, c.key): c.status for c in checks}

    def test_complete_installation_is_ready_and_found_without_a_flag(self):
        root = dock6_installation(self.folder / 'dock6')
        os.environ['BIOMOL_DOCK6_ROOT'] = str(root)
        checks, found = check.check_dock6()
        self.assertEqual(found, root)
        self.assertTrue(all(c.status == check.OK for c in checks), checks)
        self.assertEqual(checks[0].args[1], 'source.environment')

    def test_docking_helper_missing_blocks_docking_and_amber(self):
        root = dock6_installation(self.folder / 'dock6', skip=('sphere_selector',))
        checks, _ = check.check_dock6(root)
        missing = [c for c in checks if c.key == 'dock6.tool.missing']
        self.assertEqual(missing[0].args, ('sphere_selector',))
        ready = check.readiness(checks)
        self.assertFalse(ready['dock6'])
        self.assertFalse(ready['amber'])

    def test_amber_helper_missing_blocks_only_amber_score(self):
        root = dock6_installation(self.folder / 'dock6', skip=('amberize_ligand',))
        checks, _ = check.check_dock6(root)
        self.assertEqual(self.statuses(checks)[('amber', 'amber.tool.missing')], check.ERROR)
        ready = check.readiness(checks)
        self.assertTrue(ready['dock6'])
        self.assertFalse(ready['amber'])

    def test_other_dock6_version_is_reported(self):
        root = dock6_installation(self.folder / 'dock6', version='6.10')
        checks, _ = check.check_dock6(root)
        bad = [c for c in checks if c.key == 'dock6.version.bad']
        self.assertEqual(bad[0].args, ('DOCK v6.10',))

    def test_no_installation_anywhere(self):
        checks, found = check.check_dock6()
        self.assertIsNone(found)
        self.assertEqual({c.group for c in checks if c.status == check.ERROR}, {'dock6', 'amber'})


class PythonCommandTests(unittest.TestCase):
    def test_a_python_ahead_of_the_environment_is_reported(self):
        # Chimera's bin/ ships python 2.7; prepending it to PATH hides the environment's python.
        with tempfile.TemporaryDirectory() as folder:
            chimera = Path(folder) / 'python'
            chimera.write_text('#!/bin/sh\n'); chimera.chmod(0o755)
            with patch.dict(os.environ, {'PATH': folder + os.pathsep + os.environ.get('PATH', '')}):
                warning, = check.check_python_command()
            self.assertEqual((warning.status, warning.key, warning.args), (check.WARN, 'python.shadowed', (str(chimera),)))
            with patch.dict(os.environ, {'PATH': str(Path(check.sys.executable).parent) + os.pathsep + folder}):
                self.assertEqual(check.check_python_command(), [])


class ToolListTests(unittest.TestCase):
    """The checker copies the tool lists; these tests keep the copies honest.

    Both authoritative files are read by a cache key -- docking_tools through
    the dynamics_dock6 operation closure, md_engine directly -- so a shared
    constant there would move the identity of finished DOCK6 and Amber Score
    results. The copies live in environment_check, which no key reads, and
    these tests are what stops them from drifting.
    """

    def source(self, name, function):
        import ast
        tree = ast.parse((ROOT / 'src/biomolexplorer' / name).read_text())
        return next(node for node in ast.walk(tree)
                    if isinstance(node, ast.FunctionDef) and node.name == function)

    def test_the_amber_helper_list_matches_the_one_the_engine_checks(self):
        import ast
        function = self.source('md_engine.py', 'tools')
        assigned = next(node for node in ast.walk(function)
                        if isinstance(node, ast.Assign)
                        and getattr(node.targets[0], 'id', None) == 'needed')
        self.assertEqual(tuple(ast.literal_eval(assigned.value)), AMBER_SCORE_TOOLS)

    def test_the_docking_list_and_parameter_file_match_the_resolver(self):
        import ast
        function = self.source('docking_tools.py', 'dock6_root')
        iterables = [ast.literal_eval(generator.iter)
                     for node in ast.walk(function) if isinstance(node, ast.GeneratorExp)
                     for generator in node.generators if isinstance(generator.iter, ast.Tuple)]
        self.assertIn(DOCK6_DOCKING_TOOLS, [tuple(names) for names in iterables])
        constants = {node.value for node in ast.walk(function)
                     if isinstance(node, ast.Constant) and isinstance(node.value, str)}
        self.assertIn(DOCK6_PARAMETER_FILE, constants)

    def test_the_checker_resolves_dock6_through_the_application_resolver(self):
        """Not a second search path: the checker must report what the app finds."""
        import inspect
        from biomolexplorer import docking_tools
        self.assertIs(check.dock6_root, docking_tools.dock6_root)
        self.assertIn('dock6_root', inspect.getsource(check.check_dock6))


class ReportTests(unittest.TestCase):
    def test_exit_status_separates_broken_environment_from_missing_protocol_tools(self):
        ok = check.Check('core', check.OK, 'pipcheck')
        self.assertEqual(check.exit_status([ok]), 0)
        self.assertEqual(check.exit_status([ok, check.Check('prep', check.ERROR, 'exe.missing', ('chimera',))]), 2)
        self.assertEqual(check.exit_status([check.Check('core', check.ERROR, 'package.missing')]), 1)
        self.assertEqual(check.exit_status([ok, check.Check('optional', check.WARN, 'git.missing')]), 0)

    def test_render_translates_messages_hints_and_sources(self):
        checks = [check.Check('dock6', check.OK, 'dock6.root', ('/opt/dock6', 'source.detected')),
                  check.Check('prep', check.ERROR, 'exe.missing', ('chimera',), 'hint.chimera')]
        portuguese = check.render(checks, Path('/opt/dock6'), None, 'pt')
        english = check.render(checks, Path('/opt/dock6'), None, 'en')
        self.assertIn('detectada automaticamente', portuguese)
        self.assertIn('[FALTA]', portuguese)
        self.assertIn('--dock6-path não é necessário', portuguese)
        self.assertIn('detected automatically', english)
        self.assertIn('ChimeraX', english)
        self.assertIn('Preparation (Chimera) and Vina: unavailable', english)
        self.assertNotIn('source.', english)


if __name__ == '__main__':
    unittest.main()
