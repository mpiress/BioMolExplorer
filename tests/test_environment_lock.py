"""The distributed Linux lock still matches requirements.yml (offline check)."""
import re
import unittest
from pathlib import Path

from biomolexplorer.environment_check import requirement_pins, satisfies
from scripts.lock_environment import SOURCE_MARK, requirements_digest

ROOT = Path(__file__).resolve().parents[1]
CONDA_LOCK = ROOT / 'locks/linux-64.conda.lock'
PIP_LOCK = ROOT / 'locks/linux-64.pip.lock'


def conda_packages():
    packages = {}
    for line in CONDA_LOCK.read_text().splitlines():
        if line.startswith('https://'):
            filename = line.split('#')[0].rsplit('/', 1)[1]
            name, version, _ = re.sub(r'\.(conda|tar\.bz2)$', '', filename).rsplit('-', 2)
            packages[name] = version
    return packages


def pip_packages():
    return dict(line.split('==') for line in PIP_LOCK.read_text().splitlines()
                if line and not line.startswith('#'))


class EnvironmentLockTests(unittest.TestCase):
    def test_locks_come_from_the_current_requirements(self):
        message = ('requirements.yml changed after the lock was generated; regenerate it with '
                   'scripts/lock_environment.py (see docs/installation.md)')
        for lock in (CONDA_LOCK, PIP_LOCK):
            self.assertIn(SOURCE_MARK + requirements_digest(), lock.read_text(), message)

    def test_conda_lock_is_explicit_and_hashed(self):
        lines = [l for l in CONDA_LOCK.read_text().splitlines() if l and not l.startswith('#')]
        self.assertEqual(lines[0], '@EXPLICIT')
        for line in lines[1:]:
            self.assertRegex(line, r'^https://conda\.anaconda\.org/conda-forge/.+#[0-9a-f]{64}$')

    def test_every_pinned_requirement_is_locked_at_a_matching_version(self):
        locked = {**conda_packages(), **{k.lower(): v for k, v in pip_packages().items()}}
        for name, spec in requirement_pins(ROOT / 'requirements.yml').items():
            if not spec:
                continue
            self.assertIn(name, locked, name)
            self.assertTrue(satisfies(locked[name], spec), f'{name} {locked[name]} vs {spec}')

    def test_the_application_itself_is_not_locked(self):
        self.assertNotIn('biomolexplorer', pip_packages())


if __name__ == '__main__':
    unittest.main()
