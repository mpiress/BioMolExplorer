"""A cache root that nobody declared is a root nobody can decide about (#40).

``scripts/audit_cache_roots.py`` carries the inventory of every cache root:
where it is, what it holds, who writes it and who reads it.  Deciding whether
a root is redundant rests on that list being complete, so this test derives the
roots from the source instead of trusting the list: a module that resolves a
cache directory, or that builds a content store, must appear as an owner.

When this test fails, a new root exists.  Declare it in ``ROOTS`` (with its
writers and readers) — or, if it is deliberately a private detail of another
root, add it to ``CONTAINED`` with the root that contains it.
"""
import ast
from pathlib import Path
import sys
import unittest

from biomolexplorer.paths import SOURCE_ROOT

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_cache_roots import ROOTS  # noqa: E402

# The environment variables that name a cache root, and the constructor that
# makes one more content store.
VARIABLES = ('BIOMOL_CACHE_DIR', 'BIOMOL_PREPARATION_CACHE')
STORE = 'ContentStore'

# Modules that reach a root through another module's resolution, or that only
# read a path given to them: they own no root of their own.
CONTAINED = {
    'chimera_charge_repair': 'ligand_preparation',
    'ligand_mol2': 'ligand_preparation',
    'jobs': 'the roots it passes to a job as environment',
    'worker': 'the roots jobs passes it as environment, which it only marks as owned (#89)',
    'lifecycle': 'project_store',
    'recovery': 'project_store',
    'integrity': 'project_store',
    'result_transactions': 'project_store',
    'artifact_manager': 'project_store',
    'store_adoption': 'project_store',
    'stage_cache': 'receptor_preparation',
    'redocking_curation': 'input_objects',
}


def owners():
    return {declared['owner'].split('.')[-1] for declared in ROOTS}


def resolving_modules():
    """Modules whose source resolves a cache root or builds a content store."""
    found = {}
    for path in sorted(Path(SOURCE_ROOT).rglob('*.py')):
        if '__pycache__' in path.parts:
            continue
        text = path.read_text(encoding='utf-8', errors='ignore')
        reasons = {variable for variable in VARIABLES if variable in text}
        if any(isinstance(node, ast.Call) and getattr(node.func, 'id', None) == STORE
               for node in ast.walk(ast.parse(text))):
            reasons.add(STORE)
        if reasons:
            found[path.stem] = sorted(reasons)
    return found


class CacheRootInventoryTests(unittest.TestCase):

    def test_every_module_that_resolves_a_root_is_declared_or_contained(self):
        declared = owners()
        for module, reasons in resolving_modules().items():
            with self.subTest(module=module, reasons=reasons):
                self.assertTrue(module in declared or module in CONTAINED,
                                f'{module} resolves {reasons} and is neither declared in ROOTS '
                                f'nor listed in CONTAINED')

    def test_every_declared_owner_still_exists(self):
        for declared in ROOTS:
            owner = declared['owner'].split('.')[-1]
            with self.subTest(owner=owner):
                self.assertTrue(any(path.stem == owner for path in Path(SOURCE_ROOT).rglob('*.py')),
                                f'{owner} is declared as the owner of {declared["key"]} and no longer exists')

    def test_each_root_declares_what_it_holds_and_who_uses_it(self):
        for declared in ROOTS:
            with self.subTest(key=declared['key']):
                self.assertTrue(declared['holds'])
                self.assertTrue(declared['writers'], 'a root nobody writes is not a root')
                self.assertTrue(declared['readers'], 'a root nobody reads is a candidate for removal, '
                                                     'and that has to be stated rather than implied')

    def test_the_keys_are_unique(self):
        keys = [declared['key'] for declared in ROOTS]
        self.assertEqual(len(keys), len(set(keys)))


if __name__ == '__main__':
    unittest.main()
