"""A change to code that a cache key reads must be a decision, not a side effect.

Stage keys carry ``operation_digest`` and ``implementation_digest``, and the
ligand-preparation key carries a digest per adapter file.  Any edit to a file
in those closures moves them, and every result computed before stops being
reusable, even when the edit changes no science.  The platform's answer is an
audited alias in ``resources/processing_compatibility.json``; PHASE-05 to
PHASE-07 moved these identities without one, and nothing noticed.

Other checkpoint keys hash source files directly, with no alias: editing one
of ``RAW_KEYED`` invalidates those checkpoints by design.

When this test fails, either the edit changes the computation (update
``fixtures/processing_identity.json`` and say so in the change), or it does
not (add an audited alias, as the ``audit_*`` entries of
``processing_compatibility.json`` do, and keep the snapshot).
"""
import json
from pathlib import Path
import unittest

from biomolexplorer.operations import OPERATIONS
from biomolexplorer.paths import SOURCE_ROOT
from biomolexplorer.stage_cache import compatible_processing_digest, file_digest, implementation_digest, operation_digest

SNAPSHOT=Path(__file__).with_name('fixtures')/'processing_identity.json'
ADAPTER_FILES=('ligand_cache.py','docking_preparation.py','docking_data.py','visualizations.py',
               'molecular_parsing.py','redocking_config.py','chimera_mol2.py','chimera_charge_repair.py')
# Hashed directly into a checkpoint key: structure_cache, preparation_cache,
# vina_batch, dock6_cache, md_engine, molecular_core/adapters,
# chimera_minimization, molecular_cache and admet_descriptors.
RAW_KEYED=('caad/docking.py','caad/admet.py',*('biomolexplorer/'+name for name in (
    'vina_batch.py','vina_session.py','dock6_cache.py','molecular_surface.py','footprints.py',
    'structure_sanitation.py','chimera_preparation.py','ligand_mol2.py','dock6_validation.py','molecular_parsing.py',
    'molecular_core.py','molecular_adapters.py','chimera_minimization.py',
    'md_engine.py','md_analysis.py','md_config.py','md_cache.py','md_inputs.py','md_consensus.py',
    'md_residue_support.py','md_cofactor_support.py','md_torsion_support.py','processes.py')))


def current():
    value=dict(implementation=implementation_digest(),
               operations={name:operation_digest(name) for name in sorted(OPERATIONS)},
               preparation_files={name:compatible_processing_digest(file_digest(SOURCE_ROOT/'biomolexplorer'/name))
                                  for name in ADAPTER_FILES},
               raw_keyed={name:file_digest(SOURCE_ROOT/name) for name in RAW_KEYED})
    return value


class ProcessingIdentityTests(unittest.TestCase):
    def test_cache_identities_match_the_reviewed_snapshot(self):
        expected=json.loads(SNAPSHOT.read_text())
        found=current()
        moved=[f'{group}.{name}' for group in ('operations','preparation_files','raw_keyed')
               for name in sorted(set(expected[group])|set(found[group])) if expected[group].get(name)!=found[group].get(name)]
        if expected['implementation']!=found['implementation']:moved.insert(0,'implementation')
        self.assertEqual(moved,[],'Cache identities moved; audit them (see this module\'s docstring).')


if __name__=='__main__':
    print(json.dumps(current(),indent=2))
