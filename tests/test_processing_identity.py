"""A change to code that a cache key reads must be a decision, not a side effect.

Stage keys carry ``operation_digest`` and ``implementation_digest``, and the
ligand-preparation key carries a digest per adapter file.  Any edit to a file
in those closures moves them, and every result computed before stops being
reusable, even when the edit changes no science.  The platform's answer is an
audited alias in ``resources/processing_compatibility.json``.

Other checkpoint keys hash source files directly, with no alias: editing one
of ``RAW_KEYED`` invalidates those checkpoints by design.

When this test fails, either the edit changes the computation (update
``fixtures/processing_identity.json`` and say so in the change), or it does
not (add an audited alias, as the ``audit_*`` entries of
``processing_compatibility.json`` do, and keep the snapshot).

An alias used to state less than it appeared to.  It maps the digest the
installed code *computes*, while a result stores the literal identity of the
code that produced it, and that literal was compared raw: a result of a
superseded identity reached nothing, however many audits declared it
compatible.  PHASE-04 to PHASE-07 moved eight identities with no audit at all,
and twenty-eight alias targets had been left behind by later audits (#42).
The three invariants below are what makes an alias mean what it says:
``compatible_processing_digest`` resolves exactly one hop, so the map must stay
flat; both sides of every audit entry must resolve to the same identity; and a
result of an audited earlier identity must reproduce its own key and be
adopted.

One digest can be the identity of several operations at once, because their
import closures are the same files, and such a value cannot be aliased in a map
indexed by the digest alone -- it would have to name several canonicals.  That
is why ``operation_aliases`` exists (#78): the same invariants hold inside it,
per operation, and an entry there must apply to its own operation and to no
other.
"""
import copy
import json
from pathlib import Path
import unittest

from biomolexplorer.operations import OPERATIONS
from biomolexplorer.paths import SOURCE_ROOT
from biomolexplorer.stage_cache import (audited_identity, compatible_processing_digest, file_digest,
                                        implementation_digest, operation_digest)
import test_pipeline_execution as execution

SNAPSHOT=Path(__file__).with_name('fixtures')/'processing_identity.json'
COMPATIBILITY=SOURCE_ROOT/'biomolexplorer'/'resources'/'processing_compatibility.json'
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


def audited_pairs(document):
    """Every ``(section, operation, current, previous)`` an ``audit_*`` records."""
    for section,value in document.items():
        if section=='aliases' or not isinstance(value,(list,dict)):continue
        for entry in (value if isinstance(value,list) else value.get('entries') or ()):
            if isinstance(entry,dict) and entry.get('current') and entry.get('previous'):
                yield section,entry.get('operation'),entry['current'],entry['previous']


class ProcessingIdentityTests(unittest.TestCase):
    def test_cache_identities_match_the_reviewed_snapshot(self):
        expected=json.loads(SNAPSHOT.read_text())
        found=current()
        moved=[f'{group}.{name}' for group in ('operations','preparation_files','raw_keyed')
               for name in sorted(set(expected[group])|set(found[group])) if expected[group].get(name)!=found[group].get(name)]
        if expected['implementation']!=found['implementation']:moved.insert(0,'implementation')
        self.assertEqual(moved,[],'Cache identities moved; audit them (see this module\'s docstring).')

    def test_the_alias_map_is_flat(self):
        aliases=json.loads(COMPATIBILITY.read_text())['aliases']
        # compatible_processing_digest resolves one hop, so a target that is
        # itself a key leaves every alias behind it short of the canonical --
        # the failure #42 found. Re-point those keys, do not chain them.
        self.assertEqual([key[:12] for key,value in aliases.items() if value in aliases],[])
        self.assertEqual([key[:12] for key,value in aliases.items() if key==value],[])

    def test_both_sides_of_every_audited_entry_resolve_to_one_identity(self):
        document=json.loads(COMPATIBILITY.read_text())
        pairs=list(audited_pairs(document))
        self.assertGreater(len(pairs),200,'As entradas de audit desapareceram do arquivo.')
        # The operation is part of the question since #78: a value several
        # operations shared is resolved by the qualified section, which knows
        # which of them the audit is about.
        unreachable=[f'{section}.{operation}:{previous[:12]}' for section,operation,now,previous in pairs
                     if compatible_processing_digest(now,operation)!=compatible_processing_digest(previous,operation)]
        self.assertEqual(unreachable,[],'Um audit declara compatível uma identidade que o mapa não alcança.')

    def test_the_qualified_section_is_flat_and_reaches_the_installed_identity(self):
        document=json.loads(COMPATIBILITY.read_text())
        qualified=document['operation_aliases']
        self.assertTrue(qualified,'A seção qualificada desapareceu do arquivo.')
        for operation,entries in sorted(qualified.items()):
            self.assertIn(operation,OPERATIONS,'Uma seção nomeia uma operação que não existe.')
            canonical=operation_digest(operation)
            # The same one-hop rule as the flat map, inside each section.
            self.assertEqual([key[:12] for key,value in entries.items() if value in entries],[],operation)
            self.assertEqual([key[:12] for key,value in entries.items() if key==value],[],operation)
            self.assertEqual(sorted({value[:12] for value in entries.values()}),[canonical[:12]],
                             'Toda entrada qualificada aponta para a identidade instalada da sua operação.')

    def test_a_qualified_alias_applies_to_its_operation_and_to_no_other(self):
        document=json.loads(COMPATIBILITY.read_text())
        flat=document['aliases']
        shared=[(operation,value) for operation,entries in document['operation_aliases'].items()
                for value in entries if value not in flat]
        self.assertTrue(shared,'Nenhuma entrada qualificada para testar.')
        for operation,value in shared:
            self.assertEqual(compatible_processing_digest(value,operation),operation_digest(operation))
            # Without the operation, and for any other operation, the value is
            # not claimed by anyone: that is the whole point of the section.
            self.assertEqual(compatible_processing_digest(value),value)
            for other in sorted(set(OPERATIONS)-{operation}):
                if value in document['operation_aliases'].get(other,{}):continue
                self.assertEqual(compatible_processing_digest(value,other),value,
                                 f'{value[:12]} vazou de {operation} para {other}.')
                self.assertIsNone(audited_identity(other,value),
                                  f'{other} adotaria um resultado auditado só para {operation}.')

    def test_an_audited_earlier_identity_is_recognized_and_an_unaudited_one_is_not(self):
        document=json.loads(COMPATIBILITY.read_text())
        previous={operation:value for _,operation,_,value in audited_pairs(document)
                  if operation in OPERATIONS and value!=operation_digest(operation)
                  and compatible_processing_digest(value,operation)==operation_digest(operation)}
        self.assertTrue(previous,'Nenhuma identidade anterior auditada para testar.')
        for operation,value in sorted(previous.items()):
            self.assertEqual(audited_identity(operation,value),value)
            self.assertIsNone(audited_identity(operation,operation_digest(operation)),
                              'A identidade corrente não é algo a reconciliar.')
            self.assertIsNone(audited_identity(operation,'0'*64),
                              'Uma identidade sem alias auditado deve forçar o recálculo.')
        self.assertIsNone(audited_identity('docking_vina',None))

    def test_the_recorded_identity_is_the_only_part_of_the_key_it_changes(self):
        from biomolexplorer.stage_cache import stage_configuration
        stage={'operation':'docking_vina','parameters':{'exhaustiveness':8},'bindings':{}}
        default=stage_configuration(stage,stage['parameters'],{},'software:/usr/bin/python3')
        recorded=stage_configuration(stage,stage['parameters'],{},'software:/usr/bin/python3',
                                     processing_version='0'*64)
        self.assertEqual(default['processing_version'],operation_digest('docking_vina'))
        self.assertEqual(recorded['processing_version'],'0'*64)
        self.assertEqual({key:value for key,value in default.items() if key!='processing_version'},
                         {key:value for key,value in recorded.items() if key!='processing_version'})


class AuditedAdoptionTests(unittest.TestCase):
    """A result of an audited earlier identity is adopted, hashes verified."""

    setUp=execution.PipelineExecutionTests.setUp
    tearDown=execution.PipelineExecutionTests.tearDown
    save=execution.PipelineExecutionTests.save

    def _earlier_identity(self,operation):
        document=json.loads(COMPATIBILITY.read_text())
        for _,name,_,previous in audited_pairs(document):
            # It has to be a *different* identity, or the test proves nothing.
            if (name==operation and previous!=operation_digest(operation)
                    and compatible_processing_digest(previous,operation)==operation_digest(operation)):
                return previous
        raise unittest.SkipTest('Nenhuma identidade anterior auditada para '+operation)

    def test_a_stage_of_an_earlier_audited_identity_is_adopted_and_its_bytes_verified(self):
        import json as encoder
        import time
        from uuid import uuid4
        from biomolexplorer.catalog import new_stage
        from biomolexplorer.pipeline import PipelineService
        from biomolexplorer.stage_cache import artifact_manifest
        import test_docking_completed_reuse as reuse

        earlier=self._earlier_identity('docking_vina')
        root=self.store.project_dir(self.project_id)
        stage=new_stage('docking_vina')
        entry,dataset=reuse.completed(root/'vina','vina')
        receptors=root/'receptors';receptors.mkdir()
        receptor=receptors/'receptor.pdb';receptor.write_text('receptor bytes')
        stage['parameters'].update(base_input_path=str(receptors),target='Target',
                                   base_selected_mols=str(dataset.parent),mol_filename='input')
        self.save([stage])
        files={'base_input_path':[str(receptor)],'base_selected_mols':[str(dataset)]}
        entry.update(id=stage['id'],name=stage['name'],configuration=copy.deepcopy(stage),
                     input_files=files,finished_at=time.time(),cache_key='key-'+stage['id'],
                     input_manifest={'selected:'+field:list(artifact_manifest(paths).items())
                                     for field,paths in files.items()},
                     # Produced when that identity was the installed one.
                     processing_version=earlier,producer_software='software')
        run_id=uuid4().hex
        with self.store.connect() as db:
            db.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,?)',
                       (run_id,self.project_id,self.store.user(self.token)['id'],'succeeded',
                        encoder.dumps([entry]),time.time(),time.time(),None))
        service=object.__new__(PipelineService);service.store=self.store
        user_id=self.store.user(self.token)['id']
        cached=service._cached_stage(self.project_id,user_id,stage,'key-'+stage['id'],'software')
        self.assertIsNotNone(cached,'Um resultado de identidade anterior auditada deve ser adotado.')
        self.assertEqual(cached['processing_version'],earlier)
        # The adoption is only worth anything if the bytes are the recorded ones.
        self.assertEqual(artifact_manifest(cached['artifacts']),cached['artifact_manifest'])
        self.assertEqual(set(cached['artifact_manifest']),
                         {str(Path(path).resolve()) for path in cached['artifacts']})

        entry['processing_version']='0'*64
        with self.store.connect() as db:
            db.execute('UPDATE runs SET stages=? WHERE id=?',(encoder.dumps([entry]),run_id))
        self.assertIsNone(service._cached_stage(self.project_id,user_id,stage,'key-'+stage['id'],'software'),
                          'Sem alias auditado, a etapa tem de ser recalculada.')


if __name__=='__main__':
    print(json.dumps(current(),indent=2))
