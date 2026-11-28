"""The signature model of ADR-004 and the compatibility rules for receptors.

PHASE-03 (#10): one test per incompatibility dimension, as the issue requires.
"""
import unittest

from biomolexplorer import cache_signature as signatures
from biomolexplorer import receptor_compatibility as rules

TOOLS={'chimera':'c'*64,'obabel':'o'*64}
OPTIONS={'receptor':{'remove_solvent':True,'remove_hydrogens':True,'add_hydrogens':True,
                     'minimize':True,'charge_type':'gas'},'cofactors':['HEM','ZN']}
FORMATS=('.dockprep.mol2','.noH.pdb','.dockprep.pdbqt')


def published(**changes):
    options={'receptor':dict(OPTIONS['receptor']),'cofactors':list(OPTIONS['cofactors'])}
    base=dict(source_digest='a'*64,chain='A',options=options,ph=7.4,tools=dict(TOOLS),
              formats=FORMATS,model=None)
    receptor=changes.pop('receptor',None)
    if receptor:base['options']['receptor'].update(receptor)
    base.update(changes)
    return rules.descriptor(**base)


class SignatureModelTests(unittest.TestCase):
    def test_the_signature_is_deterministic_and_covers_the_declared_components(self):
        fields=dict(operation='prepare_structures',operation_version='v1',
                    parameters={'charge_type':'gas'},inputs={'receptor':'a'*64},
                    tools=dict(TOOLS),implementation='i'*64,schema_version=2)
        first=signatures.signature(**fields)
        self.assertEqual(first,signatures.signature(**fields))
        self.assertEqual(len(first),64)
        for component in signatures.COMPONENTS:
            changed=dict(fields)
            changed[component]='changed' if not isinstance(fields[component],dict) else {'x':'y'}
            self.assertNotEqual(signatures.signature(**changed),first,component)

    def test_an_incomplete_signature_is_refused_instead_of_hashed(self):
        with self.assertRaises(ValueError):
            signatures.signature({'operation':'prepare_structures'})

    def test_a_path_does_not_enter_the_signature_but_its_content_does(self):
        first=signatures.components(operation='redocking',inputs={'receptor':'a'*64})
        second=signatures.components(operation='redocking',inputs={'receptor':'b'*64})
        self.assertNotEqual(signatures.signature(first),signatures.signature(second))
        self.assertEqual(signatures.difference(first,second),
            [{'component':'inputs','field':'receptor','available':'a'*64,'requested':'b'*64}])

    def test_the_difference_names_the_field_that_diverged(self):
        available=signatures.components(operation='prepare_structures',
            parameters={'charge_type':'gas','minimize':True},tools=dict(TOOLS))
        requested=signatures.components(operation='prepare_structures',
            parameters={'charge_type':'am1bcc','minimize':True},tools=dict(TOOLS))
        difference=signatures.difference(available,requested)
        self.assertEqual(difference,[{'component':'parameters','field':'charge_type',
                                      'available':'gas','requested':'am1bcc'}])
        self.assertIn('charge_type',signatures.describe(difference))
        self.assertIn('am1bcc',signatures.describe(difference))

    def test_canonical_serialization_refuses_a_value_that_is_not_a_number(self):
        with self.assertRaises(ValueError):signatures.canonical({'score':float('nan')})


class ReceptorCompatibilityTests(unittest.TestCase):
    def test_an_identical_request_is_compatible(self):
        decision=rules.evaluate(published(),published())
        self.assertTrue(decision['compatible'])
        self.assertEqual(decision['rejections'],[])
        self.assertEqual(rules.report(decision),'')

    def test_every_dimension_is_declared_with_a_label(self):
        self.assertEqual(sorted(rules.LABELS),sorted(name for name,_ in rules.DIMENSIONS))
        self.assertEqual(sorted(published()),sorted(name for name,_ in rules.DIMENSIONS))

    def _refused(self,**changes):
        decision=rules.evaluate(published(),published(**changes))
        self.assertFalse(decision['compatible'])
        self.assertEqual(len(decision['rejections']),1,decision['rejections'])
        return decision['rejections'][0]

    def test_a_different_source_structure_is_rejected(self):
        self.assertEqual(self._refused(source_digest='b'*64)['dimension'],'source_structure')

    def test_a_different_chain_is_rejected(self):
        self.assertEqual(self._refused(chain='B')['dimension'],'chain')

    def test_a_different_model_is_rejected(self):
        self.assertEqual(self._refused(model='2')['dimension'],'model')

    def test_retaining_the_solvent_is_rejected(self):
        rejection=self._refused(receptor={'remove_solvent':False})
        self.assertEqual(rejection['dimension'],'solvent')
        self.assertIn('águas',rejection['reason'])

    def test_different_cofactors_are_rejected(self):
        options={'receptor':dict(OPTIONS['receptor']),'cofactors':['HEM']}
        decision=rules.evaluate(published(),published(options=options))
        self.assertEqual([entry['dimension'] for entry in decision['rejections']],['cofactors'])

    def test_a_different_protonation_is_rejected(self):
        self.assertEqual(self._refused(receptor={'add_hydrogens':False})['dimension'],'protonation')

    def test_a_different_ph_is_rejected(self):
        self.assertEqual(self._refused(ph=6.5)['dimension'],'ph')

    def test_a_different_charge_model_is_rejected(self):
        rejection=self._refused(receptor={'charge_type':'am1bcc'})
        self.assertEqual(rejection['dimension'],'charge_model')
        self.assertIn('am1bcc',rejection['reason'])

    def test_a_different_minimization_is_rejected(self):
        self.assertEqual(self._refused(receptor={'minimize':False})['dimension'],'minimization')

    def test_a_different_preparation_tool_is_rejected(self):
        rejection=self._refused(tools={'chimera':'d'*64,'obabel':'o'*64})
        self.assertEqual(rejection['dimension'],'tools')

    def test_a_missing_output_format_is_rejected_and_a_surplus_is_not(self):
        rejection=self._refused(formats=('.dockprep.mol2','.noH.pdb','.dockprep.pdbqt','.dockprep.sph'))
        self.assertEqual(rejection['dimension'],'formats')
        self.assertIn('.dockprep.sph',rejection['reason'])
        # The published receptor carries more than the consumer asks for.
        decision=rules.evaluate(published(),published(formats=('.dockprep.mol2',)))
        self.assertTrue(decision['compatible'])

    def test_every_dimension_is_reported_when_more_than_one_diverges(self):
        options={'receptor':dict(OPTIONS['receptor'],charge_type='am1bcc'),'cofactors':['HEM']}
        decision=rules.evaluate(published(),published(chain='B',ph=6.5,options=options))
        self.assertEqual([entry['dimension'] for entry in decision['rejections']],
                         ['chain','cofactors','ph','charge_model'])
        account=rules.report(decision)
        for dimension in ('chain','cofactors','ph','charge_model'):
            self.assertIn(rules.LABELS[dimension],account)

    def test_a_receptor_published_without_a_descriptor_is_never_reused(self):
        decision=rules.evaluate(None,published())
        self.assertFalse(decision['compatible'])
        self.assertEqual(decision['rejections'][0]['dimension'],'descriptor')
        self.assertIn('não registra',decision['rejections'][0]['reason'])

    def test_a_dimension_the_request_omits_is_not_compared(self):
        request={key:value for key,value in published().items() if key!='ph'}
        self.assertTrue(rules.evaluate(published(ph=6.5),request)['compatible'])

    def test_each_consumer_declares_the_formats_it_needs(self):
        self.assertEqual(rules.required_formats('docking_vina'),('.dockprep.pdbqt',))
        self.assertIn('.dockprep.mol2',rules.required_formats('docking_dock6'))
        self.assertEqual(rules.required_formats('admet'),())


if __name__=='__main__':unittest.main()
