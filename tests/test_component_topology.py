"""Bridges, articulations, diversity and threshold sensitivity (#94 · E5, E6)."""
import unittest

from rdkit import Chem

from biomolexplorer.component_profiles import profile,topology
from biomolexplorer.network_analysis import NetworkAnalysis
from biomolexplorer.network_thresholds import scale_of,sensitivity
from biomolexplorer.visualizations import graph_view
from caad.graph_results import build_graph,common_fragment
import pandas as pd


REFERENCE=[('Q1','Cc1ccc2ncccc2c1'),('Q2','COc1ccc2ncccc2c1'),('Q3','Nc1ccc2ncccc2c1'),
           ('B1','Cc1ccc(N)cc1'),('A1','CCCO'),('A2','CCCCO'),('Z1','c1ccsc1C')]
EDGES=[('Q1','Q2',.95),('Q2','Q3',.92),('Q1','Q3',.90),('Q3','B1',.75),('A1','A2',.85)]


def reference_model():
    dataset=pd.DataFrame(dict(molecule_chembl_id=[code for code,_ in REFERENCE],
        canonical_smiles=[smiles for _,smiles in REFERENCE]))
    edges=pd.DataFrame(EDGES,columns=['source','target','value'])
    model=graph_view(build_graph(dataset,edges),dataset,'Caso de referência')
    model['origin']={'kind':'fingerprints','metric':'Tanimoto','threshold':70}
    return model


class TopologyTests(unittest.TestCase):
    def test_the_bridge_that_joins_the_triangle_to_b1_is_counted_once(self):
        model=reference_model();analysis=NetworkAnalysis(model)
        first=sorted(analysis.components[0])
        self.assertEqual(first,['B1','Q1','Q2','Q3'])
        shape=topology(analysis.graph,set(first))
        # Q3–B1 is the only edge whose removal splits the component, and Q3 is
        # the only compound holding B1 to the quinoline triangle.
        self.assertEqual(shape['n_bridges'],1)
        self.assertEqual(shape['n_articulations'],1)
        self.assertAlmostEqual(shape['bridge_fraction'],.25)

    def test_a_pair_is_one_bridge_and_an_isolated_compound_has_no_topology(self):
        model=reference_model();analysis=NetworkAnalysis(model)
        pair=topology(analysis.graph,{'A1','A2'})
        self.assertEqual((pair['n_bridges'],pair['n_articulations']),(1,0))
        alone=topology(analysis.graph,{'Z1'})
        self.assertEqual((alone['n_bridges'],alone['n_articulations'],alone['bridge_fraction']),(None,None,None))

    def test_the_profile_reports_topology_and_scaffold_diversity_per_component(self):
        data=profile(reference_model())
        first,second,third=data['groups']
        self.assertEqual((first['n_bridges'],first['n_articulations']),(1,1))
        # Quinoline three times and toluidine once: two scaffolds in four compounds.
        self.assertAlmostEqual(first['scaffold_diversity'],.5)
        self.assertEqual((second['n_bridges'],second['n_articulations']),(1,0))
        # Both propanol and butanol are acyclic: no scaffold at all.
        self.assertEqual(second['scaffold_diversity'],0)
        self.assertIsNone(third['n_bridges'])

    def test_the_csv_export_carries_the_new_columns(self):
        from biomolexplorer.component_profiles import FIELDS,profile_csv
        for column in ('bridges','articulations','bridge_fraction','scaffold_diversity'):
            self.assertIn(column,FIELDS)
        content=profile_csv(profile(reference_model())).decode('utf-8-sig')
        header,first=content.splitlines()[:2]
        columns=dict(zip(header.split(','),first.split(',')))
        self.assertEqual(columns['bridges'],'1')
        self.assertEqual(columns['articulations'],'1')


class SensitivityTests(unittest.TestCase):
    def test_higher_thresholds_break_the_network_into_more_components(self):
        data=sensitivity(reference_model(),steps=(5,6,20,25))
        self.assertEqual(data['base'],70)
        self.assertTrue(data['recorded'])
        rows={row['step']:row for row in data['rows']}
        self.assertEqual((rows[0]['edges'],rows[0]['components'],rows[0]['largest']),(5,3,4))
        # The cut is inclusive, as the similarity engine's own is: Q3–B1 scores
        # exactly .75 and survives a threshold of 75%, leaving at 76%.
        self.assertEqual((rows[5]['edges'],rows[5]['components']),(5,3))
        self.assertEqual((rows[6]['edges'],rows[6]['components'],rows[6]['largest'],rows[6]['isolated']),(4,4,3,2))
        # At 90% the quinoline triangle is all that is left of the MCC.
        self.assertEqual((rows[20]['edges'],rows[20]['components'],rows[20]['largest'],rows[20]['isolated']),(3,5,3,4))
        self.assertEqual((rows[25]['edges'],rows[25]['isolated']),(1,5))
        for row in data['rows']:self.assertGreaterEqual(row['threshold'],70)

    def test_the_first_row_is_the_execution_and_no_lower_threshold_is_offered(self):
        data=sensitivity(reference_model())
        self.assertEqual(data['rows'][0]['step'],0)
        self.assertEqual(min(row['threshold'] for row in data['rows']),70)
        self.assertIn('não foram gravadas',data['notice'])

    def test_a_network_without_a_recorded_threshold_states_that_it_was_inferred(self):
        model=reference_model();model['origin']={'kind':'similarity','threshold':None}
        data=sensitivity(model)
        self.assertFalse(data['recorded'])
        self.assertEqual(data['base'],75)
        self.assertIn('não está registrado',data['notice'])

    def test_scores_are_read_as_fractions_or_as_percentages(self):
        self.assertEqual(scale_of([.95,.75]),100)
        self.assertEqual(scale_of([95,75]),1)
        self.assertEqual(scale_of([]),1)


class FragmentValenceTests(unittest.TestCase):
    """A cut stereocenter used to be written as a radical (#94 · E5)."""

    def test_a_cut_stereocenter_completes_its_valence_with_hydrogen(self):
        result=common_fragment(['C[C@H](N)c1ccccc1','NCc1ccccc1'])
        self.assertEqual(result['status'],'complete')
        self.assertEqual(result['smiles'],'NCc1ccccc1')
        molecule=Chem.MolFromSmiles(result['smiles'])
        self.assertIsNotNone(molecule)
        self.assertEqual(sum(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms()),0)

    def test_stereochemistry_supported_by_the_retained_atoms_is_preserved(self):
        result=common_fragment(['C[C@@H](O)[C@H](N)C','CC(O)C(N)C'])
        self.assertIn('@',result['smiles'])
        self.assertIsNotNone(Chem.MolFromSmiles(result['smiles']))
        geometry=common_fragment(['c1ccc(/C=C/C)cc1','c1ccc(/C=C/CO)cc1'])
        self.assertIn('/C=C/',geometry['smiles'])
        # Cis stays cis: the geometry is restored, not assumed.
        self.assertIn('/C=C\\',common_fragment(['c1ccc(/C=C\\C)cc1','c1ccc(/C=C\\CO)cc1'])['smiles'])

    def test_the_geometry_of_a_real_saved_network_is_no_longer_dropped(self):
        # Measured on the reference project: the fragment of this pair used to
        # be written without its E/Z, though both reference atoms survive.
        result=common_fragment(['C[n+]1c(/C=C/c2ccccc2)ccc2ccccc21','C[n+]1c(/C=C/c2ccc(O)cc2)ccc2ccccc21'])
        self.assertEqual(result['smiles'],'C[n+]1c(/C=C/c2ccccc2)ccc2ccccc21')

    def test_every_reference_fragment_is_a_parsable_structure(self):
        for smiles in ([code for _,code in REFERENCE[:4]],['CC(=O)Oc1ccccc1C(=O)O','CC(=O)Nc1ccccc1']):
            result=common_fragment(smiles)
            molecule=Chem.MolFromSmiles(result['smiles'])
            self.assertIsNotNone(molecule,result['smiles'])
            self.assertEqual(sum(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms()),0)

    def test_a_reference_that_yields_no_drawing_is_reported_without_crashing(self):
        """The drawing may fail where the query does not: never pass None on."""
        import threading
        from unittest.mock import patch
        from biomolexplorer.network_scaffolds import common
        pair=['CC(=O)Oc1ccccc1C(=O)O','CC(=O)Nc1ccccc1']
        with patch('caad.graph_results.fragment_molecule',return_value=None):
            saved=common_fragment(pair)
            interactive=common((('A',pair[0]),('B',pair[1])),5,10,threading.Event())
        self.assertEqual(saved['status'],'complete')
        self.assertTrue(saved['smarts']);self.assertFalse(saved['image']);self.assertFalse(saved['smiles'])
        self.assertEqual(interactive['status'],'unavailable')
        self.assertFalse(interactive['image']);self.assertIn('referência',interactive['notice'])


if __name__=='__main__':unittest.main()
