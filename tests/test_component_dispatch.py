"""A graph component can be sent downstream as docking or ADMET input."""
import copy
from pathlib import Path
import unittest

import pandas as pd

from biomolexplorer.catalog import new_stage
from biomolexplorer.pipeline import PipelineService
from biomolexplorer.selection_views import carries_group,group_filter,row_matches
from biomolexplorer.semantic_references import parse_selection,selection_text,validate_selection
import test_graph_subset_exports as subsets


class ComponentSelectionTests(unittest.TestCase):
    def test_a_component_filter_reads_the_column_not_the_compound_codes(self):
        row={'molecule_chembl_id':'D','canonical_smiles':'CCN','graph_component':2}
        self.assertTrue(row_matches(row,{'component_id':'2'}))
        self.assertFalse(row_matches(row,{'component_id':'1'}))
        # Pandas types a column with gaps as float; the number is the same.
        self.assertTrue(row_matches({**row,'graph_component':2.0},{'component_id':2}))
        self.assertTrue(row_matches(row,{'component_id':'2','entity_ids':['D']}))
        self.assertFalse(row_matches(row,{'component_id':'2','entity_ids':['E']}))

    def test_a_legacy_community_filter_still_reaches_the_component_column(self):
        self.assertTrue(row_matches({'molecule_chembl_id':'D','graph_component':2},{'community_id':'2'}))
        self.assertTrue(row_matches({'molecule_chembl_id':'D','community':'7'},{'community_id':7}))

    def test_the_component_is_written_as_its_number_in_the_network(self):
        self.assertEqual(parse_selection('component:2'),{'component_id':'2'})
        self.assertEqual(parse_selection('C3'),{'entity_ids':['C3']})
        self.assertEqual(parse_selection('component:C3'),{'component_id':'3'})
        self.assertEqual(parse_selection('componente:4'),{'component_id':'4'})
        self.assertEqual(selection_text({'component_id':'2'}),'component:2')
        self.assertEqual(parse_selection(selection_text({'component_id':'2'})),{'component_id':'2'})
        for invalid in ('component:zero','component:0','component:-1','component:1.5'):
            with self.assertRaises(ValueError):parse_selection(invalid)
        with self.assertRaises(ValueError):validate_selection({'component_id':'x'})

    def test_only_a_table_with_the_component_column_can_serve_the_filter(self):
        self.assertIsNone(group_filter({'entity_ids':['D']}))
        self.assertEqual(group_filter({'component_id':'2'}),'component_id')


class ComponentDispatchTests(subsets.GraphSubsetExportTests):
    """The same selection reaches a docking and a property-prediction block."""

    def service(self):
        service=PipelineService(self.store)
        self.addCleanup(service.close)
        return service

    def materialize(self,service,operation,field,artifacts,producer_id,selector,selection=None):
        stage=new_stage(operation)
        ref={'stage':producer_id,'selector':selector}
        if selection:ref['selection']=selection
        folder,name,paths=service._materialize_inputs(self.project_id,stage,field,[ref],{producer_id:artifacts})
        table=folder/(name if name.endswith('.csv') else name+'.csv')
        return sorted(pd.read_csv(table,dtype={'molecule_chembl_id':str})['molecule_chembl_id']),paths

    def test_a_component_is_materialized_for_docking_and_for_admet(self):
        output,models=self.generate()
        model=models[0];producer=new_stage('graphs')
        artifacts=[str(p) for p in output.rglob('*') if p.is_file()]
        membership={n['id']:n['properties']['component'] for n in model['nodes']}
        second=sorted(code for code,component in membership.items() if component==2)
        self.assertEqual(second,['D','E'])
        full='Molecules/'+model['analysis_id']+'__full_graph.csv'
        service=self.service()
        for operation,field in (('docking_vina','base_selected_mols'),('admet','base_input_path')):
            for selector in (full,'auto'):
                codes,_=self.materialize(service,operation,field,artifacts,producer['id'],selector,{'component_id':'2'})
                self.assertEqual(codes,second,(operation,selector))
        # Without a selection the whole upstream table is still delivered.
        codes,_=self.materialize(service,'docking_vina','base_selected_mols',artifacts,producer['id'],full)
        self.assertEqual(codes,sorted(membership))

    def test_two_components_of_one_table_do_not_share_an_input_cache_entry(self):
        output,models=self.generate()
        model=models[0];producer=new_stage('graphs')
        artifacts=[str(p) for p in output.rglob('*') if p.is_file()]
        full='Molecules/'+model['analysis_id']+'__full_graph.csv'
        service=self.service()
        first,_=self.materialize(service,'docking_vina','base_selected_mols',artifacts,producer['id'],full,{'component_id':'1'})
        second,_=self.materialize(service,'docking_vina','base_selected_mols',artifacts,producer['id'],full,{'component_id':'2'})
        self.assertEqual(first,['001','B','C'])
        self.assertEqual(second,['D','E'])

    def test_a_result_without_the_component_column_is_refused_with_guidance(self):
        output,_=self.generate()
        producer=new_stage('graphs')
        artifacts=[str(p) for p in output.rglob('*') if p.is_file()]
        service=self.service()
        with self.assertRaises(ValueError) as error:
            self.materialize(service,'admet','base_input_path',artifacts,producer['id'],
                'Molecules/molecules.csv',{'component_id':'2'})
        self.assertIn('grafo completo',str(error.exception))
        self.assertFalse(carries_group(output/'Molecules/molecules.csv',{'component_id':'2'}))

    def test_an_absent_component_is_refused_instead_of_sending_every_compound(self):
        output,models=self.generate()
        producer=new_stage('graphs')
        artifacts=[str(p) for p in output.rglob('*') if p.is_file()]
        full='Molecules/'+models[0]['analysis_id']+'__full_graph.csv'
        service=self.service()
        with self.assertRaises(ValueError):
            self.materialize(service,'docking_vina','base_selected_mols',artifacts,producer['id'],full,{'component_id':'99'})

    def test_selecting_a_component_means_the_block_needs_no_curation(self):
        from biomolexplorer.pipeline import requires_curation
        producer=new_stage('graphs');stage=new_stage('admet')
        stage['bindings']['base_input_path']={'stage':producer['id'],'selector':'auto','selection':{'component_id':'2'}}
        self.assertFalse(requires_curation(stage))

    test_full_graph_is_the_single_indexed_component_source=None
    test_docking_picker_identifies_scopes_and_materializes_only_selected_subset=None
    test_result_labels_preserve_origin_and_expose_component_number=None


class MCCTieTests(unittest.TestCase):
    """The viewer warns when component 1 was chosen among equals."""

    def notice(self,sizes):
        from biomolexplorer.ui.component_table import ComponentTable
        table=ComponentTable.__new__(ComponentTable)
        table.data={'groups':[{'n':size} for size in sizes]}
        return ComponentTable.tie_notice(table)

    def test_a_tie_in_the_largest_component_is_reported_with_its_size(self):
        notice=self.notice([4,4,2,1])
        self.assertIn('2 componentes',notice)
        self.assertIn('4 compostos',notice)

    def test_a_single_largest_component_and_isolated_nodes_produce_no_warning(self):
        self.assertEqual(self.notice([4,2,1,1]),'')
        self.assertEqual(self.notice([1,1,1]),'')
        self.assertEqual(self.notice([]),'')


if __name__=='__main__':unittest.main()
