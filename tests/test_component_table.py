"""Component overview table of the graph explorer (#97)."""
import asyncio
import unittest
from types import SimpleNamespace
from unittest.mock import Mock

import networkx as nx
import pandas as pd

try:
    from biomolexplorer.ui.results_viewer import ResultsViewer
except ImportError:
    ResultsViewer=None
from biomolexplorer.visualizations import graph_view
from test_component_profiles import COMPOUNDS,EDGES,QUINOLINE
import test_graph_explorer as graphs


def reference_viewer():
    graph=nx.Graph();graph.add_nodes_from(COMPOUNDS);graph.add_weighted_edges_from(EDGES,weight='value')
    frame=pd.DataFrame({'molecule_chembl_id':list(COMPOUNDS),'canonical_smiles':list(COMPOUNDS.values())})
    async def call(function,*args,**kwargs):return function(*args,**kwargs)
    async def guard(action):return await action()
    async def noop(*args,**kwargs):pass
    ui=SimpleNamespace(token='token',current={'id':'project'},page=SimpleNamespace(width=1440,height=900,update=Mock(),show_dialog=Mock()),
        store=SimpleNamespace(project=lambda *args:None),call=call,guard=guard,notify=Mock(),picker=SimpleNamespace(save_file=noop))
    view=ResultsViewer(ui,'project',graph_view(graph,frame,'Referência'));view.build()
    view.viewer.reset=noop;view.viewer.pan=noop
    return view


@unittest.skipIf(ResultsViewer is None,'Install ui extra')
class ComponentTableTests(unittest.TestCase):
    def setUp(self):
        self.view=reference_viewer();self.table=self.view.explorer.components

    def ids(self):return [row['id'] for row in self.table.rows()]

    def test_the_tab_explains_and_calculates_on_request(self):
        explorer=self.view.explorer
        self.assertEqual(explorer.tabs.length,6);self.assertEqual(len(explorer.sections),6)
        self.assertIsNone(self.table.data);self.assertEqual(self.table.body.controls,[self.table.load_button])
        asyncio.run(self.table.calculate())
        self.assertEqual(self.ids(),[1,2])
        first=self.table.rows()[0]
        self.assertEqual((first['n'],first['edges'],first['scaffold'],first['support']),(4,4,QUINOLINE,.75))
        table=self.table.body.controls[0].controls[0]
        def cell(row,label):
            # Columns are read by their heading: the table gained topology and
            # diversity columns in #94 · E6.
            position=next(i for i,column in enumerate(table.columns) if column.label.value==label)
            return table.rows[row].cells[position].content.value
        self.assertEqual(cell(0,'Suporte'),'3/4 (75%) · predominante')
        self.assertEqual(cell(1,'Scaffold mais frequente'),'acíclicos')
        # Actions stay on screen by default; topology is shown on request.
        self.assertEqual([column.label.value for column in table.columns][-1],'Ações')
        self.assertNotIn('Pontes',[column.label.value for column in table.columns])
        self.table.topology.value=True;self.table.refresh()
        table=self.table.body.controls[0].controls[0]
        self.assertEqual((cell(0,'Pontes'),cell(0,'Articulações'),cell(0,'Diversidade')),('1','1','0.50'))
        self.assertEqual([column.label.value for column in table.columns][-1],'Ações')

    def test_isolates_search_and_sorting(self):
        asyncio.run(self.table.calculate())
        self.table.isolated.value=True;self.assertEqual(self.ids(),[1,2,3])
        self.table.query.value='z1';self.assertEqual(self.ids(),[3])
        self.table.query.value=QUINOLINE[:6];self.assertEqual(self.ids(),[1])
        self.table.query.value='C2';self.assertEqual(self.ids(),[2])
        self.table.query.value=''
        self.table.sorting.key='acyclic';self.table.sorting.ascending=False
        self.assertEqual(self.ids()[0],2)

    def test_mcc_shows_its_component(self):
        asyncio.run(self.table.calculate())
        asyncio.run(self.view.change_mode(SimpleNamespace(control=SimpleNamespace(value='mcc'))))
        self.assertEqual(self.ids(),[1]);self.assertIn('MCC',self.table.caption.value)

    def test_table_network_and_selection_are_linked(self):
        asyncio.run(self.table.calculate())
        explorer=self.view.explorer;explorer.tabs.selected_index=5;explorer.switch_tab()
        asyncio.run(self.table.show_in_network(2))
        self.assertEqual((self.view.component_id,explorer.tabs.selected_index),(2,0))
        self.assertEqual(set(self.view.points),{'A1','A2'})
        asyncio.run(self.view.select('A2'));asyncio.run(self.table.selected_component())
        self.assertEqual(self.table.highlighted,2)
        asyncio.run(self.view.explorer.reset_filters());asyncio.run(self.view.select('Z1'))
        asyncio.run(self.table.selected_component())
        self.assertEqual(self.table.highlighted,3);self.assertTrue(self.table.isolated.value)

    def test_threshold_sensitivity_is_calculated_on_request(self):
        self.assertEqual(self.table.sensitivity.controls,[])
        asyncio.run(self.table.calculate_sensitivity())
        table=self.table.sensitivity.controls[0].controls[0]
        self.assertEqual([column.label.value for column in table.columns],
            ['Limiar','Arestas','Componentes','Maior componente','Isolados'])
        # The reference network records no threshold, so the first row states
        # the lowest score present and says the value was inferred.
        self.assertIn('execução',table.rows[0].cells[0].content.value)
        self.assertEqual(len(table.rows),5)
        self.assertIn('não foram gravadas',self.table.sensitivity.controls[1].value)

    def test_structures_and_mcs_open_on_request(self):
        asyncio.run(self.table.calculate())
        asyncio.run(self.table.structures(1))
        dialog=self.view.ui.page.show_dialog.call_args[0][0]
        texts=[getattr(c,'value','') for c in dialog.content.content.controls]
        self.assertIn(QUINOLINE,texts)
        asyncio.run(self.table.mcs(1))
        dialog=self.view.ui.page.show_dialog.call_args[0][0]
        texts=[getattr(c,'value','') for c in dialog.content.content.controls]
        self.assertIn('c1ccccc1',texts)


@unittest.skipIf(graphs.StageResults is None,'Install ui extra')
class SavedComponentTableTests(unittest.TestCase):
    setUp=graphs.GraphProvenanceTests.setUp
    tearDown=graphs.GraphProvenanceTests.tearDown
    resolve=graphs.GraphProvenanceTests.resolve
    fixture_run=graphs.GraphProvenanceTests.fixture_run
    ui=graphs.GraphProvenanceTests.ui

    def test_a_saved_result_reads_the_cached_profile(self):
        stage=self.fixture_run();results=graphs.StageResults(self.ui(),self.pid,self.rid,stage,True)
        asyncio.run(results.load());table=results.child.explorer.components
        asyncio.run(table.calculate())
        self.assertTrue(table.data['source_sha256'])
        self.assertEqual([row['id'] for row in table.rows()],[1])
        self.assertTrue(any(self.root.joinpath('.biomolexplorer/cache/views').rglob('*.view')))


if __name__=='__main__':unittest.main()
