"""Chemical profile of each component of a saved network (#96)."""
import asyncio
import csv
import hashlib
import io
import json
import threading
import time
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from biomolexplorer import component_profiles as profiles
from biomolexplorer.network_analysis import NetworkAnalysis
from biomolexplorer.result_files import ResultFiles
from biomolexplorer.workspace import AccessDenied
import test_graph_explorer as graphs

QUINOLINE='c1ccc2ncccc2c1'
# The reference case of #94.
COMPOUNDS=dict(Q1='Cc1ccc2ncccc2c1',Q2='COc1ccc2ncccc2c1',Q3='Nc1ccc2ncccc2c1',B1='Cc1ccc(N)cc1',A1='CCCO',A2='CCCCO',Z1='c1ccsc1C')
EDGES=[('Q1','Q2',.82),('Q2','Q3',.80),('Q1','Q3',.78),('Q3','B1',.71),('A1','A2',.75)]


def network(compounds,edges=()):
    return dict(nodes=[dict(id=k,properties={} if v is None else dict(canonical_smiles=v)) for k,v in compounds.items()],
        edges=[dict(source=a,target=b,value=v) for a,b,v in edges])


def single(*smiles):
    """The profile of one component: a chain of the given compounds."""
    ids=[f'M{i}' for i in range(len(smiles))]
    return profiles.profile(network(dict(zip(ids,smiles)),[(a,b,.8) for a,b in zip(ids,ids[1:])]))['groups'][0]


class ProfileTests(unittest.TestCase):
    def test_reference_case(self):
        data=profiles.profile(network(COMPOUNDS,EDGES));first,second,third=data['groups']
        self.assertEqual((first['id'],first['status'],first['members'],first['n'],first['n_valid'],first['n_acyclic'],first['edges']),
            (1,'complete',['B1','Q1','Q2','Q3'],4,4,0,4))
        self.assertEqual(first['top_scaffolds'],[dict(smiles=QUINOLINE,count=3,support=.75,predominant=True)])
        self.assertEqual((second['status'],second['n_acyclic'],second['top_scaffolds']),('complete',2,[]))
        self.assertEqual((third['status'],third['members'],third['top_scaffolds']),('not_applicable',['Z1'],[]))
        self.assertEqual(data['totals'],dict(n=7,n_valid=7,n_invalid=0,n_missing=0,n_acyclic=2,n_mixtures=0,edges=5,components=3))

    def test_the_reference_mcs_is_not_the_frequent_scaffold(self):
        result=profiles.component_mcs(network(COMPOUNDS,EDGES),1,10,500,threading.Event())
        self.assertEqual((result['status'],result['atoms'],result['coverage'],result['smiles']),('complete',6,1.0,'c1ccccc1'))

    def test_ties_are_all_listed(self):
        group=single('Cc1ccccc1','CCc1ccccc1','Cc1ccncc1','CCc1ccncc1')
        self.assertEqual([(s['smiles'],s['count'],s['predominant']) for s in group['top_scaffolds']],
            [('c1ccccc1',2,False),('c1ccncc1',2,False)])

    def test_predominant_needs_more_than_half_of_three_compounds(self):
        self.assertFalse(single('Cc1ccccc1','CCc1ccccc1')['top_scaffolds'][0]['predominant'])
        self.assertFalse(single('Cc1ccccc1','CCc1ccccc1','CCO','CCCO')['top_scaffolds'][0]['predominant'])
        self.assertTrue(single('Cc1ccccc1','CCc1ccccc1','CCO')['top_scaffolds'][0]['predominant'])

    def test_salts_use_the_largest_fragment_and_are_counted(self):
        group=single('Cl.Cc1ccccc1','CCc1ccccc1.OC1CC1','CCc1ccccc1')
        self.assertEqual((group['n_mixtures'],group['top_scaffolds'][0]['smiles'],group['top_scaffolds'][0]['count']),(2,'c1ccccc1',3))

    def test_the_fragment_of_a_mixture_does_not_depend_on_its_order(self):
        self.assertEqual(profiles.structure('c1ccncc1.c1ccccc1'),profiles.structure('c1ccccc1.c1ccncc1'))

    def test_acyclic_compounds_stay_in_the_denominator(self):
        group=single('Cc1ccccc1','CCO','CCCO','CCCCO')
        self.assertEqual((group['n_acyclic'],group['top_scaffolds'][0]['support']),(3,.25))

    def test_unreadable_structures_leave_the_denominator_and_are_visible(self):
        group=single('Cc1ccccc1','CCc1ccccc1','CCO','not a smiles',None)
        self.assertEqual((group['status'],group['n'],group['n_valid'],group['n_invalid'],group['n_missing']),('partial',5,3,1,1))
        self.assertAlmostEqual(group['top_scaffolds'][0]['support'],2/3)

    def test_a_network_without_a_compound_table(self):
        group=single(None,None,None)
        self.assertEqual((group['status'],group['n_missing'],group['top_scaffolds']),('missing_structures',3,[]))

    def test_enantiomers_share_a_scaffold(self):
        group=single('C[C@H]1CCCO1','C[C@@H]1CCCO1','O=C1C[C@@H]2CC[C@H]1C2','O=C1C[C@H]2CC[C@@H]1C2')
        self.assertEqual([s['count'] for s in group['top_scaffolds']],[2,2])

    def test_components_keep_the_numbers_of_the_viewer(self):
        model=network(COMPOUNDS,EDGES)
        self.assertEqual([g['members'] for g in profiles.profile(model)['groups']],
            [sorted(c) for c in NetworkAnalysis(model).components])

    def test_progress_and_interruption(self):
        seen=[];profiles.profile(network(COMPOUNDS,EDGES),lambda *v:seen.append(v))
        self.assertEqual((seen[0],seen[-1]),((0,7),(7,7)))
        cancelled=threading.Event()
        model=network({f'M{i}':'C'*(1+i%9) for i in range(1000)})
        seen=[]
        def stop(done,total):seen.append(done);cancelled.set()
        with self.assertRaises(profiles.ProfileCancelled):profiles.profile(model,stop,cancelled)
        self.assertEqual(seen,[0])

    def test_mcs_never_drops_a_compound(self):
        model=network(dict(A='Cc1ccccc1',B=None),[('A','B',.8)])
        self.assertEqual(profiles.component_mcs(model,1,10,500,threading.Event())['status'],'unavailable')
        with self.assertRaises(ValueError):profiles.component_mcs(model,9,10,500,threading.Event())

    def test_csv(self):
        rows=list(csv.DictReader(io.StringIO(profiles.profile_csv(profiles.profile(network(COMPOUNDS,EDGES))).decode('utf-8-sig'))))
        self.assertEqual(len(rows),3)
        self.assertEqual((rows[0]['top_scaffolds'],rows[0]['support_text'],rows[0]['predominant'],rows[0]['method']),
            (QUINOLINE,'3/4 (75%)','True','murcko_frequency'))
        self.assertEqual((rows[2]['status'],rows[2]['support_text']),('not_applicable',''))


class SavedProfileTests(unittest.TestCase):
    setUp=graphs.GraphProvenanceTests.setUp
    tearDown=graphs.GraphProvenanceTests.tearDown
    resolve=graphs.GraphProvenanceTests.resolve
    fixture_run=graphs.GraphProvenanceTests.fixture_run
    ui=graphs.GraphProvenanceTests.ui

    def opened(self):
        self.stage=self.fixture_run();self.service=ResultFiles(self.store)
        path=self.service.graph_datasets(self.token,self.pid,self.rid,self.stage['id'])[0]['path']
        return self.token,self.pid,self.rid,self.stage['id'],path

    def test_a_saved_project_opens_without_touching_its_artifacts(self):
        args=self.opened()
        def state():return {p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in self.stage['artifacts']}
        before=state();data=self.service.graph_profile(*args)
        self.assertEqual(data['source_sha256'],hashlib.sha256(Path(args[-1]).read_bytes()).hexdigest())
        self.assertEqual(data['groups'][0]['members'],['A','B'])
        # The cached view answers the second time; both exports derive from it.
        with patch('biomolexplorer.component_profiles.profile',side_effect=AssertionError('recalculated')):
            self.assertEqual(self.service.graph_profile(*args),data)
            self.assertEqual(json.loads(self.service.graph_profile_export(*args,'json')),data)
            self.assertIn(b'murcko_frequency',self.service.graph_profile_export(*args,'csv'))
        self.assertEqual(state(),before)

    def test_access_is_checked_before_the_cache(self):
        args=self.opened();self.service.graph_profile(*args)
        guest=self.store.register('Other','other@graphs.org','other-password')
        with self.assertRaises(AccessDenied):self.service.graph_profile(guest,*args[1:])
        for call in (self.service.graph_profile,lambda *a:self.service.graph_component_mcs(*a,1)):
            with self.assertRaises(AccessDenied):call(*args[:-1],str(self.c))

    def test_an_interrupted_profile_is_not_cached(self):
        args=self.opened();cancelled=threading.Event();cancelled.set()
        with self.assertRaises(profiles.ProfileCancelled):self.service.graph_profile(*args,cancelled=cancelled)
        self.assertEqual(self.service.graph_profile(*args)['totals']['components'],2)

    def test_the_mcs_of_a_component_is_cached(self):
        args=self.opened();first=self.service.graph_component_mcs(*args,1)
        self.assertEqual((first['component'],first['ids'],first['status']),(1,['A','B'],'complete'))
        with patch('biomolexplorer.component_profiles.component_mcs',side_effect=AssertionError('recalculated')):
            self.assertEqual(self.service.graph_component_mcs(*args,1),first)

    @unittest.skipIf(graphs.StageResults is None,'Install ui extra')
    def test_the_results_screen_downloads_and_interrupts(self):
        stage=self.fixture_run();ui=self.ui();results=graphs.StageResults(ui,self.pid,self.rid,stage,True)
        async def call(function,*args,**kwargs):return await asyncio.to_thread(function,*args,**kwargs)
        async def download():
            await results.load()
            for button in results.child.actions[-2:]:await button.on_click(None)
            ui.call=call
            def slow(*args):
                progress,cancelled=args[-2:];progress(3,10)
                while not cancelled.is_set():time.sleep(.01)
                raise profiles.ProfileCancelled
            results.service=SimpleNamespace(graph_profile_export=slow)
            async def interrupt():
                splash=None
                for _ in range(100):
                    await asyncio.sleep(.02);splash=getattr(ui,'_configuration_loading',None)
                    if splash and splash.dialog and splash.dialog.actions and splash.description.value.startswith('Compostos analisados: 3 de 10'):break
                self.assertEqual(splash.description.value,'Compostos analisados: 3 de 10.')
                splash.dialog.actions[0].on_click(None)
            outcome,_=await asyncio.gather(results.component_profile('x','csv',lambda:True),interrupt())
            self.assertIsNone(outcome);self.assertFalse(ui._configuration_loading.dialog.open)
        asyncio.run(download())
        self.assertEqual([s['file_name'].rsplit('.',1)[1] for s in ui.saved],['csv','json'])
        self.assertEqual(json.loads(ui.saved[1]['src_bytes'])['grouping'],'component')


if __name__=='__main__':unittest.main()
