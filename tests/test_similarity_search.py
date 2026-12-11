"""Exact similarity search, its LSH alternative and how a graph reports them (#95)."""
import json
from pathlib import Path
import random
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd

from biomolexplorer.catalog import new_stage
from biomolexplorer.result_files import ResultFiles
from biomolexplorer.ui.graph_explorer import network_method_texts
from kernel.descriptors import MolSimilarity,similarityFunctions
import test_graph_explorer as graphs


def fingerprints(count=60,bits=64):
    """Families of near neighbours, plus a duplicate and an empty fingerprint."""
    source=random.Random(7);result=[]
    while len(result)<count:
        seed=[int(source.random()<.4) for _ in range(bits)]
        for _ in range(6):
            result.append([bit^int(source.random()<.06) for bit in seed])
    return result[:count]+[result[0],[0]*bits]


class SimilaritySearchTests(unittest.TestCase):
    def setUp(self):
        temporary=tempfile.TemporaryDirectory();self.addCleanup(temporary.cleanup)
        self.root=Path(temporary.name);self.vectors=fingerprints()
        self.ids=[f'M{i:02d}' for i in range(len(self.vectors))]
        pd.DataFrame({'molecule_chembl_id':self.ids,'fingerprint':[str(v) for v in self.vectors]}).to_csv(
            self.root/'morgan_test.csv',index=False)

    def search(self,metric,**options):
        output=self.root/('out'+str(options))
        similarity=MolSimilarity(str(self.root),str(output),**options)
        similarity.perform_similarity(filename='morgan_test.csv',metric=metric)
        frame=pd.read_csv(output/(metric.value+'_morgan_test.csv'))
        return list(frame.itertuples(index=False,name=None))

    def reference(self,metric,threshold):
        """The exhaustive search as it was: one rounded score per pair, by row."""
        texts=[''.join(map(str,v)) for v in self.vectors];rows=[]
        score=MolSimilarity(threshold=threshold).get_similarity
        for source,text in zip(self.ids,texts):
            for candidate in dict.fromkeys(texts):
                value=score(text,candidate,metric)
                if value>=threshold:
                    rows+=[(source,target,value) for target,other in zip(self.ids,texts) if other==candidate and target!=source]
        return rows

    def test_exact_search_finds_every_pair_for_every_metric(self):
        for metric in similarityFunctions:
            with self.subTest(metric.value):
                expected=self.reference(metric,.7)
                self.assertEqual(self.search(metric,threshold=.7),expected)
        self.assertTrue(self.reference(similarityFunctions.TanimotoSimilarity,.7))

    def test_the_rounded_score_decides_at_the_threshold(self):
        for threshold in (0,.333,.5,.667,1):
            with self.subTest(threshold):
                self.assertEqual(self.search(similarityFunctions.TanimotoSimilarity,threshold=threshold),
                                 self.reference(similarityFunctions.TanimotoSimilarity,threshold))

    def test_exact_is_the_default_of_a_new_block_and_of_the_class(self):
        self.assertIs(new_stage('similarity')['parameters']['approximate'],False)
        self.assertFalse(MolSimilarity().uses_lsh(similarityFunctions.TanimotoSimilarity))

    def test_approximate_search_is_limited_to_tanimoto(self):
        # LSH estimates Jaccard: at the same cutoff it drops qualifying Dice pairs.
        dice=similarityFunctions.DiceSimilarity
        self.assertEqual(self.search(dice,threshold=.7,approximate=True),self.reference(dice,.7))
        tanimoto=similarityFunctions.TanimotoSimilarity
        found=self.search(tanimoto,threshold=.7,approximate=True)
        self.assertLessEqual(set(found),set(self.reference(tanimoto,.7)))

    def test_exact_search_does_not_build_the_lsh_index(self):
        with patch.object(MolSimilarity,'fingerprint_to_lsh',side_effect=AssertionError('LSH')):
            self.search(similarityFunctions.TanimotoSimilarity,threshold=.7)


class NetworkMethodTests(unittest.TestCase):
    setUp=graphs.GraphProvenanceTests.setUp
    tearDown=graphs.GraphProvenanceTests.tearDown
    resolve=graphs.GraphProvenanceTests.resolve
    fixture_run=graphs.GraphProvenanceTests.fixture_run

    def opened(self,parameters,**producer):
        graph=self.fixture_run()
        similarity=dict(id=self.sim['id'],name='Similaridade',operation='similarity',status='succeeded',artifacts=[],
            configuration=dict(id=self.sim['id'],operation='similarity',parameters=parameters,**producer))
        graph['configuration']=dict(id=graph['id'],operation='graphs',parameters={},
            bindings={'similarity_path':{'stage':self.sim['id'],'selector':'auto'}})
        with self.store.connect() as db:db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps([similarity,graph]),self.rid))
        service=ResultFiles(self.store)
        path=service.graph_datasets(self.token,self.pid,self.rid,graph['id'])[0]['path']
        before=Path(path).read_bytes()
        model=service.graph_model(self.token,self.pid,self.rid,graph['id'],path)
        self.assertEqual(Path(path).read_bytes(),before)
        return model

    def texts(self,model):return ' '.join(control.value for control in network_method_texts(model))

    def test_a_saved_approximate_network_warns_without_rewriting_the_artifact(self):
        model=self.opened({'metric':'Tanimoto','threshold':70,'approximate':True})
        self.assertEqual(model['network_method'],[dict(name='Similaridade',metric='Tanimoto',threshold=70,approximate=True)])
        self.assertIn('70%',self.texts(model));self.assertIn('podem estar ausentes',self.texts(model))

    def test_an_exact_network_states_it(self):
        self.assertIn('Busca exata',self.texts(self.opened({'metric':'Dice','threshold':60,'approximate':False})))

    def test_a_missing_option_is_not_presented_as_a_known_mode(self):
        self.assertIn('Modo de busca não registrado',self.texts(self.opened({'metric':'Tanimoto'})))

    def test_imported_similarity_and_other_files_are_not_recorded(self):
        model=self.opened({'threshold':70,'approximate':True},provided_results={'asset_ids':['x']})
        self.assertEqual(model['network_method'],[])
        self.assertIn('não registrados',self.texts(model));self.assertIn('não registrados',self.texts({}))


if __name__=='__main__':unittest.main()
