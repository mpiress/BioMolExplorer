"""PHASE-06 (#13): dashboard data retrieval stays linear in the stage size.

A docking stage of the reference project holds 15,258 artifacts. Listing it
named the whole origin catalog once per file (about 1 h 40 min per call);
these tests pin the batched naming, the single run decode per listing and
the per-check memo of the reuse verification behind the results tab.
"""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from biomolexplorer import artifact_naming, published_results
from biomolexplorer.artifacts import locator
from biomolexplorer.catalog import new_stage
from biomolexplorer.result_files import ResultFiles
from biomolexplorer.result_origins import ResultOrigins
from biomolexplorer.result_state import _file_digest
from biomolexplorer.view_cache import ViewCache


def lineage(count, root_dir='/p/compounds'):
    """A compounds stage and a fingerprints stage with one output per input."""
    root=new_stage('retrieve_compounds');root['name']='ACHE';root['parameters']['search_term']='CHEMBL220'
    inputs=[f'{root_dir}/set_{i:03d}.csv' for i in range(count)]
    root.update(artifacts=inputs,status='succeeded')
    fp=new_stage('fingerprints');fp['status']='succeeded'
    outputs=[f'/p/fp/morgan_{i:03d}.csv' for i in range(count)]
    fp.update(artifacts=outputs,artifact_records=[dict(path=out,
        inputs={'base_input_path':[dict(path=src,name=Path(src).name,stage_id=root['id'])]})
        for out,src in zip(outputs,inputs)])
    return root,fp,outputs


class BatchedOriginsTests(unittest.TestCase):
    def test_describe_many_matches_one_file_at_a_time(self):
        root,fp,outputs=lineage(25)
        one=[ResultOrigins([root,fp],'run').describe(path,fp['id'],'run') for path in outputs]
        many=ResultOrigins([root,fp],'run').describe_many(outputs,fp['id'],'run')
        self.assertEqual(many,one)
        self.assertTrue(all('ACHE' in item['origin'] for item in many))

    def test_naming_runs_once_per_batch_whatever_the_stage_size(self):
        calls=[]
        original=artifact_naming.name_records
        def counted(entries):
            entries=list(entries);calls.append(len(entries));return original(entries)
        for count in (10,200):
            calls.clear();root,fp,outputs=lineage(count)
            with patch.object(artifact_naming,'name_records',counted):
                ResultOrigins([root,fp],'run').describe_many(outputs,fp['id'],'run')
            self.assertEqual(len(calls),1,count)
            self.assertEqual(calls[0],2*count)

    def test_described_paths_are_not_renamed_again(self):
        root,fp,outputs=lineage(5);origins=ResultOrigins([root,fp],'run')
        origins.describe_many(outputs,fp['id'],'run')
        with patch.object(artifact_naming,'name_records',side_effect=AssertionError('renamed')):
            again=origins.describe(outputs[0],fp['id'],'run')
        self.assertIn('ACHE',again['origin'])

    def test_primed_records_are_not_materialized_one_by_one(self):
        from biomolexplorer.artifacts import records
        root,fp,outputs=lineage(8)
        expected=ResultOrigins([root,fp],'run').describe_many(outputs,fp['id'],'run')
        origins=ResultOrigins([root,fp],'run')
        origins.prime(fp['id'],'run',records(fp,'run',decorate=False))
        with patch('biomolexplorer.result_origins.records',wraps=records) as materialized:
            primed=origins.describe_many(outputs,fp['id'],'run')
        # Only the eight parents (another stage) are still materialized.
        self.assertEqual(materialized.call_count,8)
        self.assertEqual(primed,expected)

    def test_unknown_paths_keep_their_file_name(self):
        root,fp,_=lineage(1)
        item=ResultOrigins([root,fp],'run').describe_many(['/elsewhere/x.csv'],fp['id'],'run')[0]
        self.assertEqual((item['origin'],item['source_routes']),('x.csv',[]))


class FakeStore:
    def __init__(self,root,run):
        self.root=Path(root);self.run=run;self.decoded=0

    def get_result_run(self,token,rid):
        self.decoded+=1
        if rid!=self.run['id']:raise ValueError('Execução não encontrada.')
        import copy;return copy.deepcopy(self.run)

    get_run=get_result_run

    def project_dir(self,pid):return self.root

    def scoped_path(self,pid,path,root=None):return Path(path)


class ResultFilesListingTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        root,fp,outputs=lineage(30,root_dir=self.tmp.name+'/compounds')
        base=Path(self.tmp.name)
        outputs=[str(base/Path(p).name) for p in outputs]
        for path in outputs:Path(path).write_text('id\n1\n')
        for record,path in zip(fp['artifact_records'],outputs):record['path']=path
        fp['artifacts']=outputs;self.outputs=outputs
        self.store=FakeStore(base,dict(id='run',project_id='p',stages=[root,fp]));self.fp=fp

    def test_listing_decodes_the_run_once_and_names_once(self):
        calls=[]
        original=artifact_naming.name_records
        def counted(entries):
            entries=list(entries);calls.append(len(entries));return original(entries)
        with patch.object(artifact_naming,'name_records',counted):
            listed=ResultFiles(self.store).files('t','p','run',self.fp['id'])
        self.assertEqual([item['path'] for item in listed],self.outputs)
        self.assertEqual(self.store.decoded,1)
        self.assertEqual(len(calls),1)
        self.assertTrue(all(item['description'].startswith('Origem: ACHE') for item in listed))
        self.assertTrue(all(item['public_name']==item['display_name'] for item in listed))


class ReuseVerificationMemoTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)/'scores.csv';self.path.write_text('a\n1\n')

    def test_a_check_hashes_each_file_once(self):
        state=published_results._pass()
        with patch.object(published_results,'input_digest',wraps=published_results.input_digest) as digest:
            state['depth']+=1
            try:
                first=published_results._digest(self.path)
                for _ in range(5):self.assertEqual(published_results._digest(str(self.path)),first)
                resolved=published_results._resolve(self.path)
                self.assertIs(published_results._resolve(str(self.path)),resolved)
            finally:
                state['depth']-=1;published_results._clear()
        self.assertEqual(digest.call_count,1)
        self.assertEqual((state['digests'],state['resolved']),({},{}))

    def test_outside_a_check_changes_are_seen(self):
        before=published_results._digest(self.path)
        self.path.write_text('a\n2\n')
        os.utime(self.path,ns=(1,1))
        self.assertNotEqual(published_results._digest(self.path),before)
        self.assertEqual(published_results._pass()['digests'],{})

    def test_another_thread_does_not_read_a_check_in_progress(self):
        import threading
        state=published_results._pass();state['depth']+=1
        try:
            published_results._digest(self.path)
            self.path.write_text('a\n3\n');os.utime(self.path,ns=(2,2))
            seen=[]
            worker=threading.Thread(target=lambda:seen.append(published_results._digest(self.path)))
            worker.start();worker.join()
            self.assertNotEqual(seen[0],state['digests'][str(self.path)])
        finally:
            state['depth']-=1;published_results._clear()

    def test_catalog_clears_its_memo_even_when_it_fails(self):
        with patch.object(published_results,'_catalog',side_effect=RuntimeError('boom')):
            with self.assertRaises(RuntimeError):published_results.catalog(None,'p',[])
        self.assertEqual(published_results._pass()['depth'],0)


class ViewCacheTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.source=self.root/'graph.json';self.source.write_text('{"nodes":[1]}')
        self.builds=0

    def build(self):
        self.builds+=1;return b'PNG'+self.source.read_bytes()

    def view(self,cache=None,revision=(1,1),parameters=None):
        cache=cache or ViewCache(self.root)
        return cache.get_or_build('report',1,[self.source],parameters or {'subset':'all'},list(revision),self.build)

    def test_hit_on_unchanged_input(self):
        cache=ViewCache(self.root)
        first=self.view(cache);second=self.view(cache)
        self.assertEqual(first,second);self.assertEqual(self.builds,1)
        self.assertEqual((cache.hits,cache.misses),(1,1))
        # A new process (a new cache object) reads the same entry.
        self.assertEqual(self.view(),first);self.assertEqual(self.builds,1)

    def test_miss_after_the_source_content_changes(self):
        self.view();self.source.write_text('{"nodes":[1,2]}')
        self.assertEqual(self.view(),b'PNG{"nodes":[1,2]}');self.assertEqual(self.builds,2)

    def test_miss_after_the_run_revision_or_parameters_change(self):
        self.view();self.view(revision=(2,1));self.view(revision=(2,2));self.view(revision=(2,2),parameters={'subset':'BBB+'})
        self.assertEqual(self.builds,4)

    def test_same_content_at_another_path_shares_the_entry(self):
        self.view();copy=self.root/'copy.json';copy.write_bytes(self.source.read_bytes())
        ViewCache(self.root).get_or_build('report',1,[copy],{'subset':'all'},[1,1],self.build)
        self.assertEqual(self.builds,1)

    def test_corrupted_or_truncated_entries_are_rebuilt(self):
        self.view()
        entry=next((self.root/'.biomolexplorer/cache/views').glob('*.view'))
        for damage in (lambda: entry.write_bytes(entry.read_bytes()[:-1]+b'X'),
                       lambda: entry.write_bytes(entry.read_bytes()[:20]),
                       lambda: entry.write_bytes(b'not a header\n')):
            damage();before=self.builds
            self.assertEqual(self.view(),b'PNG{"nodes":[1]}')
            self.assertEqual(self.builds,before+1)

    def test_an_unwritable_cache_still_returns_the_view(self):
        (self.root/'.biomolexplorer').write_text('a file where the cache directory would go')
        self.assertEqual(self.view(),b'PNG{"nodes":[1]}');self.assertEqual(self.view(),b'PNG{"nodes":[1]}')
        self.assertEqual(self.builds,2)

    def test_the_cache_keeps_at_most_its_entry_limit(self):
        from biomolexplorer import view_cache
        cache=ViewCache(self.root,max_entries=3)
        with patch.object(view_cache,'TRIM_EVERY',1):
            for index in range(6):cache.get_or_build('report',1,[self.source],{'i':index},[1,1],self.build)
        self.assertLessEqual(len(list((self.root/'.biomolexplorer/cache/views').glob('*.view'))),3)

    def test_the_cache_lives_outside_results(self):
        self.view()
        self.assertTrue(all('.biomolexplorer/cache/views' in str(p) for p in self.root.rglob('*.view')))


class CachedRenderAuthorizationTests(unittest.TestCase):
    def test_a_graph_outside_the_stage_is_refused_before_the_cache(self):
        from biomolexplorer.workspace import AccessDenied
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        stage=new_stage('graphs');stage.update(status='succeeded',artifacts=[])
        store=FakeStore(tmp.name,dict(id='run',project_id='p',stages=[stage]))
        store.result_revision=lambda token,rid:(0,'succeeded','',0)
        with patch('biomolexplorer.view_cache.ViewCache.get_or_build',side_effect=AssertionError('cache read')):
            with self.assertRaises(AccessDenied):
                ResultFiles(store).graph_png('t','p','run',stage['id'],str(Path(tmp.name)/'other.biomol-view.json'))


class PureHelperCacheTests(unittest.TestCase):
    def test_locator_is_the_same_for_paths_and_strings(self):
        stage='abc123'
        path=Path('/p/runs/x/abc123/batch_1/poses/ligand_1.pdbqt')
        self.assertEqual(locator(stage,path),locator(stage,str(path)))
        self.assertEqual(locator(stage,path),'batch_1/poses/ligand_1.pdbqt')

    def test_packaged_templates_are_listed_once(self):
        from biomolexplorer.catalog import template_names
        first={op:template_names(op) for op in ('docking_dock6','redocking','prepare_structures')}
        self.assertTrue(any(name.startswith('dock6/') for name in first['docking_dock6']))
        def forbidden(*args,**kwargs):raise AssertionError('directory scan')
        with patch.object(Path,'glob',forbidden):
            self.assertEqual({op:template_names(op) for op in first},first)

    def test_digest_cache_holds_a_large_project(self):
        # The reference project verifies more than 30,000 artifacts per open.
        self.assertGreaterEqual(_file_digest.cache_info().maxsize,65536)


if __name__=='__main__':unittest.main()
