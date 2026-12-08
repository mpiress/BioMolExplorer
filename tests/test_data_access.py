"""Queries addressed by entity and occurrence, equivalent to the readers.

PHASE-05 (#12): AC-05-01, AC-05-02, AC-05-03 and the authorization of
REQ-API-004.
"""
import builtins
import csv
import io
import json
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

from biomolexplorer.artifact_registry import register_run
from biomolexplorer.artifacts import index_run
from biomolexplorer.catalog import new_stage
from biomolexplorer.compound_tables import CompoundTables
from biomolexplorer.data_access import QueryService,StaleCursor
from biomolexplorer.docking_results import DockingResults
from biomolexplorer.result_catalog import backfill_projections,missing_projections
from biomolexplorer.result_tables import ResultTables
from biomolexplorer.stage_cache import artifact_manifest
from biomolexplorer.workspace import AccessDenied,WorkspaceStore

HEADER='molecule_chembl_id,canonical_smiles,value\n'


def table(rows,padding=0):
    pad=','+'x'*padding if padding else ''
    head=HEADER.rstrip('\n')+(',note' if padding else '')+'\n'
    return head+''.join('CHEMBL%d,%s,%s%s\n'%(index,'C'*(index%5+1),rows-index,pad) for index in range(1,rows+1))


class Fixture(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.store=WorkspaceStore(self.tmp.name)
        self.token=self.store.register('Owner','query@example.org','owner-password')
        self.pid=self.store.create_project(self.token,'Alzheimer queries')['id']
        self.root=self.store.project_dir(self.pid)
        self.service=QueryService(self.store)
        self.occurrence,self.path,self.stage=self._publish(table(40))

    def _publish(self,text,*,run_id='run-one',operation='retrieve_compounds',
                 relative=('compounds','integrated','compounds.csv'),parameters=None):
        stage=new_stage(operation)
        if parameters:stage['parameters'].update(parameters)
        # The compound reader exposes summary and integrated tables, which is
        # the project's policy about what a user may page; the fixture
        # publishes one of those rather than weakening the check.
        folder=self.root.joinpath('runs',run_id,stage['id'],*relative[:-1])
        folder.mkdir(parents=True,exist_ok=True)
        path=folder/relative[-1];path.write_text(text)
        stage.update(status='succeeded',artifacts=[str(path)],started_at=1.0,finished_at=2.0,
            artifact_manifest=artifact_manifest([str(path)]),processing_version='retrieval',
            producer_software={'chembl':'34'},
            configuration={'operation':operation,'parameters':stage['parameters']})
        stages=[stage];index_run(stages,run_id)
        with self.store.connect() as db:
            db.execute('INSERT OR REPLACE INTO runs VALUES (?,?,?,?,?,?,?,NULL)',
                (run_id,self.pid,None,'succeeded',json.dumps(stages),time.time(),time.time()))
            register_run(db,self.pid,run_id,stages)
        return stage['artifact_records'][0]['occurrence_id'],path,stage

    def _member(self,email,role):
        token=self.store.register(email.split('@')[0],email,'member-password')
        self.store.invite(self.token,self.pid,email,role)
        self.store.accept_invitation(token,self.pid)
        return token


class QueryServiceTests(Fixture):
    def test_an_occurrence_is_located_without_the_caller_naming_a_path(self):
        """AC-05-01."""
        address=self.service.locate(self.token,self.pid,self.occurrence)
        self.assertEqual(address['run_id'],'run-one')
        self.assertEqual(address['name'],'compounds.csv')
        self.assertEqual(address['stage_id'],self.stage['id'])
        self.assertTrue(address['filename'].endswith('compounds.csv'))

    def test_a_page_matches_the_reader_it_wraps(self):
        """AC-05-03: equivalence with the existing reader, row for row."""
        address=self.service.locate(self.token,self.pid,self.occurrence)
        reader=CompoundTables(self.store).page(self.token,self.pid,address['run_id'],
            address['stage_id'],address['filename'],offset=5,limit=10,sort_by='value',ascending=True)
        page=self.service.table(self.token,self.pid,self.occurrence,offset=5,limit=10,
            sort_by='value',ascending=True)
        self.assertEqual([row['index'] for row in page['rows']],[row['index'] for row in reader['rows']])
        self.assertEqual([row['properties'] for row in page['rows']],
                         [row['properties'] for row in reader['rows']])
        self.assertEqual(page['total'],reader['total'])
        self.assertEqual(page['occurrence_id'],self.occurrence)

    def test_a_page_reads_only_its_own_rows(self):
        """AC-05-02: a page of a table is not the table."""
        page=self.service.table(self.token,self.pid,self.occurrence,offset=0,limit=5)
        self.assertEqual(len(page['rows']),5)
        self.assertEqual(page['total'],40)

    def test_the_projection_returns_only_the_columns_asked_for(self):
        page=self.service.table(self.token,self.pid,self.occurrence,limit=3,
            columns=['molecule_chembl_id','value'])
        self.assertEqual(page['columns'],['molecule_chembl_id','value'])
        for row in page['rows']:
            self.assertEqual(sorted(row['properties']),['molecule_chembl_id','value'])

    def test_a_column_the_table_does_not_have_is_refused(self):
        with self.assertRaises(ValueError):
            self.service.table(self.token,self.pid,self.occurrence,columns=['absent'])
        with self.assertRaises(ValueError):
            self.service.table(self.token,self.pid,self.occurrence,columns='molecule_chembl_id')

    def test_the_ordinal_contract_is_the_readers_and_survives_paging(self):
        first=self.service.table(self.token,self.pid,self.occurrence,offset=0,limit=10,
            sort_by='value',ascending=True)
        second=self.service.table(self.token,self.pid,self.occurrence,offset=10,limit=10,
            sort_by='value',ascending=True)
        ordinals=[row['index'] for row in first['rows']]+[row['index'] for row in second['rows']]
        self.assertEqual(len(set(ordinals)),20)
        values=[int(row['properties']['value']) for row in first['rows']+second['rows']]
        self.assertEqual(values,sorted(values))

    def test_a_batch_returns_the_rows_in_the_order_requested(self):
        wanted=['CHEMBL7','CHEMBL3','CHEMBL40']
        rows=self.service.rows_by_id(self.token,self.pid,self.occurrence,wanted)
        self.assertEqual([row['properties']['molecule_chembl_id'] for row in rows],wanted)

    def test_a_batch_leaves_out_what_is_not_there_and_refuses_an_empty_one(self):
        rows=self.service.rows_by_id(self.token,self.pid,self.occurrence,['CHEMBL1','CHEMBL999'])
        self.assertEqual([row['properties']['molecule_chembl_id'] for row in rows],['CHEMBL1'])
        with self.assertRaises(ValueError):self.service.rows_by_id(self.token,self.pid,self.occurrence,[])
        with self.assertRaises(ValueError):
            self.service.rows_by_id(self.token,self.pid,self.occurrence,
                ['CHEMBL%d'%index for index in range(101)])

    def test_a_batch_finds_an_exact_identifier_behind_a_page_of_near_matches(self):
        """``CHEMBL1`` is a substring of 111 codes in this table; the exact one comes last."""
        rows=''.join('CHEMBL1%d,C,1\n'%index for index in range(150))+'CHEMBL1,C,1\n'
        occurrence,_,_=self._publish(HEADER+rows,run_id='run-near')
        found=self.service.rows_by_id(self.token,self.pid,occurrence,['CHEMBL1'])
        self.assertEqual([row['properties']['molecule_chembl_id'] for row in found],['CHEMBL1'])
        self.assertEqual(found[0]['index'],150)

    def test_artifacts_are_found_by_entity_by_content_and_by_producer(self):
        by_entity=self.service.artifacts(self.token,self.pid,entity=('compound','CHEMBL1'))
        self.assertEqual([row['occurrence_id'] for row in by_entity],[self.occurrence])
        digest=self.service.locate(self.token,self.pid,self.occurrence)['content_sha256']
        by_content=self.service.artifacts(self.token,self.pid,content=digest)
        self.assertEqual([row['occurrence_id'] for row in by_content],[self.occurrence])
        by_producer=self.service.artifacts(self.token,self.pid,producer=self.stage['id'])
        self.assertEqual([row['occurrence_id'] for row in by_producer],[self.occurrence])
        with self.assertRaises(ValueError):self.service.artifacts(self.token,self.pid)

    def test_the_repository_returns_content_verified_against_its_identity(self):
        """REQ-API-001: an artifact resolves to content whose digest was checked."""
        path=self.service.content(self.token,self.pid,self.occurrence)
        self.assertEqual(Path(path).read_text(),self.path.read_text())
        self.path.write_text(table(41))
        with self.assertRaises(ValueError):self.service.content(self.token,self.pid,self.occurrence)

    def test_provenance_and_lineage_answer_for_an_occurrence(self):
        record=self.service.provenance(self.token,self.pid,self.occurrence)
        self.assertEqual(record['operation']['operation_type'],'retrieve_compounds')
        self.assertEqual(self.service.lineage(self.token,self.pid,self.occurrence),[])
        with self.assertRaises(ValueError):
            self.service.lineage(self.token,self.pid,self.occurrence,direction='sideways')

    def test_the_same_content_in_another_run_is_one_query_and_two_artifacts(self):
        other,_,_=self._publish(table(40),run_id='run-two')
        digest=self.service.locate(self.token,self.pid,self.occurrence)['content_sha256']
        rows=self.service.artifacts(self.token,self.pid,content=digest)
        self.assertEqual({row['occurrence_id'] for row in rows},{self.occurrence,other})

    def test_an_unknown_occurrence_is_refused(self):
        with self.assertRaises(LookupError):
            self.service.locate(self.token,self.pid,'f'*64)


class ReaderRoutingTests(Fixture):
    """Each table is served by the reader the interface uses for its stage."""

    def _same(self,reader,occurrence,**options):
        address=self.service.locate(self.token,self.pid,occurrence)
        expected=reader.page(self.token,self.pid,address['run_id'],address['stage_id'],address['filename'],**options)
        page=self.service.table(self.token,self.pid,occurrence,**options)
        for key in ('total','matched','version','columns','can_edit'):
            self.assertEqual(page[key],expected[key],key)
        self.assertEqual(page['rows'],expected['rows'])
        return page

    def test_a_docking_table_is_served_by_the_docking_reader(self):
        text=('molecule_chembl_id,canonical_smiles,receptor_id,engine,score,conformer_file\n'
              'CHEMBL1,C,R1,vina,-7.5,poses/1.pdbqt\nCHEMBL2,CC,R1,vina,,poses/2.pdbqt\n'
              'CHEMBL3,CCC,R2,vina,-9.1,poses/3.pdbqt\n')
        occurrence,_,_=self._publish(text,run_id='run-dock',operation='docking_vina',
            relative=('docking_results.csv',))
        page=self._same(DockingResults(self.store),occurrence,sort_by='score',ascending=True)
        # Missing values last, whatever the direction.
        self.assertEqual([row['id'] for row in page['rows']],['CHEMBL3','CHEMBL1','CHEMBL2'])

    def test_any_other_table_is_served_by_the_generic_reader(self):
        text='source,target,value\nCHEMBL1,CHEMBL2,0.8\nCHEMBL2,CHEMBL3,0.4\n'
        occurrence,_,_=self._publish(text,run_id='run-sim',operation='similarity',
            relative=('similarity','Tanimoto_morgan_compounds.csv'))
        page=self._same(ResultTables(self.store),occurrence,query='chembl3')
        self.assertEqual(page['matched'],1)
        self.assertFalse(page['can_edit'])


class CursorTests(Fixture):
    """Stable pagination: a cursor walks one version of the table."""

    def _walk(self,**options):
        page=self.service.table(self.token,self.pid,self.occurrence,limit=7,**options)
        pages=[page]
        while page['next_cursor']:
            page=self.service.table(self.token,self.pid,self.occurrence,limit=7,cursor=page['next_cursor'])
            pages.append(page)
        return pages

    def test_a_cursor_walk_equals_the_offset_pages(self):
        pages=self._walk(sort_by='value',ascending=False)
        walked=[row['index'] for page in pages for row in page['rows']]
        offset=[row['index'] for start in range(0,40,7) for row in self.service.table(self.token,
            self.pid,self.occurrence,offset=start,limit=7,sort_by='value',ascending=False)['rows']]
        self.assertEqual(walked,offset)
        self.assertEqual(sorted(walked),list(range(40)))

    def test_a_cursor_keeps_the_search_it_was_issued_for(self):
        pages=self._walk(query='CHEMBL1')
        codes=[row['id'] for page in pages for row in page['rows']]
        self.assertEqual(codes,['CHEMBL1']+['CHEMBL1%d'%index for index in range(10)])

    def test_an_append_between_pages_is_reported_not_absorbed(self):
        first=self.service.table(self.token,self.pid,self.occurrence,limit=10,sort_by='value')
        with self.path.open('a') as stream:stream.write('CHEMBL41,C,999\n')
        with self.assertRaises(StaleCursor):
            self.service.table(self.token,self.pid,self.occurrence,limit=10,cursor=first['next_cursor'])
        again=self.service.table(self.token,self.pid,self.occurrence,limit=10,sort_by='value')
        self.assertEqual(again['total'],41)

    def test_a_cursor_cannot_be_reused_elsewhere_or_forged(self):
        other,_,_=self._publish(table(40),run_id='run-two')
        cursor=self.service.table(self.token,self.pid,self.occurrence,limit=5)['next_cursor']
        with self.assertRaises(ValueError):self.service.table(self.token,self.pid,other,cursor=cursor)
        with self.assertRaises(ValueError):
            self.service.table(self.token,self.pid,self.occurrence,cursor=cursor,sort_by='value')
        with self.assertRaises(ValueError):self.service.table(self.token,self.pid,self.occurrence,cursor='%%%')

    def test_the_last_page_has_no_cursor(self):
        page=self.service.table(self.token,self.pid,self.occurrence,offset=35,limit=10)
        self.assertEqual(len(page['rows']),5)
        self.assertIsNone(page['next_cursor'])


class SelectiveLoadingTests(Fixture):
    """AC-05-02, measured: a page of an indexed table does not touch the CSV."""

    def setUp(self):
        Fixture.setUp(self)
        from biomolexplorer.result_index import MIN_INDEX_BYTES
        self.large,self.large_path,_=self._publish(table(6000,padding=80),run_id='run-large')
        self.assertGreaterEqual(self.large_path.stat().st_size,MIN_INDEX_BYTES)

    def _observed(self,action):
        """Bytes read from the CSV and rows decoded by any reader during ``action``."""
        source=str(self.large_path.resolve());counted={'bytes':0,'rows':0}
        original_open=io.open

        class Counting(io.BufferedReader):
            def read(self,*args):
                data=super().read(*args);counted['bytes']+=len(data);return data
            def read1(self,*args):
                data=super().read1(*args);counted['bytes']+=len(data);return data
            def readinto(self,buffer):
                size=super().readinto(buffer);counted['bytes']+=size or 0;return size

        def opening(file,mode='r',*args,**kwargs):
            if isinstance(file,(str,Path)) and str(Path(file).resolve())==source:
                if 'b' in mode and 'w' not in mode and 'a' not in mode:
                    return Counting(io.FileIO(file,'rb'))
                stream=Counting(io.FileIO(file,'rb'))
                return io.TextIOWrapper(stream,encoding=kwargs.get('encoding'),newline=kwargs.get('newline'))
            return original_open(file,mode,*args,**kwargs)

        reader_class=csv.DictReader

        class CountingReader(reader_class):
            def __next__(self):
                row=super().__next__();counted['rows']+=1;return row

        with mock.patch.object(io,'open',opening),mock.patch.object(builtins,'open',opening), \
             mock.patch.object(csv,'DictReader',CountingReader):
            result=action()
        return result,counted

    def test_the_index_is_built_from_one_read_and_then_serves_pages_alone(self):
        _,building=self._observed(lambda:self.service.table(self.token,self.pid,self.large,limit=25))
        size=self.large_path.stat().st_size
        # The build digests the file and decodes it once.
        self.assertEqual(building['rows'],6000)
        self.assertGreaterEqual(building['bytes'],size)
        self.assertLessEqual(building['bytes'],2*size)
        for options in ({'offset':5900,'limit':100},{'sort_by':'value','ascending':False,'offset':3000},
                        {'query':'CHEMBL59','limit':50}):
            with self.subTest(**options):
                # A new service holds no table in memory, as in another
                # session; only the index can spare it the file.
                fresh=QueryService(self.store)
                page,reading=self._observed(lambda:fresh.table(self.token,self.pid,self.large,**options))
                self.assertTrue(page['rows'])
                self.assertEqual(reading,{'bytes':0,'rows':0})

    def test_a_projection_and_a_cursor_read_no_more_than_the_page(self):
        first=self.service.table(self.token,self.pid,self.large,limit=50,sort_by='value')
        fresh=QueryService(self.store)
        page,reading=self._observed(lambda:fresh.table(self.token,self.pid,self.large,limit=50,
            cursor=first['next_cursor'],columns=['molecule_chembl_id']))
        self.assertEqual(len(page['rows']),50)
        self.assertEqual(reading,{'bytes':0,'rows':0})


class PathIndependenceTests(Fixture):
    """AC-05-01: moving the content and updating the catalog changes no answer."""

    def _relocate(self,occurrence,old,new):
        new.parent.mkdir(parents=True,exist_ok=True);old.replace(new)
        with self.store.connect() as db:
            for run_id,stages in db.execute('SELECT id,stages FROM runs WHERE project_id=?',(self.pid,)).fetchall():
                if str(old) in stages:
                    db.execute('UPDATE runs SET stages=? WHERE id=?',(stages.replace(str(old),str(new)),run_id))
            db.execute('UPDATE artifact_instances SET storage_path=? WHERE project_id=? AND occurrence_id=?',
                (str(new),self.pid,occurrence))

    def test_the_same_question_has_the_same_answer_after_the_move(self):
        questions=[dict(offset=0,limit=10),dict(offset=3,limit=7,sort_by='value',ascending=False),
                   dict(query='CHEMBL2',limit=20)]
        before=[self.service.table(self.token,self.pid,self.occurrence,**question) for question in questions]
        batch=self.service.rows_by_id(self.token,self.pid,self.occurrence,['CHEMBL9','CHEMBL4'])
        moved=self.root/'relocated'/'layout'/'compounds'/'integrated'/'compounds.csv'
        self._relocate(self.occurrence,self.path,moved)
        self.assertFalse(self.path.exists())
        after=[self.service.table(self.token,self.pid,self.occurrence,**question) for question in questions]
        for first,second in zip(before,after):
            for key in ('rows','total','matched','version','columns','next_cursor'):
                self.assertEqual(first[key],second[key],key)
        self.assertEqual(self.service.rows_by_id(self.token,self.pid,self.occurrence,['CHEMBL9','CHEMBL4']),batch)
        self.assertEqual(self.service.locate(self.token,self.pid,self.occurrence)['filename'],str(moved))


class ScientificQueryTests(Fixture):
    """Compounds, docking scores, consensus rows and poses, by entity."""

    def setUp(self):
        Fixture.setUp(self)
        docking=('molecule_chembl_id,canonical_smiles,receptor_id,engine,score,conformer_file\n'
                 'CHEMBL1,C,R1,vina,-7.5,poses/1_R1.pdbqt\nCHEMBL1,C,R2,vina,-8.2,poses/1_R2.pdbqt\n'
                 'CHEMBL10,CC,R1,vina,-6.0,poses/10_R1.pdbqt\nCHEMBL2,CC,R2,vina,-5.0,\n')
        self.docking,_,_=self._publish(docking,run_id='run-dock',operation='docking_vina',
            relative=('docking_results.csv',))
        consensus=('molecule_chembl_id,canonical_smiles,receptor_id,vina,dock6,normalized_score\n'
                   'CHEMBL1,C,R1,-7.5,-40.0,0.9\nCHEMBL2,CC,R1,-5.0,-30.0,0.2\n')
        self.consensus,_,_=self._publish(consensus,run_id='run-consensus',operation='consensus',
            relative=('consensus','MeuAlvo_consensus.csv'))

    def test_docking_scores_of_a_compound_by_receptor(self):
        everything=self.service.docking_scores(self.token,self.pid,'CHEMBL1')
        self.assertTrue(everything['complete'])
        self.assertEqual(sorted(row['properties']['receptor_id'] for row in everything['rows']),['R1','R2'])
        self.assertEqual({row['occurrence_id'] for row in everything['rows']},{self.docking})
        one=self.service.docking_scores(self.token,self.pid,'CHEMBL1',receptor='R2')['rows']
        self.assertEqual([row['properties']['score'] for row in one],['-8.2'])

    def test_a_query_by_compound_is_exact_and_never_crosses_operations(self):
        rows=self.service.docking_scores(self.token,self.pid,'CHEMBL1')['rows']
        self.assertNotIn('CHEMBL10',{row['properties']['molecule_chembl_id'] for row in rows})
        self.assertEqual({row['operation'] for row in rows},{'docking_vina'})

    def test_consensus_rows_of_a_compound(self):
        rows=self.service.consensus_rows(self.token,self.pid,'CHEMBL2')['rows']
        self.assertEqual([(row['occurrence_id'],row['properties']['normalized_score']) for row in rows],
                         [(self.consensus,'0.2')])

    def test_poses_carry_what_the_pose_viewer_needs(self):
        poses=self.service.poses(self.token,self.pid,'CHEMBL1',receptor='R1')['rows']
        self.assertEqual(len(poses),1)
        pose=poses[0]
        self.assertEqual(pose['conformer_file'],'poses/1_R1.pdbqt')
        page=self.service.table(self.token,self.pid,self.docking,limit=10)
        self.assertEqual(pose['version'],page['version'])
        self.assertEqual(page['rows'][pose['index']]['properties']['receptor_id'],'R1')
        # A row without a conformer is a score, not a pose.
        self.assertEqual(self.service.poses(self.token,self.pid,'CHEMBL2')['rows'],[])

    def test_a_bounded_result_says_it_is_incomplete(self):
        result=self.service.docking_scores(self.token,self.pid,'CHEMBL1',limit=1)
        self.assertEqual(len(result['rows']),1)
        self.assertFalse(result['complete'])

    def test_compound_tables_by_target_and_by_source(self):
        by_target=self.service.compounds(self.token,self.pid,target='chembl220')
        self.assertEqual([row['occurrence_id'] for row in by_target],[self.occurrence])
        self.assertTrue(by_target[0]['integrated'])
        self.assertEqual(self.service.compounds(self.token,self.pid,target='CHEMBL999'),[])
        self.assertEqual([row['occurrence_id'] for row in self.service.compounds(self.token,self.pid,source='chembl')],
                         [self.occurrence])
        self.assertEqual(self.service.compounds(self.token,self.pid,source='pubchem'),[])
        with self.assertRaises(ValueError):self.service.compounds(self.token,self.pid,source='elsewhere')


class AuthorizationTests(Fixture):
    """REQ-API-004: membership and role are checked on every call."""

    def setUp(self):
        Fixture.setUp(self)
        self.outsider=self.store.register('Other','outsider@example.org','other-password')

    def _calls(self):
        return (lambda token:self.service.locate(token,self.pid,self.occurrence),
                lambda token:self.service.table(token,self.pid,self.occurrence),
                lambda token:self.service.artifacts(token,self.pid,entity=('compound','CHEMBL1')),
                lambda token:self.service.content(token,self.pid,self.occurrence),
                lambda token:self.service.provenance(token,self.pid,self.occurrence),
                lambda token:self.service.lineage(token,self.pid,self.occurrence),
                lambda token:self.service.rows_by_id(token,self.pid,self.occurrence,['CHEMBL1']),
                lambda token:self.service.docking_scores(token,self.pid,'CHEMBL1'),
                lambda token:self.service.compounds(token,self.pid),
                lambda token:self.service.remove_row(token,self.pid,self.occurrence,0,'0'*64))

    def test_a_non_member_is_refused_by_every_call(self):
        for index,call in enumerate(self._calls()):
            with self.subTest(call=index):
                with self.assertRaises(AccessDenied):call(self.outsider)

    def test_a_revoked_member_is_refused_by_every_call(self):
        user=self.store.user(self.outsider)
        self.store.invite(self.token,self.pid,'outsider@example.org','viewer')
        self.store.accept_invitation(self.outsider,self.pid)
        self.assertTrue(self.service.table(self.outsider,self.pid,self.occurrence)['rows'])
        self.store.revoke(self.token,self.pid,user['id'])
        for index,call in enumerate(self._calls()):
            with self.subTest(call=index):
                with self.assertRaises(AccessDenied):call(self.outsider)

    def test_a_viewer_reads_but_cannot_edit(self):
        viewer=self._member('viewer@example.org','viewer')
        page=self.service.table(viewer,self.pid,self.occurrence,limit=1)
        self.assertFalse(page['can_edit'])
        with self.assertRaises(AccessDenied):
            self.service.remove_row(viewer,self.pid,self.occurrence,0,page['version'])
        self.assertEqual(self.service.table(self.token,self.pid,self.occurrence)['total'],40)

    def test_an_editor_curates_through_the_logical_address(self):
        editor=self._member('editor@example.org','editor')
        page=self.service.table(editor,self.pid,self.occurrence,limit=1)
        self.assertTrue(page['can_edit'])
        removed=self.service.remove_row(editor,self.pid,self.occurrence,0,page['version'])
        self.assertEqual(removed['id'],'CHEMBL1')
        self.assertEqual(self.service.table(editor,self.pid,self.occurrence)['total'],39)
        # The stale version that the removal was based on is now refused.
        with self.assertRaises(ValueError):
            self.service.remove_row(editor,self.pid,self.occurrence,0,page['version'])

    def test_a_table_that_is_read_only_for_its_stage_stays_so(self):
        occurrence,_,_=self._publish('source,target,value\nA,B,1\n',run_id='run-sim',operation='similarity',
            relative=('similarity','Tanimoto_morgan_compounds.csv'))
        page=self.service.table(self.token,self.pid,occurrence)
        with self.assertRaises(ValueError):
            self.service.remove_row(self.token,self.pid,occurrence,0,page['version'])


class ProjectionBackfillTests(Fixture):
    """F-14: every run gets its read projection without being opened."""

    def _run(self,run_id,status='succeeded'):
        stage=new_stage('similarity');stage.update(status=status,artifacts=[])
        with self.store.connect() as db:
            db.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,NULL)',
                (run_id,self.pid,None,status,json.dumps([stage]),time.time(),time.time()))

    def test_missing_projections_are_built_within_a_budget_and_only_once(self):
        for index in range(3):self._run('cold-%d'%index)
        self._run('active','running')
        pending=missing_projections(self.store)
        self.assertTrue({'cold-0','cold-1','cold-2','active'}<=set(pending))
        with self.store.connect() as db:
            before={row[0]:row[1] for row in db.execute('SELECT id,stages FROM runs')}
        first=backfill_projections(self.store,budget=1)
        self.assertEqual(len(first['built']),1)
        rest=backfill_projections(self.store)
        self.assertNotIn('active',first['built']+rest['built'])
        self.assertEqual(first['active'],0,'A ativa vem depois das frias e o orçamento parou antes dela.')
        self.assertEqual(rest['active'],1)
        self.assertEqual(missing_projections(self.store),['active'])
        done=backfill_projections(self.store)
        self.assertEqual(done['built'],[])
        self.assertEqual(done['refused'],[])
        with self.store.connect() as db:
            after={row[0]:row[1] for row in db.execute('SELECT id,stages FROM runs')}
            built={row[0] for row in db.execute('SELECT run_id FROM result_read_catalog')}
        self.assertEqual(before,after)
        self.assertTrue({'cold-0','cold-1','cold-2'}<=built)

    def test_one_unreadable_run_is_recorded_and_the_others_are_still_built(self):
        """#76: the obstacle is deterministic, so aborting blocked every run after it."""
        for index in range(3):self._run('cold-%d'%index)
        with self.store.connect() as db:
            db.execute("UPDATE runs SET stages='{not json' WHERE id='cold-1'")
        found=backfill_projections(self.store)
        # 'cold-2' comes after the unreadable one, which is the whole point.
        self.assertTrue({'cold-0','cold-2'}<=set(found['built']),
                        'A execução ilegível não pode impedir as seguintes.')
        self.assertNotIn('cold-1',found['built'])
        self.assertEqual([item['run_id'] for item in found['refused']],['cold-1'])
        self.assertRegex(found['refused'][0]['reason'],r'Error|Exception')
        self.assertEqual(found['pending'],len(found['built'])+len(found['refused']))
        with self.store.connect() as db:
            built={row[0] for row in db.execute('SELECT run_id FROM result_read_catalog')}
            encoded=db.execute("SELECT stages FROM runs WHERE id='cold-1'").fetchone()[0]
        self.assertTrue({'cold-0','cold-2'}<=built)
        self.assertNotIn('cold-1',built)
        # The authority is only read: the unreadable run is left exactly as it is.
        self.assertEqual(encoded,'{not json')
        # Repeating it is still useful, and still names the obstacle.
        again=backfill_projections(self.store)
        self.assertEqual(again['built'],[])
        self.assertEqual([item['run_id'] for item in again['refused']],['cold-1'])



class RevisionQueryTests(Fixture):
    """A run's metadata is read from an index, never from its row.

    ``runs.updated`` is stored after the stages JSON, so reading it from the
    row walks the whole JSON: about 100 ms per page on a run of 733 MB, paid by
    the service and again by the reader it wraps.
    """

    def _statements(self,call):
        statements=[];original=self.store.connect
        from contextlib import contextmanager
        @contextmanager
        def traced():
            with original() as db:
                db.set_trace_callback(statements.append)
                yield db
        with mock.patch.object(self.store,'connect',traced):call()
        return statements

    def test_every_revision_check_uses_the_covering_index(self):
        def calls():
            self.service.table(self.token,self.pid,self.occurrence,limit=5)
            self.store.result_revision(self.token,'run-one')
        checks={sql for sql in self._statements(calls)
                if 'FROM runs r' in sql and 'result_read_versions' in sql and 'updated' in sql}
        # The service, the compound reader, the read projection and the store.
        self.assertGreaterEqual(len(checks),4)
        with self.store.connect() as db:
            for sql in checks:
                plan=' '.join(row[3] for row in db.execute('EXPLAIN QUERY PLAN '+sql))
                self.assertIn('COVERING INDEX runs_metadata',plan,sql)

    def _connections_per_page(self):
        self.service.table(self.token,self.pid,self.occurrence,limit=5)
        opened=[];original=self.store.connect
        def counted():
            opened.append(1);return original()
        with mock.patch.object(self.store,'connect',counted):
            self.service.table(self.token,self.pid,self.occurrence,limit=5)
        return len(opened)

    def test_a_page_does_not_open_one_connection_per_file_of_the_stage(self):
        """A stage with hundreds of files cost one project lookup per file, per page."""
        few=self._connections_per_page()
        extra=[]
        for index in range(60):
            sibling=self.path.parent/('sibling_%02d.csv'%index);sibling.write_text(table(3));extra.append(str(sibling))
        with self.store.connect() as db:
            stages=json.loads(db.execute("SELECT stages FROM runs WHERE id='run-one'").fetchone()[0])
            stages[0]['artifacts']+=extra
            db.execute("UPDATE runs SET stages=?,updated=? WHERE id='run-one'",(json.dumps(stages),time.time()))
        self.service=QueryService(self.store)
        self.assertEqual(self._connections_per_page(),few)

    def test_an_existing_workspace_gains_the_index_when_opened(self):
        with self.store.connect() as db:db.execute('DROP INDEX runs_metadata')
        reopened=WorkspaceStore(self.tmp.name)
        with reopened.connect() as db:
            self.assertIsNotNone(db.execute("SELECT 1 FROM sqlite_master WHERE name='runs_metadata'").fetchone())



class VisualizationQueryTests(Fixture):
    """PHASE-06 (#13), ADR-011: graph and MD results addressed by occurrence."""

    def _graph(self):
        import networkx as nx
        import pandas as pd
        from biomolexplorer.visualizations import graph_view
        graph=nx.Graph([('CHEMBL1','CHEMBL2'),('CHEMBL2','CHEMBL3'),('CHEMBL4','CHEMBL5')])
        frame=pd.DataFrame({'molecule_chembl_id':['CHEMBL%d'%i for i in range(1,6)],'canonical_smiles':['C','CC','CCC','CCCC','CCCCC']})
        return self._publish(json.dumps(graph_view(graph,frame,'Morgan')),run_id='run-graph',operation='graphs',
            relative=('graphs','morgan.biomol-view.json'))

    def test_a_graph_by_occurrence_matches_the_reader(self):
        from biomolexplorer.result_files import ResultFiles
        occurrence,path,stage=self._graph()
        model=self.service.graph(self.token,self.pid,occurrence)
        self.assertEqual(model,ResultFiles(self.store).graph_model(self.token,self.pid,'run-graph',stage['id'],str(path)))
        self.assertEqual(sorted(model['mcc']),['CHEMBL1','CHEMBL2','CHEMBL3'])
        self.assertEqual({n['properties']['component'] for n in model['nodes']},{1,2})

    def test_the_graph_image_is_rendered_once(self):
        occurrence,_,_=self._graph()
        with mock.patch('caad.graph_results.report_png',return_value=b'\x89PNG fake') as render:
            first=self.service.graph_png(self.token,self.pid,occurrence)
            second=self.service.graph_png(self.token,self.pid,occurrence)
        self.assertEqual((first,second,render.call_count),(b'\x89PNG fake',b'\x89PNG fake',1))
        self.assertTrue(any(self.root.joinpath('.biomolexplorer/cache/views').rglob('*.view')))

    def test_a_table_is_not_served_as_a_graph(self):
        with self.assertRaises(ValueError):self.service.graph(self.token,self.pid,self.occurrence)
        with self.assertRaises(ValueError):self.service.md_pairs(self.token,self.pid,self.occurrence)

    def test_md_pairs_by_occurrence_follow_the_current_selection(self):
        keys=['a'*64,'b'*64]
        occurrence,_,stage=self._publish(json.dumps({'pairs':[{'id':key,'receptor':'R','ligand':'L%d'%i} for i,key in enumerate(keys)]}),
            run_id='run-md',operation='dynamics_dock6',relative=('md','dynamics_results.json'))
        current=dict(stage,parameters=dict(stage['parameters'],excluded_pairs=[keys[1]]))
        with self.store.connect() as db:
            db.execute('UPDATE projects SET pipeline=? WHERE id=?',(json.dumps([current]),self.pid))
        pairs=self.service.md_pairs(self.token,self.pid,occurrence)
        self.assertEqual([pair['id'] for pair in pairs],[keys[0]])

    def test_routine_dashboard_operations_do_not_scan_directories(self):
        """AC-06-03: the results tab, the listings, the pages and the cached
        renders find their files through the run and the catalog."""
        import os
        from biomolexplorer.result_files import ResultFiles
        occurrence,path,stage=self._graph()
        files=ResultFiles(self.store)
        def routine():
            self.store.list_result_runs(self.token,self.pid,limit=1)
            self.store.available_results(self.token,self.pid,include_checkpoints=True,review=True)
            self.store.list_result_runs(self.token,self.pid,limit=100)
            files.files(self.token,self.pid,'run-graph',stage['id'])
            files.graph_datasets(self.token,self.pid,'run-graph',stage['id'])
            files.files(self.token,self.pid,'run-one',self.stage['id'])
            self.service.table(self.token,self.pid,self.occurrence,limit=10)
            self.service.graph(self.token,self.pid,occurrence)
            self.service.graph_png(self.token,self.pid,occurrence)
        # The first pass imports the renderers and fills the cache.
        routine()
        def forbidden(*args,**kwargs):raise AssertionError('directory scan')
        with mock.patch.object(Path,'rglob',forbidden),mock.patch.object(Path,'glob',forbidden),\
                mock.patch.object(os,'walk',forbidden):
            routine()

    def test_visual_queries_check_membership(self):
        occurrence,_,_=self._graph()
        stranger=self.store.register('Stranger','stranger@example.org','stranger-password')
        for call in (self.service.graph,self.service.graph_png,self.service.md_pairs):
            with self.assertRaises(AccessDenied):call(stranger,self.pid,occurrence)


if __name__=='__main__':unittest.main()
