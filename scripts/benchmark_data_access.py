"""PHASE-05 (#12): golden equivalence and R_query on the reference projects.

The source workspace is opened read-only and never written.  Each selected run
is reproduced in a disposable workspace: its execution JSON, its real catalog
rows (``artifact_instances`` and ``artifact_entities``) and copies of its CSV
tables, under another root.  The copy is a relocation, so every answer given
there also shows that queries do not depend on paths.  Files are copied rather
than hard-linked: a link changes the ``ctime`` of the original inode and would
invalidate the user's own result indexes.

For every published CSV, ``QueryService.table`` is compared with the reader the
interface uses for that stage, on several pages: first, deep, sorted both ways
on a numeric and on a text column, searched, and walked with a cursor.  The
first page is also compared with the source file itself, and the version with
its SHA-256.

Usage:
    python scripts/benchmark_data_access.py --report measurements.json
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import statistics
import sys
import time

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from biomolexplorer.compound_tables import CompoundTables
from biomolexplorer.data_access import DOCKING_OPERATIONS,QueryService
from biomolexplorer.docking_results import DockingResults
from biomolexplorer.result_index import MIN_INDEX_BYTES
from biomolexplorer.result_tables import ResultTables
from biomolexplorer.workspace import AccessDenied,WorkspaceStore

ROOT=Path(__file__).resolve().parents[1]
BASELINE=ROOT/'docs/validation/artifact_architecture_assessment_2026-11-26/baseline.json'
# The latest succeeded run of each reference project; the medium project adds
# the run whose tables are above the index threshold.
DEFAULT_RUNS={'small':1,'medium-history':1,'medium':2,'large':1}
COMPARED=('rows','total','matched','version','columns','can_edit','name')


def sha256(path):
    value=hashlib.sha256()
    with open(path,'rb') as stream:
        for chunk in iter(lambda:stream.read(1<<20),b''):value.update(chunk)
    return value.hexdigest()


def median_seconds(action,repeats):
    samples=[]
    for _ in range(repeats):
        start=time.perf_counter();action();samples.append(time.perf_counter()-start)
    return statistics.median(samples)


def source_database(path):
    db=sqlite3.connect('file:'+str(path)+'?mode=ro',uri=True)
    db.row_factory=sqlite3.Row
    return db


def select_runs(source,project_id,count):
    """Most recent succeeded runs that published CSV tables."""
    runs=[]
    for row in source.execute("SELECT id FROM runs WHERE project_id=? AND status='succeeded' ORDER BY created DESC",(project_id,)):
        if source.execute("""SELECT 1 FROM artifact_instances WHERE project_id=? AND indexed_run_id=?
                AND storage_path LIKE '%.csv' LIMIT 1""",(project_id,row['id'])).fetchone():
            runs.append(row['id'])
        if len(runs)>=count:break
    if count>1:
        # Prefer runs of different sizes: the largest CSV volume as well.
        sized=[]
        for row in source.execute("SELECT id FROM runs WHERE project_id=? AND status='succeeded'",(project_id,)):
            total=0
            for (path,) in source.execute("""SELECT DISTINCT storage_path FROM artifact_instances
                    WHERE project_id=? AND indexed_run_id=? AND storage_path LIKE '%.csv'""",(project_id,row['id'])):
                try:total+=os.stat(path).st_size
                except OSError:pass
            sized.append((total,row['id']))
        largest=max(sized)[1] if sized else None
        if largest and largest not in runs:runs[-1]=largest
    return runs


def project_root(source,project_id,run_ids):
    row=source.execute('SELECT path FROM project_locations WHERE project_id=?',(project_id,)).fetchone()
    if row and Path(row['path']).is_dir():return str(Path(row['path']))
    # A project without a valid location (F-15): the common folder of its files.
    paths=[value for run_id in run_ids for (value,) in source.execute(
        'SELECT storage_path FROM artifact_instances WHERE project_id=? AND indexed_run_id=?',(project_id,run_id))]
    common=Path(os.path.commonpath(paths))
    while common.name!=project_id and common.parent!=common and not (common/'runs').is_dir():common=common.parent
    return str(common)


def reproduce(source,project_id,run_ids,work):
    """A disposable workspace holding the selected runs under another root."""
    if work.exists():shutil.rmtree(work)
    store=WorkspaceStore(work)
    token=store.register('Golden','golden@example.org','golden-password')
    pid=store.create_project(token,'golden '+project_id[:8])['id']
    old=project_root(source,project_id,run_ids);new=str(store.project_dir(pid))
    copied=0;copied_bytes=0;missing=0
    with store.connect() as db:
        # The project's current pipeline decides which saved outputs the readers
        # show (result_visibility.project_run): without it, every stage that
        # records its project_stage counts as removed and its tables are hidden.
        pipeline=source.execute('SELECT pipeline FROM projects WHERE id=?',(project_id,)).fetchone()['pipeline']
        db.execute('UPDATE projects SET pipeline=? WHERE id=?',(pipeline.replace(old,new),pid))
        columns=[row[1] for row in db.execute('PRAGMA table_info(artifact_instances)')]
        for run_id in run_ids:
            run=source.execute('SELECT * FROM runs WHERE id=?',(run_id,)).fetchone()
            stages=run['stages'].replace(old,new)
            db.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,?)',(run_id,pid,None,run['status'],stages,
                run['created'],run['updated'],run['error']))
            for row in source.execute('SELECT * FROM artifact_instances WHERE project_id=? AND indexed_run_id=?',(project_id,run_id)):
                values=dict(row);values['project_id']=pid
                original=values['storage_path'];values['storage_path']=original.replace(old,new)
                db.execute('INSERT OR REPLACE INTO artifact_instances ('+','.join(columns)+') VALUES ('+
                    ','.join('?' for _ in columns)+')',[values[name] for name in columns])
                if original.lower().endswith('.csv'):
                    target=Path(values['storage_path'])
                    if target.exists():continue
                    if not Path(original).is_file():missing+=1;continue
                    target.parent.mkdir(parents=True,exist_ok=True)
                    shutil.copyfile(original,target);copied+=1;copied_bytes+=target.stat().st_size
            for row in source.execute('''SELECT e.* FROM artifact_entities e JOIN artifact_instances i
                    ON i.project_id=e.project_id AND i.occurrence_id=e.occurrence_id
                    WHERE i.project_id=? AND i.indexed_run_id=?''',(project_id,run_id)):
                values=list(row);values[0]=pid
                db.execute('INSERT OR REPLACE INTO artifact_entities VALUES (?,?,?,?,?,?,?)',values)
    return store,token,pid,old,new,{'csv_copied':copied,'csv_bytes':copied_bytes,'csv_missing':missing}


def expected_reader(store,token,pid,run_id,stage_id,path,operation,readers):
    """The interface's rule, stated independently of the service."""
    if operation in DOCKING_OPERATIONS:return readers['docking']
    try:
        if any(table['path']==str(Path(path).resolve()) for table in readers['compounds'].tables(token,pid,run_id,stage_id)):
            return readers['compounds']
    except ValueError:pass
    return readers['results']


def page_specs(first):
    specs=[('first',dict(offset=0,limit=25))]
    total=first['matched']
    if total>25:specs.append(('deep',dict(offset=max(total-25,0),limit=25)))
    columns=first['columns'];rows=[row['properties'] for row in first['rows']]
    def numeric(column):
        values=[row.get(column) for row in rows if row.get(column) not in (None,'')]
        try:return bool(values) and all(float(value)==float(value) for value in values)
        except (TypeError,ValueError):return False
    number=next((column for column in ('score','normalized_score','value','vina','MW') if column in columns and numeric(column)),
                next((column for column in columns if numeric(column)),None))
    if number:
        specs.append(('numeric_asc',dict(sort_by=number,ascending=True,offset=0,limit=25)))
        specs.append(('numeric_desc',dict(sort_by=number,ascending=False,offset=min(25,total),limit=25)))
    text=next((column for column in ('molecule_chembl_id','receptor_id','source') if column in columns),columns[0] if columns else None)
    if text:specs.append(('text_desc',dict(sort_by=text,ascending=False,offset=0,limit=25)))
    if first['rows']:
        needle=(first['rows'][0]['id'] or str(next(iter(rows[0].values()),'')))[:6]
        if needle:specs.append(('search',dict(query=needle,offset=0,limit=25)))
    return specs


def stratified(service,tables,per_stage):
    """A deterministic sample: every table of a small stage, of a docking stage
    and above the index threshold; up to ``per_stage`` evenly spaced others."""
    stages={}
    for table in tables:stages.setdefault(table['stage_id'],[]).append(table)
    chosen=[];detail={}
    for stage_id,items in stages.items():
        operation=service._operation(items[0]['indexed_run_id'],stage_id)
        if len(items)<=per_stage or operation in DOCKING_OPERATIONS:
            kept=items
        else:
            large=[t for t in items if Path(t['storage_path']).is_file() and Path(t['storage_path']).stat().st_size>=MIN_INDEX_BYTES]
            rest=[t for t in items if t not in large]
            step=len(rest)/per_stage
            kept=large+[rest[int(i*step)] for i in range(per_stage)]
        chosen.extend(kept);detail[stage_id]={'operation':operation,'tables':len(items),'compared':len(kept)}
    return chosen,{'per_stage':per_stage,'tables':len(tables),'selected':len(chosen),'stages':detail}


def compare_project(store,token,pid,old,new,limit_tables=None,per_stage=None):
    service=QueryService(store)
    readers={'docking':DockingResults(store),'compounds':CompoundTables(store),'results':ResultTables(store)}
    with store.connect() as db:
        tables=[dict(row) for row in db.execute('''SELECT occurrence_id,indexed_run_id,stage_id,storage_path
            FROM artifact_instances WHERE project_id=? AND storage_path LIKE '%.csv' ORDER BY indexed_run_id,storage_path''',(pid,))]
    seen=set();summary={'tables':0,'not_exposed':0,'pages':0,'mismatches':[],'indexed_tables':0,
                        'source_mismatches':[],'by_reader':{}}
    if per_stage:tables,summary['sample']=stratified(service,tables,per_stage)
    started=time.perf_counter()
    for position,table in enumerate(tables[:limit_tables],1):
        # One line per table on stderr, so a long project can be followed.
        print(f'[{position}/{len(tables)}] {time.perf_counter()-started:.0f}s {Path(table["storage_path"]).name}',
              file=sys.stderr,flush=True)
        if table['occurrence_id'] in seen:continue
        seen.add(table['occurrence_id'])
        path=Path(table['storage_path'])
        if not path.is_file():continue
        operation=service._operation(table['indexed_run_id'],table['stage_id'])
        reader=expected_reader(store,token,pid,table['indexed_run_id'],table['stage_id'],path,operation,readers)
        name=type(reader).__name__
        call=lambda reader=reader,**options:reader.page(token,pid,table['indexed_run_id'],table['stage_id'],str(path),**options)
        try:expected=call(offset=0,limit=25)
        except (AccessDenied,ValueError) as error:
            # The reader does not expose this file to users (a nested receptor
            # table, an unpublished batch file); the service must refuse it too.
            try:
                service.table(token,pid,table['occurrence_id'],offset=0,limit=25)
                summary['mismatches'].append({'occurrence_id':table['occurrence_id'],'spec':'exposure',
                    'reader_error':type(error).__name__})
            except (AccessDenied,ValueError):summary['not_exposed']+=1
            continue
        summary['tables']+=1;summary['by_reader'][name]=summary['by_reader'].get(name,0)+1
        if path.stat().st_size>=MIN_INDEX_BYTES:summary['indexed_tables']+=1
        original=Path(str(path).replace(new,old,1))
        if expected['version']!=sha256(original):
            summary['source_mismatches'].append({'path':str(original),'check':'version'})
        with original.open(encoding='utf-8-sig',newline='') as stream:
            head=[row for _,row in zip(range(25),csv.DictReader(stream))]
        if [{key:row['properties'].get(key) for key in source} for row,source in zip(expected['rows'],head)]!=head:
            summary['source_mismatches'].append({'path':str(original),'check':'first_page'})
        for label,options in page_specs(expected):
            reference=call(**options)
            answer=service.table(token,pid,table['occurrence_id'],**options)
            summary['pages']+=1
            different=[key for key in COMPARED if answer[key]!=reference[key]]
            if different:summary['mismatches'].append({'occurrence_id':table['occurrence_id'],'spec':label,'keys':different})
            if label=='first' and answer['next_cursor']:
                following=service.table(token,pid,table['occurrence_id'],limit=25,cursor=answer['next_cursor'])
                offset=call(offset=25,limit=25)
                summary['pages']+=1
                if following['rows']!=offset['rows']:
                    summary['mismatches'].append({'occurrence_id':table['occurrence_id'],'spec':'cursor'})
    return summary


def latency(store,token,pid,repeats):
    """R_query: the service against the reader it wraps, warm and cold."""
    service=QueryService(store)
    with store.connect() as db:
        rows=[dict(row) for row in db.execute('''SELECT occurrence_id,indexed_run_id,stage_id,storage_path
            FROM artifact_instances WHERE project_id=? AND storage_path LIKE '%.csv' ''',(pid,))]
    sized=sorted(((Path(row['storage_path']).stat().st_size,row) for row in rows if Path(row['storage_path']).is_file()),
                 key=lambda item:item[0])
    chosen={}
    for label,predicate in (('indexed',lambda size:size>=MIN_INDEX_BYTES),('in_memory',lambda size:size<MIN_INDEX_BYTES)):
        for size,row in reversed(sized):
            if not predicate(size):continue
            try:
                page=service.table(token,pid,row['occurrence_id'],limit=25)
                if page['rows']:chosen[label]=(size,row);break
            except (AccessDenied,ValueError):continue
    result={}
    for label,(size,row) in chosen.items():
        address=service.locate(token,pid,row['occurrence_id'])
        reader=service._reader_for(token,pid,address)
        sort=next((column for column in ('score','normalized_score','value') if column in
                   service.table(token,pid,row['occurrence_id'],limit=1)['columns']),None)
        options=dict(offset=0,limit=25,sort_by=sort,ascending=True)
        direct=lambda:reader.page(token,pid,address['run_id'],address['stage_id'],address['filename'],**options)
        wrapped=lambda:service.table(token,pid,row['occurrence_id'],**options)
        direct();wrapped()
        def cold():QueryService(store).table(token,pid,row['occurrence_id'],**options)
        result[label]={'bytes':size,'reader_seconds':median_seconds(direct,repeats),
            'service_seconds':median_seconds(wrapped,repeats),
            'service_cold_seconds':median_seconds(cold,repeats),
            'locate_seconds':median_seconds(lambda:service.locate(token,pid,row['occurrence_id']),repeats)}
        result[label]['overhead_seconds']=result[label]['service_seconds']-result[label]['reader_seconds']
    # An entity query: every docking score of the most docked compound.
    with store.connect() as db:
        top=db.execute('''SELECT e.entity_id,count(*) FROM artifact_entities e JOIN artifact_instances i
            ON i.project_id=e.project_id AND i.occurrence_id=e.occurrence_id
            WHERE e.project_id=? AND e.entity_type='compound' AND i.storage_path LIKE '%docking_results.csv'
            GROUP BY e.entity_id ORDER BY 2 DESC LIMIT 1''',(pid,)).fetchone()
    if top:
        compound=top[0];answer=service.docking_scores(token,pid,compound)
        result['docking_scores']={'compound':compound,'rows':len(answer['rows']),'complete':answer['complete'],
            'seconds':median_seconds(lambda:service.docking_scores(token,pid,compound),max(1,repeats//2))}
    return result


def projection_cost(store,pid):
    """F-14: the first read of a run without its projection, then the next."""
    from biomolexplorer.result_catalog import read_proofs
    result={}
    with store.connect() as db:
        run_ids=[row[0] for row in db.execute('SELECT id FROM runs WHERE project_id=?',(pid,))]
        db.execute('DELETE FROM result_read_catalog WHERE run_id IN (SELECT id FROM runs WHERE project_id=?)',(pid,))
    for run_id in run_ids:
        start=time.perf_counter();read_proofs(store,run_id);cold=time.perf_counter()-start
        start=time.perf_counter();read_proofs(store,run_id);warm=time.perf_counter()-start
        result[run_id]={'without_projection_seconds':cold,'with_projection_seconds':warm}
    return result


def query_plans(source,project_id):
    """Plans of the catalog queries the service issues, on the real catalog."""
    occurrence=source.execute('SELECT occurrence_id FROM artifact_instances WHERE project_id=? LIMIT 1',(project_id,)).fetchone()
    occurrence=occurrence[0] if occurrence else ''
    statements={
        'locate':('''SELECT indexed_run_id,stage_id,storage_path,artifact_type,output_port,content_sha256
            FROM artifact_instances WHERE project_id=? AND occurrence_id=? ORDER BY created''',(project_id,occurrence)),
        'entity':('''SELECT occurrence_id,qualifiers FROM artifact_entities
            WHERE project_id=? AND entity_type=? AND entity_id=?''',(project_id,'compound','CHEMBL1')),
        'entity_instances':('''SELECT * FROM artifact_instances WHERE project_id=? AND occurrence_id IN (?) ORDER BY created''',
            (project_id,occurrence)),
        'compound_stages':('''SELECT DISTINCT indexed_run_id,stage_id FROM artifact_instances
            WHERE project_id=? ORDER BY indexed_run_id,stage_id''',(project_id,)),
        'stage_occurrences':('''SELECT storage_path,occurrence_id FROM artifact_instances
            WHERE project_id=? AND stage_id=? AND indexed_run_id=?''',(project_id,'s','r')),
    }
    return {name:[row[3] for row in source.execute('EXPLAIN QUERY PLAN '+sql,values)]
            for name,(sql,values) in statements.items()}


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--database',type=Path,default=Path.home()/'.local/share/biomolexplorer/workspace.sqlite3')
    parser.add_argument('--work',type=Path,default=Path.home()/'.cache/bme-probe/phase05-golden')
    parser.add_argument('--projects',nargs='*',default=list(DEFAULT_RUNS))
    parser.add_argument('--repeats',type=int,default=7)
    parser.add_argument('--report',type=Path,required=True)
    parser.add_argument('--per-stage',type=int,default=None,
                        help='compare a stratified sample of at most N ordinary tables per stage (all by default)')
    args=parser.parse_args()
    baseline=json.loads(BASELINE.read_text())
    source=source_database(args.database)
    report={'generated_unix':time.time(),'repeats':args.repeats,'source_read_only':True,'projects':{}}
    if args.report.exists():
        # Projects measured by an earlier invocation are kept, so large projects can run one at a time.
        report['projects'].update(json.loads(args.report.read_text()).get('projects',{}))
    args.report.parent.mkdir(parents=True,exist_ok=True)
    started=time.perf_counter()
    for name in args.projects:
        project_id=baseline['projects'][name]['project_id']
        run_ids=select_runs(source,project_id,DEFAULT_RUNS.get(name,1))
        if not run_ids:
            report['projects'][name]={'project_id':project_id,'skipped':'no succeeded run with CSV tables'};continue
        phase=project_started=time.perf_counter()
        store,token,pid,old,new,copy=reproduce(source,project_id,run_ids,args.work/name)
        entry={'project_id':project_id,'runs':run_ids,'copy':copy,'reproduce_seconds':time.perf_counter()-phase}
        phase=time.perf_counter()
        entry['projection']=projection_cost(store,pid)
        entry['equivalence']=compare_project(store,token,pid,old,new,per_stage=args.per_stage)
        entry['equivalence_seconds']=time.perf_counter()-phase
        entry['latency']=latency(store,token,pid,args.repeats)
        entry['query_plans']=query_plans(source,project_id)
        baseline_project=baseline['projects'][name]
        entry['baseline']={key:baseline_project[key]['warm']['median'] for key in
            ('indexed_entity_lookup_x50','indexed_content_lookup_x50','indexed_stage_artifacts') if key in baseline_project}
        report['projects'][name]=entry
        if not entry['equivalence']['tables']:
            # Nothing compared is not a pass: the reproduction hid every table.
            entry['warning']='no table compared'
            print(name,'WARNING: no table compared; check the reproduction',file=sys.stderr,flush=True)
        print(name,json.dumps({key:entry[key] for key in ('runs','copy')}),
              'tables',entry['equivalence']['tables'],'pages',entry['equivalence']['pages'],
              'mismatches',len(entry['equivalence']['mismatches']),flush=True)
        shutil.rmtree(args.work/name,ignore_errors=True)
        entry['elapsed_seconds']=time.perf_counter()-project_started
        args.report.write_text(json.dumps(report,indent=1,sort_keys=True)+'\n')
    report['elapsed_seconds']=time.perf_counter()-started
    source.close()
    args.report.write_text(json.dumps(report,indent=1,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
