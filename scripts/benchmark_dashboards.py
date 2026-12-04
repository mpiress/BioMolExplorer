"""PHASE-06 (#13): latency and directory scans of the results dashboards.

Each reference project is replayed, as in ``benchmark_data_access.py``, into a
disposable workspace under another root: the run JSON, the project pipeline,
the catalog rows and a copy of **every file the run references** (graphs,
poses, receptors and MD outputs, not only the CSV tables).  The source
workspace is opened read-only and never written.

The script then calls, in the order the results screen does, the backend
operation behind each dashboard: opening the results tab, opening a block
editor, and expanding one stage of every operation the run has.  Every
project is measured in a fresh process, so the first call is what a user
pays after opening the application; the warm figure is the median of the
following repetitions.  ``Path.rglob``, ``Path.glob``, ``Path.iterdir`` and
``os.walk`` are counted per operation.

Usage:
    python scripts/benchmark_dashboards.py --report measurements.json
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import signal
import statistics
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'));sys.path.insert(0,str(ROOT/'scripts'))
import benchmark_data_access as golden

COMPOUND_OPERATIONS=('retrieve_compounds','retrieve_pubchem','expand_similar_compounds')
DOCKING_OPERATIONS=('docking_vina','docking_dock6','consensus')


class Scans:
    """Counts recursive and listing directory scans while installed.

    Scans of directories outside ``root`` (the replayed workspace), such as
    a library reading its own data on first import, are counted under an
    ``external:`` label, and listings of the disposable cache directory
    (its size bound) under ``cache:``: only the others scan project results.
    """

    def __init__(self,root=None):
        self.counts={}
        self.root=str(root) if root else None
        self._originals=[]

    def install(self):
        def wrap(owner,name,label):
            original=getattr(owner,name)
            def counted(*args,**kwargs):
                target=str(args[0]) if args else ''
                if self.root and not target.startswith(self.root):key='external:'+label
                elif '/.biomolexplorer/cache/' in target:key='cache:'+label
                else:key=label
                self.counts[key]=self.counts.get(key,0)+1
                return original(*args,**kwargs)
            setattr(owner,name,counted);self._originals.append((owner,name,original))
        wrap(Path,'rglob','rglob');wrap(Path,'glob','glob');wrap(Path,'iterdir','iterdir');wrap(os,'walk','os.walk')

    def take(self):
        counts,self.counts=self.counts,{}
        return counts


def copy_referenced(source,project_id,run_ids,old,new):
    """Copy every file under the project root that the run JSON names."""
    copied=0;size=0
    for run_id in run_ids:
        stages=json.loads(source.execute('SELECT stages FROM runs WHERE id=?',(run_id,)).fetchone()[0])
        pending=[stages]
        while pending:
            value=pending.pop()
            if isinstance(value,dict):pending.extend(value.values())
            elif isinstance(value,list):pending.extend(value)
            elif isinstance(value,str) and value.startswith(old+'/'):
                original=Path(value);target=Path(new+value[len(old):])
                if target.exists() or not original.is_file():continue
                target.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(original,target);copied+=1;size+=target.stat().st_size
        del stages
    return {'files':copied,'bytes':size}


class TimeLimit(Exception):
    pass


def _expired(signum,frame):
    raise TimeLimit()


def timed(scans,call,limit=None):
    scans.take();started=time.perf_counter()
    if limit:signal.signal(signal.SIGALRM,_expired);signal.setitimer(signal.ITIMER_REAL,limit)
    try:value=call();error=None
    except TimeLimit:value=None;error='time limit'
    except Exception as exc:value=None;error=f'{type(exc).__name__}: {exc}'[:300]
    finally:
        if limit:signal.setitimer(signal.ITIMER_REAL,0)
    return value,time.perf_counter()-started,scans.take(),error


def measure(name,operations,repeats,scans,limit=None,renew=None,only=None):
    """First call and warm median of each (label, call) in order.

    A call still running after ``limit`` seconds is interrupted and recorded
    as ``timed_out`` (its true cost is above the limit); ``renew`` opens a
    new session before every operation, so a slow one cannot expire the
    session of those that follow.
    """
    results={}
    for label,call in operations:
        if only and not any(label.startswith(prefix) for prefix in only):continue
        if renew:renew()
        value,first,counts,error=timed(scans,call,limit)
        entry={'first_seconds':first,'scans':counts}
        if error=='time limit':
            entry['timed_out']=True;results[label]=entry
            print(f'  {name} {label}: over {limit:.0f}s (interrupted)',file=sys.stderr,flush=True);continue
        if error:entry['error']=error;results[label]=entry;continue
        warm=[timed(scans,call)[1] for _ in range(repeats)]
        entry.update(warm_median_seconds=statistics.median(warm),
                     warm_stdev_seconds=statistics.stdev(warm) if len(warm)>1 else 0.0)
        results[label]=entry
        print(f'  {name} {label}: first {first:.3f}s warm {entry["warm_median_seconds"]:.3f}s scans {counts}',
              file=sys.stderr,flush=True)
    return results


def child(args):
    from biomolexplorer.compound_tables import CompoundTables
    from biomolexplorer.docking_results import DockingResults
    from biomolexplorer.md_results import MDResults
    from biomolexplorer.pose_results import PoseValidationResults
    from biomolexplorer.redocking_results import RedockingResults
    from biomolexplorer.result_files import ResultFiles
    baseline=json.loads(golden.BASELINE.read_text())
    source=golden.source_database(args.database)
    project_id=baseline['projects'][args.project]['project_id']
    run_ids=golden.select_runs(source,project_id,golden.DEFAULT_RUNS.get(args.project,1))
    work=args.work/args.project
    started=time.perf_counter()
    store,token,pid,old,new,csv_copy=golden.reproduce(source,project_id,run_ids,work)
    extra=copy_referenced(source,project_id,run_ids,old,new)
    entry={'project_id':project_id,'runs':run_ids,'copy':{'csv':csv_copy,'other':extra},
           'reproduce_seconds':time.perf_counter()-started}
    source.close()
    scans=Scans();scans.install()
    files=ResultFiles(store)
    operations=[
        ('open_results_tab',lambda:(store.list_result_runs(token,pid,limit=1),
            store.available_results(token,pid,include_checkpoints=True,review=True))),
        ('open_block_editor',lambda:store.list_result_runs(token,pid,limit=100)),
    ]
    stages={}
    for run_id in run_ids:
        run=store.get_result_run(token,run_id)
        for stage in run['stages']:
            if stage.get('status')=='succeeded':stages.setdefault(stage['operation'],(run_id,stage['id']))
    entry['operations']=sorted(stages)
    entry['stages']={operation:list(pair) for operation,pair in stages.items()}

    def first_table(reader,rid,sid):
        tables=reader.tables(token,pid,rid,sid)
        return tables[0]['path'] if tables else None

    for operation,(rid,sid) in sorted(stages.items()):
        prefix=operation+'.'
        operations.append((prefix+'files',lambda rid=rid,sid=sid:files.files(token,pid,rid,sid)))
        if operation in COMPOUND_OPERATIONS:
            reader=CompoundTables(store)
            operations.append((prefix+'tables',lambda r=reader,rid=rid,sid=sid:r.tables(token,pid,rid,sid)))
            path=first_table(reader,rid,sid)
            if path:operations.append((prefix+'page',lambda r=reader,rid=rid,sid=sid,p=path:r.page(token,pid,rid,sid,p,limit=25)))
        elif operation in DOCKING_OPERATIONS:
            reader=DockingResults(store)
            operations.append((prefix+'tables',lambda r=reader,rid=rid,sid=sid:r.tables(token,pid,rid,sid)))
            path=first_table(reader,rid,sid)
            if path:
                operations.append((prefix+'page',lambda r=reader,rid=rid,sid=sid,p=path:r.page(token,pid,rid,sid,p,limit=25)))
                page=reader.page(token,pid,rid,sid,path,limit=1)
                if page['rows']:
                    row=page['rows'][0]
                    column='vina_pose' if row['properties'].get('vina_pose') else 'conformer_file'
                    operations.append((prefix+'scene',lambda r=reader,rid=rid,sid=sid,p=path,row=row,version=page['version'],column=column:
                        r.scene(token,pid,rid,sid,table=p,index=row['index'],version=version,column=column)))
        elif operation=='redocking':
            reader=RedockingResults(store)
            operations.append((prefix+'simulations',lambda r=reader,rid=rid,sid=sid:r.simulations(token,pid,rid,sid)))
            simulations=reader.simulations(token,pid,rid,sid)
            if simulations:
                key=simulations[0]['id']
                operations.append((prefix+'scene',lambda r=reader,rid=rid,sid=sid,key=key:r.scene(token,pid,rid,sid,key)))
        elif operation=='pose_validation':
            reader=PoseValidationResults(store)
            operations.append((prefix+'report',lambda r=reader,rid=rid,sid=sid:r.report(token,pid,rid,sid)))
        elif operation=='dynamics_dock6':
            reader=MDResults(store)
            operations.append((prefix+'pairs',lambda r=reader,rid=rid,sid=sid:r.pairs(token,pid,rid,sid)))
        elif operation=='admet':
            operations.append((prefix+'datasets',lambda rid=rid,sid=sid:files.admet_datasets(token,pid,rid,sid)))
            datasets=files.admet_datasets(token,pid,rid,sid)
            if datasets:
                path=datasets[0]['path']
                operations.append((prefix+'model',lambda rid=rid,sid=sid,p=path:files.admet_model(token,pid,rid,sid,p,'all')))
                operations.append((prefix+'png',lambda rid=rid,sid=sid,p=path:files.admet_png(token,pid,rid,sid,p,'all')))
        elif operation=='graphs':
            operations.append((prefix+'datasets',lambda rid=rid,sid=sid:files.graph_datasets(token,pid,rid,sid)))
            datasets=[d for d in files.graph_datasets(token,pid,rid,sid) if not d.get('unavailable')]
            if datasets:
                path=datasets[0]['path']
                operations.append((prefix+'model',lambda rid=rid,sid=sid,p=path:files.graph_model(token,pid,rid,sid,p)))
                operations.append((prefix+'png',lambda rid=rid,sid=sid,p=path:files.graph_png(token,pid,rid,sid,p)))
    # The setup calls above warmed some caches; a new process for the
    # measured sequence keeps "first" honest.
    entry['plan']=[label for label,_ in operations]
    return store,token,pid,entry,operations,scans


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--database',type=Path,default=Path.home()/'.local/share/biomolexplorer/workspace.sqlite3')
    parser.add_argument('--work',type=Path,default=Path.home()/'.cache/bme-probe/phase06-dashboards')
    parser.add_argument('--projects',nargs='*',default=list(golden.DEFAULT_RUNS))
    parser.add_argument('--repeats',type=int,default=5)
    parser.add_argument('--report',type=Path)
    parser.add_argument('--limit',type=float,default=300.0,help='seconds before a call is interrupted (default 300)')
    parser.add_argument('--only',nargs='*',help='measure only operations whose label starts with one of these')
    parser.add_argument('--keep',action='store_true',help='keep the replayed workspace (for profiling)')
    parser.add_argument('--project',help=argparse.SUPPRESS)
    parser.add_argument('--stage',choices=('prepare','measure'),help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.stage=='prepare':
        _,_,_,entry,_,_=child(args)
        print(json.dumps(entry));return
    if args.stage=='measure':
        # Reopen the prepared workspace in a fresh process and measure.
        import biomolexplorer.workspace as workspace_module
        prepared=json.loads(sys.stdin.read())
        store=workspace_module.WorkspaceStore(args.work/args.project)
        operations,renew=rebuild(store,prepared)
        scans=Scans(args.work/args.project);scans.install()
        prepared['dashboards']=measure(args.project,operations,args.repeats,scans,args.limit,renew,args.only)
        print(json.dumps(prepared));return
    report={'generated_unix':time.time(),'repeats':args.repeats,'source_read_only':True,'projects':{}}
    if args.report and args.report.exists():
        report['projects'].update(json.loads(args.report.read_text()).get('projects',{}))
    environment=dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
    for name in args.projects:
        base=[sys.executable,__file__,'--database',str(args.database),'--work',str(args.work),
              '--repeats',str(args.repeats),'--limit',str(args.limit),'--project',name]+(['--only',*args.only] if args.only else [])
        prepared=subprocess.run(base+['--stage','prepare'],capture_output=True,text=True,env=environment)
        if prepared.returncode:sys.exit(f'{name}: preparation failed\n{prepared.stderr}')
        measured=subprocess.run(base+['--stage','measure'],input=prepared.stdout,capture_output=True,text=True,env=environment)
        sys.stderr.write(measured.stderr)
        if measured.returncode:sys.exit(f'{name}: measurement failed')
        result=json.loads(measured.stdout)
        if args.only and name in report['projects']:
            # A partial run updates only the operations it measured.
            report['projects'][name]['dashboards'].update(result['dashboards']);result=report['projects'][name]
        report['projects'][name]=result
        if not args.keep:shutil.rmtree(args.work/name,ignore_errors=True)
        if args.report:
            args.report.parent.mkdir(parents=True,exist_ok=True)
            args.report.write_text(json.dumps(report,indent=1,sort_keys=True)+'\n')
        print(name,'measured',len(report['projects'][name]['dashboards']),'operations',flush=True)


def rebuild(store,prepared):
    """The measured operations, rebuilt from the plan in a fresh process,
    and a function that renews the session they use."""
    token=None
    def renew():
        nonlocal token
        token=store.login('golden@example.org','golden-password')
    renew()
    from biomolexplorer.compound_tables import CompoundTables
    from biomolexplorer.docking_results import DockingResults
    from biomolexplorer.md_results import MDResults
    from biomolexplorer.pose_results import PoseValidationResults
    from biomolexplorer.redocking_results import RedockingResults
    from biomolexplorer.result_files import ResultFiles
    with store.connect() as db:
        pid=db.execute('SELECT id FROM projects').fetchone()[0]
    files=ResultFiles(store);readers={}
    def reader(kind):
        if kind not in readers:readers[kind]={'compounds':CompoundTables,'docking':DockingResults,'md':MDResults,
            'pose':PoseValidationResults,'redocking':RedockingResults}[kind](store)
        return readers[kind]
    stages={operation:tuple(pair) for operation,pair in prepared['stages'].items()}
    operations=[]
    lazy={}
    def remember(key,make):
        if key not in lazy:lazy[key]=make()
        return lazy[key]
    for label in prepared['plan']:
        if label=='open_results_tab':
            operations.append((label,lambda:(store.list_result_runs(token,pid,limit=1),
                store.available_results(token,pid,include_checkpoints=True,review=True))));continue
        if label=='open_block_editor':
            operations.append((label,lambda:store.list_result_runs(token,pid,limit=100)));continue
        operation,action=label.rsplit('.',1);rid,sid=stages[operation]
        if action=='files':call=lambda rid=rid,sid=sid:files.files(token,pid,rid,sid)
        elif action=='tables':
            kind='docking' if operation in DOCKING_OPERATIONS else 'compounds'
            call=lambda k=kind,rid=rid,sid=sid:reader(k).tables(token,pid,rid,sid)
        elif action=='page':
            kind='docking' if operation in DOCKING_OPERATIONS else 'compounds'
            def call(k=kind,rid=rid,sid=sid,op=operation):
                path=remember(op+'.path',lambda:reader(k).tables(token,pid,rid,sid)[0]['path'])
                return reader(k).page(token,pid,rid,sid,path,limit=25)
        elif action=='scene' and operation in DOCKING_OPERATIONS:
            def call(rid=rid,sid=sid,op=operation):
                path=remember(op+'.path',lambda:reader('docking').tables(token,pid,rid,sid)[0]['path'])
                page=remember(op+'.row',lambda:reader('docking').page(token,pid,rid,sid,path,limit=1))
                row=page['rows'][0];column='vina_pose' if row['properties'].get('vina_pose') else 'conformer_file'
                return reader('docking').scene(token,pid,rid,sid,table=path,index=row['index'],version=page['version'],column=column)
        elif action=='simulations':call=lambda rid=rid,sid=sid:reader('redocking').simulations(token,pid,rid,sid)
        elif action=='scene':
            def call(rid=rid,sid=sid,op=operation):
                key=remember(op+'.key',lambda:reader('redocking').simulations(token,pid,rid,sid)[0]['id'])
                return reader('redocking').scene(token,pid,rid,sid,key)
        elif action=='report':call=lambda rid=rid,sid=sid:reader('pose').report(token,pid,rid,sid)
        elif action=='pairs':call=lambda rid=rid,sid=sid:reader('md').pairs(token,pid,rid,sid)
        elif action=='datasets' and operation=='admet':call=lambda rid=rid,sid=sid:files.admet_datasets(token,pid,rid,sid)
        elif action=='datasets':call=lambda rid=rid,sid=sid:files.graph_datasets(token,pid,rid,sid)
        elif action in ('model','png'):
            def call(rid=rid,sid=sid,op=operation,action=action):
                if op=='admet':
                    path=remember(op+'.path',lambda:files.admet_datasets(token,pid,rid,sid)[0]['path'])
                    return (files.admet_model if action=='model' else files.admet_png)(token,pid,rid,sid,path,'all')
                path=remember(op+'.path',lambda:next(d['path'] for d in files.graph_datasets(token,pid,rid,sid) if not d.get('unavailable')))
                return (files.graph_model if action=='model' else files.graph_png)(token,pid,rid,sid,path)
        else:raise ValueError(label)
        operations.append((label,call))
    return operations,renew


if __name__=='__main__':
    main()
