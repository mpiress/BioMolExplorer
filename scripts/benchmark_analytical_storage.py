"""PHASE-05 (#12), ADR-006: is a columnar format or a lower index threshold justified?

Two questions are measured on the real tables of the local workspace, which is
opened read-only:

1. Does the existing ``ResultIndex`` already answer a page quickly enough that a
   columnar format (Parquet, with ``pyarrow``) has no latency left to remove?
   One table of four size classes is copied to a probe folder and paged there:
   first page, sorted page, deep page and searched page, against reading and
   sorting the whole CSV in Python.
2. Should tables below ``MIN_INDEX_BYTES`` be indexed too?  The cost is counted
   over every CSV of the workspace's projects.

Usage:
    python scripts/benchmark_analytical_storage.py --report storage.json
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
from biomolexplorer.result_index import MIN_INDEX_BYTES,ResultIndex

CLASSES=(('large',4*1024*1024,None),('threshold',400*1024,MIN_INDEX_BYTES),
         ('small',40*1024,120*1024),('tiny',4*1024,20*1024))


def digest(stream):
    """The version digest ``CompoundTables`` passes to the index."""
    value=hashlib.sha256()
    for chunk in iter(lambda:stream.read(1<<20),b''):value.update(chunk)
    stream.seek(0)
    return value.hexdigest()


def project_roots(database):
    db=sqlite3.connect('file:'+str(database)+'?mode=ro',uri=True)
    try:
        return [Path(row[0]) for row in db.execute('''SELECT l.path FROM project_locations l
            JOIN projects p ON p.id=l.project_id WHERE p.deleted=0''') if Path(row[0]).is_dir()]
    finally:db.close()


def csv_files(roots):
    for root in roots:
        for path in root.rglob('*.csv'):
            try:yield path.stat().st_size,path
            except OSError:continue


def median(action,repeats):
    samples=[]
    for _ in range(repeats):
        start=time.perf_counter();action();samples.append(time.perf_counter()-start)
    return statistics.median(samples)


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--database',type=Path,default=Path.home()/'.local/share/biomolexplorer/workspace.sqlite3')
    parser.add_argument('--work',type=Path,default=Path.home()/'.cache/bme-probe/phase05-storage')
    parser.add_argument('--repeats',type=int,default=5)
    parser.add_argument('--report',type=Path,required=True)
    args=parser.parse_args()
    shutil.rmtree(args.work,ignore_errors=True);(args.work/'tables').mkdir(parents=True)
    files=sorted(csv_files(project_roots(args.database)),reverse=True)
    report={'generated_unix':time.time(),'repeats':args.repeats,'min_index_bytes':MIN_INDEX_BYTES,'libraries':{}}
    for name in ('pyarrow','pandas','duckdb','polars'):
        try:report['libraries'][name]=getattr(__import__(name),'__version__','?')
        except ImportError:report['libraries'][name]=None
    chosen={}
    for size,path in files:
        for label,low,high in CLASSES:
            if label not in chosen and size>=low and (high is None or size<high):chosen[label]=(size,path)
    report['tables']={}
    for label,(size,origin) in sorted(chosen.items()):
        local=args.work/'tables'/(label+'.csv');shutil.copyfile(origin,local)
        with local.open(encoding='utf-8-sig',newline='') as stream:rows=sum(1 for _ in csv.reader(stream))-1
        start=time.perf_counter();index=ResultIndex(args.work,local,digest);index.page(0,25,'',None,True,False)
        build=time.perf_counter()-start
        columns=index.metadata['fields']
        sortable=next((column for column in columns if column!='canonical_smiles'),columns[0])
        def whole():
            with local.open(encoding='utf-8-sig',newline='') as stream:data=list(csv.DictReader(stream))
            data.sort(key=lambda row:row.get(sortable) or '')
            return data[:25]
        report['tables'][label]={'bytes':size,'rows':rows,'columns':len(columns),'indexed_today':size>=MIN_INDEX_BYTES,
            'index_build_seconds':build,'index_bytes':index.database.stat().st_size,
            'first_page_seconds':median(lambda:index.page(0,25,'',None,True,False),args.repeats),
            'sorted_page_seconds':median(lambda:index.page(0,25,'',sortable,True,False),args.repeats),
            'deep_page_seconds':median(lambda:index.page(max(rows-25,0),25,'',sortable,True,False),args.repeats),
            'search_page_seconds':median(lambda:index.page(0,25,'CHEMBL',None,True,False),args.repeats),
            'read_and_sort_whole_seconds':median(whole,max(1,args.repeats//2))}
    below=[size for size,_ in files if size<MIN_INDEX_BYTES];above=[size for size,_ in files if size>=MIN_INDEX_BYTES]
    builds=[value['index_build_seconds'] for value in report['tables'].values() if not value['indexed_today']]
    ratios=[value['index_bytes']/value['bytes'] for value in report['tables'].values() if not value['indexed_today']]
    report['threshold']={'below_files':len(below),'below_bytes':sum(below),'above_files':len(above),
        'above_bytes':sum(above),'build_seconds_each':statistics.median(builds) if builds else None,
        'index_to_source_ratio':statistics.median(ratios) if ratios else None}
    if builds:
        report['threshold']['estimated_build_seconds']=len(below)*report['threshold']['build_seconds_each']
        report['threshold']['estimated_index_bytes']=sum(below)*report['threshold']['index_to_source_ratio']
    shutil.rmtree(args.work,ignore_errors=True)
    args.report.parent.mkdir(parents=True,exist_ok=True)
    args.report.write_text(json.dumps(report,indent=1,sort_keys=True)+'\n')
    print(json.dumps(report,indent=1,sort_keys=True))


if __name__=='__main__':
    main()
