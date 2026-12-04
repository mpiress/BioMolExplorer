"""Read-only integrity assessment of the catalog, the files and the stores.

REQ-INT-001 asks for missing content, hash mismatches, orphaned objects,
dangling references (project locations included) and divergence between the
catalog and the run JSON to be detected.  This module detects them and
reports them.  It repairs nothing: a repair is a decision, and
``recovery.rebuild_catalog`` and ``lifecycle`` take it explicitly.

The assessment only reads.  It takes an open SQLite connection, so the same
code runs inside the service and from ``scripts/assess_integrity.py`` against
a database opened with ``mode=ro``; it issues ``SELECT`` statements only.  The
authority on what a run published is the run JSON (ADR-012): the catalog
rows are compared with it, never the other way round.

Hashing every file of a large project reads every byte, so it is opt-in
(``content=True``).  Without it, a mismatch is detected from the recorded
size, which is free with the ``stat`` the presence check already makes.
Reading every history snapshot is also opt-in (``history=True``): a project
whose history predates compact snapshots holds hundreds of gigabytes of them.
"""
import json
import time
from pathlib import Path

ERROR='error'
WARNING='warning'
INFO='info'

KINDS={
    'dangling_location':ERROR,
    'missing_content':ERROR,
    'hash_mismatch':ERROR,
    'catalog_divergence':ERROR,
    'dangling_reference':ERROR,
    'unreadable_run':ERROR,
    'orphaned_object':WARNING,
    'unindexed_run':WARNING,
    'interrupted_transaction':WARNING,
    'missing_artifact_records':INFO,
    'retained_deleted_project':INFO,
}

# Findings kept per kind; the count is always complete.
DETAIL_LIMIT=200


class Report:
    def __init__(self):
        self.findings=[];self.counts={};self.started=time.time();self.scanned={}

    def add(self,kind,project_id,subject,**detail):
        self.counts[kind]=self.counts.get(kind,0)+1
        if self.counts[kind]<=DETAIL_LIMIT:
            self.findings.append(dict(kind=kind,severity=KINDS[kind],project_id=project_id,
                                      subject=str(subject),detail=detail))

    def scan(self,name,count=1):
        self.scanned[name]=self.scanned.get(name,0)+count

    def result(self,**context):
        severities={}
        for kind,count in self.counts.items():
            severities[KINDS[kind]]=severities.get(KINDS[kind],0)+count
        return dict(schema=1,generated=time.time(),seconds=round(time.time()-self.started,3),
                    clean=not any(KINDS[kind]==ERROR for kind in self.counts),
                    counts=dict(sorted(self.counts.items())),severities=severities,
                    scanned=self.scanned,findings=self.findings,**context)


def _tables(db):
    return {row[0] for row in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}


def _digest(path):
    from .stage_cache import file_digest
    return file_digest(path)


def _size(path):
    import stat
    try:
        info=Path(path).stat()
    except OSError:
        return None
    return info.st_size if stat.S_ISREG(info.st_mode) else None


def project_directories(db,workspace_root=None):
    """Folder of every project, as ``WorkspaceStore.project_dir`` resolves it."""
    located={row[0]:Path(row[1]) for row in db.execute('SELECT project_id,path FROM project_locations')}
    folders={}
    for (project_id,) in db.execute('SELECT id FROM projects'):
        folders[project_id]=located.get(project_id) or (Path(workspace_root)/'projects'/project_id if workspace_root else None)
    return folders


def assess(db,*,workspace_root=None,project_id=None,content=False,history=False,progress=None):
    """Assess the workspace, or one project, and return the report."""
    report=Report();tables=_tables(db)
    folders=project_directories(db,workspace_root)
    projects=[dict(row) for row in db.execute('SELECT id,deleted FROM projects'+(' WHERE id=?' if project_id else ''),
                                             (project_id,) if project_id else ())]
    known={row[0] for row in db.execute('SELECT id FROM projects')}
    if project_id is None:_orphan_rows(db,tables,known,report)
    for index,project in enumerate(projects,1):
        pid=project['id'];folder=folders.get(pid)
        if progress:progress(dict(phase='project',project_id=pid,done=index-1,total=len(projects)))
        if folder is None or not folder.is_dir():
            report.add('dangling_location',pid,folder or '',deleted=bool(project['deleted']))
            continue
        if project['deleted']:
            # A logically deleted project of an earlier release keeps its
            # folder and rows (F-09).  Retention decides; this only reports.
            report.add('retained_deleted_project',pid,folder)
        _runs(db,tables,pid,report,progress)
        _instances(db,tables,pid,report,content)
        _edges(db,tables,pid,report)
        _assets(db,pid,folder,report)
        _store(db,tables,pid,folder,report,content)
        _transactions(db,tables,pid,folder,report)
        if history:_history(pid,folder,report,content)
    return report.result(project_id=project_id,content=content,history=history)


def _orphan_rows(db,tables,known,report):
    """Catalog rows of a project the workspace no longer has."""
    for table in ('artifact_instances','execution_manifests','artifact_entities','artifact_entity_indexes',
                  'operations','catalog_indexed_runs','catalog_backfill_issues','operation_provenance',
                  'content_observations','stage_signatures','runs','assets','project_locations'):
        if table not in tables:continue
        for project,count in db.execute(f'SELECT project_id,COUNT(*) FROM {table} GROUP BY project_id'):
            if project not in known:
                report.add('dangling_reference',project,table,rows=count,reason='project_absent')


def _records(stages):
    for stage in stages:
        if not isinstance(stage,dict):continue
        for record in stage.get('artifact_records') or ():
            if record.get('occurrence_id'):yield stage,record


def _runs(db,tables,pid,report,progress):
    """Compare each run's JSON with what the catalog indexed for it."""
    runs=[row[0] for row in db.execute('SELECT id FROM runs WHERE project_id=? ORDER BY created',(pid,))]
    manifests={row[0] for row in db.execute('SELECT DISTINCT run_id FROM execution_manifests WHERE project_id=?',(pid,))}
    for index,run_id in enumerate(runs,1):
        if progress:progress(dict(phase='run',project_id=pid,run_id=run_id,done=index-1,total=len(runs)))
        row=db.execute('SELECT stages FROM runs WHERE id=?',(run_id,)).fetchone()
        try:
            stages=json.loads(row[0])
        except (TypeError,ValueError):
            report.add('unreadable_run',pid,run_id);continue
        report.scan('runs')
        published=[stage for stage in stages if isinstance(stage,dict) and stage.get('artifacts')]
        for stage in published:
            if not stage.get('artifact_records'):
                report.add('missing_artifact_records',pid,run_id,stage_id=stage.get('id'),files=len(stage['artifacts']))
        if published and run_id not in manifests:
            report.add('unindexed_run',pid,run_id,stages=len(published));continue
        expected={record['occurrence_id']:(record.get('path'),record.get('content_sha256')) for _,record in _records(stages)}
        actual={row[0]:(row[1],row[2]) for row in db.execute('''SELECT occurrence_id,storage_path,content_sha256
            FROM artifact_instances WHERE project_id=? AND indexed_run_id=?''',(pid,run_id))}
        missing=sorted(set(expected)-set(actual));extra=sorted(set(actual)-set(expected))
        changed=sorted(key for key in set(expected)&set(actual) if expected[key]!=actual[key])
        if missing or extra or changed:
            report.add('catalog_divergence',pid,run_id,missing_in_catalog=len(missing),missing_in_run=len(extra),
                       changed=len(changed),examples=(missing+extra+changed)[:5])
        stages=row=None
    # Rows indexed by a run that no longer exists: nothing derives them.
    known=set(runs)
    for table,column in (('artifact_instances','indexed_run_id'),('execution_manifests','run_id')):
        for run_id,count in db.execute(f'SELECT {column},COUNT(*) FROM {table} WHERE project_id=? GROUP BY {column}',(pid,)):
            if run_id not in known:
                report.add('catalog_divergence',pid,run_id,table=table,rows=count,reason='run_absent')


def _instances(db,tables,pid,report,content):
    """Presence, size and (on request) digest of every indexed file."""
    sizes={row[0]:row[1] for row in db.execute('''SELECT c.sha256,c.size FROM content_objects c
        WHERE c.sha256 IN (SELECT content_sha256 FROM artifact_instances WHERE project_id=?)''',(pid,))} if 'content_objects' in tables else {}
    seen=set()
    rows=db.execute('''SELECT storage_path,content_sha256,state,occurrence_id,indexed_run_id FROM artifact_instances
        WHERE project_id=? ORDER BY storage_path''',(pid,))
    for path,sha,state,occurrence,run_id in rows:
        if (path,sha) in seen:continue
        seen.add((path,sha))
        report.scan('files')
        size=_size(path)
        if size is None:
            # Recorded as unavailable when it was indexed: already known.
            if state=='available':report.add('missing_content',pid,path,occurrence_id=occurrence,run_id=run_id)
            continue
        if sha and sizes.get(sha) is not None and sizes[sha]!=size:
            report.add('hash_mismatch',pid,path,occurrence_id=occurrence,recorded_size=sizes[sha],size=size);continue
        if content and sha and _digest(path)!=sha:
            report.add('hash_mismatch',pid,path,occurrence_id=occurrence,recorded=sha)
    if 'content_observations' in tables:
        for occurrence,path,sha,size in db.execute('''SELECT occurrence_id,storage_path,sha256,size
                FROM content_observations WHERE project_id=? AND sha256 IS NOT NULL''',(pid,)):
            current=_size(path)
            if current is None:
                report.add('missing_content',pid,path,occurrence_id=occurrence,observed=True)
            elif current!=size or (content and _digest(path)!=sha):
                report.add('hash_mismatch',pid,path,occurrence_id=occurrence,observed=sha)


def _edges(db,tables,pid,report):
    """Edges and manifests that name an occurrence the catalog does not hold."""
    if 'operation_inputs' in tables:
        for operation,occurrence in db.execute('''SELECT i.operation_id,i.occurrence_id FROM operation_inputs i
                JOIN operations o ON o.operation_id=i.operation_id
                WHERE o.project_id=? AND i.occurrence_id IS NOT NULL AND NOT EXISTS (
                    SELECT 1 FROM artifact_instances a WHERE a.project_id=? AND a.occurrence_id=i.occurrence_id)''',(pid,pid)):
            report.add('dangling_reference',pid,occurrence,table='operation_inputs',operation_id=operation)
    if 'operation_outputs' in tables:
        for operation,occurrence in db.execute('''SELECT e.operation_id,e.occurrence_id FROM operation_outputs e
                JOIN operations o ON o.operation_id=e.operation_id
                WHERE o.project_id=? AND NOT EXISTS (
                    SELECT 1 FROM artifact_instances a WHERE a.project_id=? AND a.occurrence_id=e.occurrence_id)''',(pid,pid)):
            report.add('dangling_reference',pid,occurrence,table='operation_outputs',operation_id=operation)
    held={row[0] for row in db.execute('SELECT DISTINCT occurrence_id FROM artifact_instances WHERE project_id=?',(pid,))}
    for run_id,stage_id,manifest in db.execute('SELECT run_id,stage_id,manifest FROM execution_manifests WHERE project_id=?',(pid,)):
        try:
            outputs=json.loads(manifest).get('outputs',{})
        except (TypeError,ValueError,AttributeError):
            report.add('dangling_reference',pid,run_id,table='execution_manifests',stage_id=stage_id,reason='unreadable');continue
        absent=[occurrence for values in outputs.values() for occurrence in values if occurrence not in held]
        if absent:
            report.add('dangling_reference',pid,run_id,table='execution_manifests',stage_id=stage_id,
                       occurrences=len(absent),examples=absent[:3])


def _assets(db,pid,folder,report):
    for asset_id,path in db.execute('SELECT id,path FROM assets WHERE project_id=?',(pid,)):
        report.scan('assets')
        if _size(path)is None:report.add('missing_content',pid,path,asset_id=asset_id)


def _store(db,tables,pid,folder,report,content):
    """Managed objects against the rows that reference them."""
    from .artifact_manager import STORE_FOLDER
    from .content_store import ContentStore
    if 'content_objects' not in tables:return
    store=ContentStore(folder.joinpath(*STORE_FOLDER))
    present=store.stored()
    prefix='/'.join((*STORE_FOLDER,'objects'))+'/'
    registered={row[0] for row in db.execute(
        'SELECT sha256 FROM content_objects WHERE storage_ref LIKE ?',(prefix+'%',))}
    referenced=registered|{row[0] for row in db.execute(
        'SELECT DISTINCT content_sha256 FROM artifact_instances WHERE project_id=? AND content_sha256 IS NOT NULL',(pid,))}
    for digest in sorted(present):
        report.scan('objects')
        if digest not in referenced:report.add('orphaned_object',pid,digest,store='content')
        elif content and not store.verify(digest):report.add('hash_mismatch',pid,digest,store='content')
    # Registered rows are global; only those this project's catalog uses are
    # expected in this project's store.
    used=registered&{row[0] for row in db.execute(
        'SELECT DISTINCT content_sha256 FROM artifact_instances WHERE project_id=?',(pid,))}
    for digest in sorted(used-present):
        report.add('missing_content',pid,digest,store='content')


def _transactions(db,tables,pid,folder,report):
    journals=folder/'.history/.result-transactions'
    pending={path.stem for path in journals.glob('*.json')} if journals.is_dir() else set()
    marked={row[0] for row in db.execute('SELECT id FROM result_file_transactions WHERE project_id=?',(pid,))} if 'result_file_transactions' in tables else set()
    for identifier in sorted(pending|marked):
        report.add('interrupted_transaction',pid,identifier,journal=identifier in pending,committed=identifier in marked)


def snapshot_references(folder):
    """Blob and run-stage digests every history snapshot of a project names.

    Snapshots are read through ``history_compaction``, which decodes only the
    ``files`` map of a full snapshot: one of them can hold gigabytes of JSON.
    """
    from .history_compaction import snapshot_references as references
    blobs=set();stages=set();unreadable=[]
    folder=Path(folder)/'.history'/'snapshots'
    for path in sorted(folder.glob('*.json')) if folder.is_dir() else []:
        try:
            found=references(path)
        except (OSError,ValueError):
            unreadable.append(path.name);continue
        blobs|=found[0];stages|=found[1]
    return blobs,stages,unreadable


def _history(pid,folder,report,content):
    blobs,stages,unreadable=snapshot_references(folder)
    for name in unreadable:report.add('missing_content',pid,name,store='history_snapshot')
    stored=folder/'.history'/'blobs'
    present={path.name for path in stored.iterdir() if path.is_file() and len(path.name)==64} if stored.is_dir() else set()
    for digest in sorted(blobs-present):report.add('missing_content',pid,digest,store='history_blob')
    for digest in sorted(present-blobs):report.add('orphaned_object',pid,digest,store='history_blob')
    if content:
        for digest in sorted(present&blobs):
            if _digest(stored/digest)!=digest:report.add('hash_mismatch',pid,digest,store='history_blob')
    archived=folder/'.history'/'run-stages'
    held={path.stem for path in archived.glob('*.json') if len(path.stem)==64} if archived.is_dir() else set()
    for digest in sorted(stages-held):report.add('missing_content',pid,digest,store='run_stages')
    for digest in sorted(held-stages):report.add('orphaned_object',pid,digest,store='run_stages')
    report.scan('snapshot_blobs',len(present))
