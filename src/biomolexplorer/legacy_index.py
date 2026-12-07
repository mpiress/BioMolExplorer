"""Index the artifacts of an existing project in place (ADR-009).

A project from an earlier release keeps working without this: the catalog is
derived lazily when the workspace opens.  What the opening does not do is
look at the bytes of files whose run recorded no digest, because that reads
every such file.  This migration does it on request, for one project:

1. **runs** — descriptors and execution manifests for runs that have none
   (``artifact_registry.backfill``), then operations, edges and provenance
   levels (``artifact_catalog.backfill_operations``);
2. **content** — every indexed file whose run recorded no digest is hashed
   where it is, and the digest is stored as an *observation*
   (``content_observations``), not as the published digest.  A digest
   computed today cannot vouch for what was published back then; it can
   only detect a change made from now on.  The provenance level is
   therefore unchanged by this step;
3. **adoption** (optional, off by default) — content whose digest verifies
   is put under management in the project's content store.  Since ADR-013 it
   costs no bytes: the published path becomes a second name of its own object
   (``store_adoption`` is the same step as a confirmed two-step migration, for
   a project that is already indexed).  It stays a choice because it makes
   every adopted result read-only, and because across devices ``adopt`` falls
   back to copying.

Nothing is moved, renamed or rewritten.  Step 1 adds descriptors to the run
JSON of runs that had none, as every open of the workspace already does; the
files are only read.  What cannot be established is recorded in
``content_observations`` (state ``missing`` or ``unreadable``) and mirrored in
``catalog_backfill_issues`` for review, never guessed.

Idempotent and resumable: each step skips what is already done, and step 2
commits every ``batch`` files, so an interruption loses at most one batch.
"""
import json
import os
import stat
import time
from pathlib import Path

ISSUES=('missing_file','unreadable_file')


def _issue(db,project_id,run_id,stage_id,reason,details):
    db.execute('INSERT OR REPLACE INTO catalog_backfill_issues VALUES (?,?,?,?,?,?)',
               (project_id,run_id or '',stage_id or '',reason,json.dumps(details,sort_keys=True),time.time()))


def pending_content(db,project_id):
    """Indexed files with no recorded digest that have not been observed yet."""
    return db.execute('''SELECT a.occurrence_id,MIN(a.storage_path),MIN(a.indexed_run_id),MIN(a.stage_id)
        FROM artifact_instances a WHERE a.project_id=? AND a.content_sha256 IS NULL
        AND NOT EXISTS (SELECT 1 FROM content_observations o WHERE o.project_id=a.project_id AND o.occurrence_id=a.occurrence_id)
        GROUP BY a.occurrence_id ORDER BY MIN(a.storage_path)''',(project_id,)).fetchall()


def index_project(store,project_id,*,adopt=False,batch=500,progress=None):
    """Index one project in place; returns a summary of what was done."""
    from .artifact_catalog import backfill_operations,media_type
    from .artifact_registry import backfill
    from .stage_cache import file_digest
    started=time.time()
    summary=dict(project_id=project_id,runs_described=0,runs_derived=0,observed=0,missing=0,unreadable=0,
                 adopted=0,refused={},issues={})

    def report(phase,done,total):
        if progress:progress(dict(phase=phase,project_id=project_id,done=done,total=total))

    with store.connect() as db:
        before=db.execute('SELECT COUNT(DISTINCT run_id) FROM execution_manifests WHERE project_id=?',(project_id,)).fetchone()[0]
        report('runs',0,1)
        backfill(db,project_id)
        db.commit()
        summary['runs_described']=db.execute('SELECT COUNT(DISTINCT run_id) FROM execution_manifests WHERE project_id=?',
                                             (project_id,)).fetchone()[0]-before
        summary['runs_derived']=backfill_operations(db,project_id=project_id)
        report('runs',1,1)
        pending=pending_content(db,project_id)
    total=len(pending)
    for start in range(0,total,batch):
        report('content',start,total)
        with store.connect() as db:
            for occurrence,path,run_id,stage_id in pending[start:start+batch]:
                state,digest,size,mtime=_observe(path,file_digest)
                db.execute('INSERT OR IGNORE INTO content_observations VALUES (?,?,?,?,?,?,?,?)',
                           (project_id,occurrence,path,digest,size,mtime,state,time.time()))
                if digest:
                    db.execute('INSERT OR IGNORE INTO content_objects VALUES (?,?,?,?,?)',
                               (digest,size,media_type(path),None,time.time()))
                    summary['observed']+=1
                else:
                    summary['missing' if state=='missing' else 'unreadable']+=1
                    _issue(db,project_id,run_id,stage_id,'missing_file' if state=='missing' else 'unreadable_file',
                           dict(occurrence_id=occurrence,path=path))
    report('content',total,total)
    if adopt:
        from .artifact_manager import ArtifactManager
        with store.connect() as db:
            occurrences=[row[0] for row in db.execute('''SELECT DISTINCT occurrence_id FROM artifact_instances
                WHERE project_id=? AND content_sha256 IS NOT NULL''',(project_id,))]
        report('adopt',0,len(occurrences))
        # ``register`` refuses content whose bytes no longer match the
        # recorded digest or fail the contract of their type; a refusal is
        # reported, the file stays where it is.
        result=ArtifactManager(store,project_id).register_many(occurrences)
        summary['adopted']=len(result['registered']);summary['refused']=result['refused']
        report('adopt',len(occurrences),len(occurrences))
    with store.connect() as db:
        summary['issues']={reason:count for reason,count in db.execute('''SELECT reason,COUNT(*) FROM catalog_backfill_issues
            WHERE project_id=? GROUP BY reason''',(project_id,))}
        summary['reference_issues']=db.execute('SELECT COUNT(*) FROM artifact_migration_issues WHERE project_id=?',
                                               (project_id,)).fetchone()[0]
        # The observation is the durable record of a gap: issue rows are
        # derived per run and re-derived whenever the run is indexed again.
        summary['gaps']={state:count for state,count in db.execute('''SELECT state,COUNT(*) FROM content_observations
            WHERE project_id=? AND state<>'observed' GROUP BY state''',(project_id,))}
        summary['levels']={level:count for level,count in db.execute('''SELECT level,COUNT(*) FROM operation_provenance
            WHERE project_id=? GROUP BY level''',(project_id,))}
    summary['seconds']=round(time.time()-started,3)
    return summary


def _observe(path,file_digest):
    """``(state, digest, size, mtime_ns)`` of one file, read and never written."""
    try:
        info=os.stat(path)
    except OSError:
        return 'missing',None,None,None
    if not stat.S_ISREG(info.st_mode):return 'missing',None,None,None
    try:
        digest=file_digest(Path(path))
    except OSError:
        return 'unreadable',None,info.st_size,info.st_mtime_ns
    return 'observed',digest,info.st_size,info.st_mtime_ns
