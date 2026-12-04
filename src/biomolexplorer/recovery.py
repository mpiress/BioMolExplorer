"""Rebuild the derived catalog of a project from its authoritative sources.

ADR-012 names the authorities: the run JSON (``runs.stages``) says what each
run published and how; the files and the content store hold the bytes.  The
catalog rows (``artifact_instances``, ``execution_manifests``, operations
and their edges, provenance levels) are derived from them, so a damaged or
divergent catalog is repaired by deriving it again, never by editing rows.

The rebuild:

1. replays the result transactions an interruption left pending
   (``result_transactions.recover``), so the run JSON it reads is final;
2. drops the derived rows of the project and derives them again, run by run,
   in one transaction: a reader sees the old catalog or the new one;
3. registers the objects of the project's content store that the rebuilt
   catalog uses (an unused object stays an orphan, reported and reclaimable);
4. migrates the pipeline references again, which rewrites
   ``artifact_migration_issues``.

It keeps what cannot be derived from the run JSON: observed legacy digests
(``content_observations``), the lifecycle audit, and entity indexes of
occurrences that still exist (they are derived from file content and are
re-read only when the content changed).  It never writes the run JSON, the
files or the store.
"""
import json
import time

DERIVED=('artifact_instances','execution_manifests','catalog_indexed_runs','catalog_backfill_issues','operation_provenance','stage_signatures')


def _counts(db,project_id):
    counts={}
    for table in DERIVED:
        counts[table]=db.execute(f'SELECT COUNT(*) FROM {table} WHERE project_id=?',(project_id,)).fetchone()[0]
    counts['operations']=db.execute('SELECT COUNT(*) FROM operations WHERE project_id=?',(project_id,)).fetchone()[0]
    for table in ('operation_inputs','operation_outputs'):
        counts[table]=db.execute(f'''SELECT COUNT(*) FROM {table} WHERE operation_id IN
            (SELECT operation_id FROM operations WHERE project_id=?)''',(project_id,)).fetchone()[0]
    return counts


def rebuild_catalog(store,project_id,*,progress=None):
    """Derive the catalog of one project again; returns what changed."""
    from .artifact_catalog import media_type
    from .artifact_manager import STORE_FOLDER
    from .artifact_registry import register_run
    from .artifacts import index_run
    from .content_store import ContentStore
    from .result_transactions import recover
    started=time.time()
    recover(store)
    with store.connect() as db:
        db.execute('BEGIN IMMEDIATE')
        before=_counts(db,project_id)
        for table in ('operation_inputs','operation_outputs'):
            db.execute(f'DELETE FROM {table} WHERE operation_id IN (SELECT operation_id FROM operations WHERE project_id=?)',(project_id,))
        db.execute('DELETE FROM operations WHERE project_id=?',(project_id,))
        for table in DERIVED:
            db.execute(f'DELETE FROM {table} WHERE project_id=?',(project_id,))
        assets=[dict(row) for row in db.execute('SELECT id,name,path FROM assets WHERE project_id=?',(project_id,))]
        runs=[row[0] for row in db.execute('SELECT id FROM runs WHERE project_id=? ORDER BY created',(project_id,))]
        unreadable=[]
        for index,run_id in enumerate(runs,1):
            if progress:progress(dict(phase='rebuild',project_id=project_id,run_id=run_id,done=index-1,total=len(runs)))
            row=db.execute('SELECT stages FROM runs WHERE id=?',(run_id,)).fetchone()
            try:
                stages=json.loads(row[0])
            except (TypeError,ValueError):
                unreadable.append(run_id);continue
            if any(stage.get('artifacts') and not stage.get('artifact_records') for stage in stages):
                # A run of an earlier release has no descriptors.  They are
                # derived in memory, as the backfill does, without writing
                # the run JSON back: the rebuild does not change an authority.
                try:
                    index_run(stages,run_id,assets)
                except (OSError,ValueError,KeyError,TypeError):
                    unreadable.append(run_id);continue
            register_run(db,project_id,run_id,stages)
            stages=row=None
        # Entity rows are derived from file content and are kept for the
        # occurrences that still exist; the others no longer have a subject.
        for table in ('artifact_entities','artifact_entity_indexes'):
            db.execute(f'''DELETE FROM {table} WHERE project_id=? AND occurrence_id NOT IN
                (SELECT occurrence_id FROM artifact_instances WHERE project_id=?)''',(project_id,project_id))
        content=ContentStore(store.project_dir(project_id,db).joinpath(*STORE_FOLDER))
        paths={row[0]:row[1] for row in db.execute('''SELECT content_sha256,storage_path FROM artifact_instances
            WHERE project_id=? AND content_sha256 IS NOT NULL''',(project_id,))}
        registered=0
        # Only objects the rebuilt catalog uses are registered.  An object
        # nothing refers to stays unregistered, so integrity reports it as
        # orphaned and lifecycle can reclaim it; registering it would hide it.
        for digest in sorted(content.stored()&set(paths)):
            reference='/'.join((*STORE_FOLDER,'objects',digest[:2],digest))
            db.execute('INSERT OR IGNORE INTO content_objects VALUES (?,?,?,?,?)',
                       (digest,content.size(digest),media_type(paths.get(digest,'')),reference,time.time()))
            db.execute('UPDATE content_objects SET size=?,storage_ref=? WHERE sha256=?',(content.size(digest),reference,digest))
            registered+=1
        from .semantic_references import migrate_project_references
        migrate_project_references(db,project_id)
        after=_counts(db,project_id)
    return dict(project_id=project_id,runs=len(runs),unreadable_runs=unreadable,store_objects=registered,
                before=before,after=after,seconds=round(time.time()-started,3))
