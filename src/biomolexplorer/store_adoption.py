"""Bring published results already on disk under management (ADR-013, #59).

A run adopts what it publishes since #59, but the results of every earlier
release are still plain files: the catalog recorded their identity and
``content_objects.storage_ref`` is null.  This migration closes that gap for one
project, in the two steps ADR-010 requires of anything that touches a user's
results: :func:`plan` only reads and returns the digest of the exact list it
found; :func:`apply` recomputes the list, refuses if the digest differs because
the project changed since the owner looked, and only then adopts.

Nothing is copied and nothing is deleted.  A published result becomes a second
name of its own content object, which costs no bytes; where the store already
holds the content, the published name is replaced by a link to the object, which
frees the bytes of the duplicate.  A result whose bytes no longer match the
recorded identity is refused and left exactly as it is -- the migration is the
wrong moment to decide what a divergence means.

It needs no journal, which is worth stating rather than leaving to inference.
Every step is atomic by itself, and both of its outcomes are consistent: a
result that was adopted resolves from the store, one that was not resolves from
its published path with its digest verified there, which is what every release
before #59 did for all of them.  An interruption therefore leaves a project that
is half migrated and wholly usable, and running the migration again finishes it.
"""
import hashlib
import json
import os
import time
from pathlib import Path
from uuid import uuid4

from .lifecycle import ACTIVE

BATCH=200
EXAMPLES=20


def _rows(db,project_id):
    """One row per occurrence whose identity the catalog recorded.

    The same occurrence is indexed by every run that references it; the row
    whose bytes are present is the one that can be adopted.
    """
    found={}
    for row in db.execute('''SELECT occurrence_id,storage_path,content_sha256 FROM artifact_instances
            WHERE project_id=? AND content_sha256 IS NOT NULL ORDER BY occurrence_id,created''',(project_id,)):
        current=found.get(row[0])
        if current is None or (not Path(current[1]).is_file() and Path(row[1]).is_file()):
            found[row[0]]=tuple(row)
    return [found[key] for key in sorted(found)]


def _device(path):
    try:
        return os.stat(path).st_dev
    except OSError:
        return None


def plan(store,project_id):
    """Dry run: which published results are not under management yet.

    ``bytes_managed`` is what comes under management without being copied, and
    ``bytes_reclaimed`` is what the migration actually frees: a file whose
    content the store already holds, or a second file holding content another
    file of this same plan brings in, becomes a link to one object and its own
    bytes go.  Counting both as a gain would promise disk the migration does
    not return.

    Both are counted per **file**, not per occurrence, which is the difference
    between a promise and a measurement: the same published file is indexed by
    every run that references it, and one project of the reference workspace
    listed 1,234 occurrences over 314 files.  Charging each occurrence its own
    size predicted 310 MB freed where the folder gave back 2.5 MB.
    """
    from .content_store import ContentStore
    from .artifact_manager import STORE_FOLDER
    with store.connect() as db:
        root=Path(store.project_dir(project_id,db)).resolve()
        rows=_rows(db,project_id)
        active=bool(db.execute(f'''SELECT 1 FROM runs WHERE project_id=? AND status IN
            ({",".join("?"*len(ACTIVE))})''',(project_id,*ACTIVE)).fetchone())
    objects=ContentStore(root.joinpath(*STORE_FOLDER))
    device=_device(objects.objects if objects.objects.is_dir() else root)
    items=[];counts=dict(managed=0,adoptable=0,missing=0,other_device=0,duplicates=0)
    held=objects.stored();contents={};files={}
    for occurrence,path,digest in rows:
        path=Path(path)
        try:
            info=os.stat(path)
        except OSError:
            counts['missing']+=1;continue
        target=objects.object_path(digest)
        try:
            present=os.stat(target)
        except OSError:
            present=None
        if present is not None and (present.st_dev,present.st_ino)==(info.st_dev,info.st_ino):
            counts['managed']+=1;continue
        # A file whose content is already an object -- or a second file holding
        # content another file of this plan brings in -- is replaced by a link
        # to that object, and its own bytes are freed.  A further occurrence of
        # a file already listed is the same inode: work to do, nothing to free.
        inode=(info.st_dev,info.st_ino)
        if inode in files:
            kind=files[inode]
        elif digest in held or digest in contents:
            kind='duplicate'
        else:
            kind='new';contents[digest]=inode
        first=inode not in files
        files[inode]=kind
        if kind=='duplicate' and first:counts['duplicates']+=1
        if info.st_dev!=device:
            # Across devices a hard link is impossible and ``adopt`` falls back
            # to copying, which costs the bytes instead of saving them.  It is
            # reported so the choice is the owner's.
            counts['other_device']+=1
        counts['adoptable']+=1
        items.append(dict(occurrence_id=occurrence,path=str(path.relative_to(root)) if path.is_relative_to(root) else str(path),
                          sha256=digest,size=info.st_size,kind=kind,same_device=info.st_dev==device,
                          brings=info.st_size if (kind=='new' and first) else 0,
                          frees=info.st_size if (kind=='duplicate' and first) else 0))
    listing=[[item['occurrence_id'],item['path'],item['sha256'],item['size']] for item in items]
    digest=hashlib.sha256(json.dumps([project_id,listing],separators=(',',':')).encode()).hexdigest()
    return dict(project_id=project_id,occurrences=len(rows),files=len(files),digest=digest,active_runs=active,
                bytes_managed=sum(item['brings'] for item in items),
                bytes_reclaimed=sum(item['frees'] for item in items),
                examples=[item['path'] for item in items[:EXAMPLES]],generated=time.time(),
                **counts,_listing=items)


def apply(store,project_id,digest,*,progress=None,batch=BATCH):
    """Adopt exactly what the confirmed dry run listed, in committed batches.

    An interruption loses at most one batch, and nothing it did has to be
    undone: see the note on the journal in this module's own documentation.
    """
    from .artifact_manager import ArtifactManager
    from .storage import write_json
    current=plan(store,project_id)
    if current['active_runs']:
        raise ValueError('Aguarde ou cancele a execução antes de trazer os resultados para o armazenamento.')
    if current['digest']!=digest:
        raise ValueError('O projeto mudou desde a simulação. Revise a adoção novamente antes de confirmá-la.')
    items=current.pop('_listing');action=uuid4().hex
    root=Path(store.project_dir(project_id)).resolve()
    manager=ArtifactManager(store,project_id)
    summary=dict(action_id=action,project_id=project_id,adopted=0,refused={},
                 bytes_managed=0,bytes_reclaimed=0)
    with store.connect() as db:
        db.execute('INSERT INTO lifecycle_actions VALUES (?,?,?,?,?,?,?)',
                   (action,project_id,'adopt_published',digest,
                    json.dumps(dict(occurrences=len(items),bytes_managed=current['bytes_managed'],
                                    bytes_reclaimed=current['bytes_reclaimed'])),time.time(),None))
    by_occurrence={item['occurrence_id']:item for item in items}
    for start in range(0,len(items),batch):
        chunk=items[start:start+batch]
        with store.connect() as db:
            result=manager.register_many([item['occurrence_id'] for item in chunk],db=db)
        for occurrence in result['registered']:
            item=by_occurrence[occurrence]
            summary['adopted']+=1
            summary['bytes_managed']+=item['brings'];summary['bytes_reclaimed']+=item['frees']
        summary['refused'].update(result['refused'])
        if progress:progress(dict(event='adopt_published',project_id=project_id,
                                  done=min(start+batch,len(items)),total=len(items),
                                  adopted=summary['adopted'],refused=len(summary['refused'])))
    with store.connect() as db:
        db.execute('UPDATE lifecycle_actions SET finished=? WHERE id=?',(time.time(),action))
    folder=root/'.history'/'adoption';folder.mkdir(parents=True,exist_ok=True)
    write_json(dict(schema=1,action_id=action,plan_digest=digest,finished=time.time(),summary=summary,
                    items=[dict(item) for item in items]),folder/(action+'.json'))
    summary['audit']=str(folder/(action+'.json'))
    return summary
