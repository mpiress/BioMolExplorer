"""Artifact lifecycle, retention and safe cleanup (ADR-010).

Cleanup is two calls, always: :func:`plan` is a dry run that lists what each
class would reclaim, with bytes, and returns a digest of that exact list;
:func:`apply` recomputes the plan, refuses if the digest differs (the project
changed since the user looked), and only then deletes.  Deletion goes through
the result-transaction journal (ADR-008): files are first moved into the
project's ``.history``, the database commits, and only then are they removed.
An interruption on either side of the commit is recovered on the next open.
Every application is recorded in ``lifecycle_actions`` and in an audit file
under ``.history/cleanup``.

**What is never deleted** (the protected set, computed on every plan):

* uploads and supplied files (``assets``) and legacy supplied results with no
  library entry (``clear_results.unregistered_original``);
* every path any run JSON mentions — published results, retrieved inputs,
  the inputs each run recorded, logs — and every path the catalog indexes,
  for every run, including active ones; a referenced directory protects
  everything below it;
* history content that a snapshot refers to;
* ``.exports``, which holds what the user exported on purpose, and the
  computation checkpoints of ``calculation_cache`` and ``preparation_cache``,
  which are reusable scientific work rather than derived data.

**What may be reclaimed**, by class.  The default policy selects only classes
that are derived or left over; the others are reported by the dry run and
applied only when the user selects them.
"""
import hashlib
import json
import os
import shutil
import stat
import time
from pathlib import Path
from uuid import uuid4

CLASSES={
    'derived_views':dict(default=True,
        description='Índices de tabelas e imagens em cache; são refeitos quando necessários.'),
    'input_views':dict(default=True,
        description='Visões de entrada em .input-cache que nenhuma execução referencia.'),
    'orphaned_objects':dict(default=True,
        description='Objetos do armazenamento por conteúdo que nada referencia.'),
    'interrupted_leftovers':dict(default=True,
        description='Restos de operações interrompidas: cópias temporárias, restaurações e limpezas inacabadas.'),
    'orphaned_history':dict(default=False,
        description='Conteúdo do histórico que nenhum snapshot referencia (lê todos os snapshots).'),
    'history_snapshots':dict(default=False,
        description='Snapshots antigos com cópia completa das execuções, reescritos na forma compacta verificada.'),
    'materialized_inputs':dict(default=False,
        description='Cópias de entradas materializadas nas pastas das execuções que nenhuma execução referencia.'),
    'unreferenced_run_files':dict(default=False,
        description='Outros arquivos intermediários de execuções concluídas que nenhuma execução referencia.'),
}
DEFAULT=tuple(name for name,value in CLASSES.items() if value['default'])
DERIVED_FOLDERS=(('.biomolexplorer','cache','views'),('.biomolexplorer','cache','result-index'))
ACTIVE=('queued','running','awaiting_input')
EXAMPLES=20


def _entry(path):
    """The bytes deleting this name frees, and the file's time.

    A file that shares its inode with another name frees nothing when it goes:
    the bytes are paid once for every holder together, and the last name to go
    is the one that frees them.  An input view is a hard link to an object of
    the store inside ``.input-cache`` (#40), so reporting its size would promise
    bytes the deletion does not return.

    This is the rule for a class that removes **one** name, which is every
    cleanup class.  It is the wrong rule for counting what a set of files holds
    -- the protected set, or a whole project folder about to be purged -- where
    all the names go together: there the bytes are real and :func:`_held` counts
    each inode once.  Since ADR-013 every published result has two names, so the
    difference is no longer an edge case but the normal shape of a project.
    """
    try:
        info=os.lstat(path)
    except OSError:
        return None
    if not stat.S_ISREG(info.st_mode):return None
    return (0 if info.st_nlink>1 else info.st_size),info.st_mtime_ns


def _held(paths):
    """Files, bytes and inodes of a set of names, counting each inode once.

    What a set of files holds, as opposed to what deleting one of its names
    frees.  A published result and its object in the store are two names of one
    inode since ADR-013 (#59): charging both would double the project's bytes,
    and charging neither -- which is what :func:`_entry` does, correctly, for a
    single deletion -- would report a project full of results as holding none.
    ``shared`` is the part whose inode has a name outside this set, so its bytes
    survive the set's removal; it is zero for a project folder, which contains
    both names, and it is how much of the protected set the store also holds.
    """
    files=0;seen={}
    for path in paths:
        try:
            info=os.lstat(path)
        except OSError:
            continue
        if not stat.S_ISREG(info.st_mode):continue
        files+=1
        key=(info.st_dev,info.st_ino);found=seen.get(key)
        seen[key]=(info.st_size,info.st_nlink,(found[2]+1) if found else 1)
    return dict(files=files,bytes=sum(size for size,_,_ in seen.values()),inodes=len(seen),
                shared=sum(size for size,links,names in seen.values() if links>names))


def _walk(base):
    """Regular files below ``base``; symbolic links are never followed."""
    base=Path(base)
    if not base.is_dir() or base.is_symlink():return
    for folder,subfolders,files in os.walk(base,followlinks=False):
        subfolders[:]=[name for name in subfolders if not os.path.islink(os.path.join(folder,name))]
        for name in files:yield Path(folder)/name


class References:
    """Every path the project's records mention, resolved under its folder."""

    def __init__(self,db,root,project_id):
        self.root=Path(root);self.paths=set();self.folders=set()
        prefix=str(self.root);alias='@project'
        runs={row[0] for row in db.execute('SELECT id FROM runs WHERE project_id=?',(project_id,))}
        def relocated(value):
            # A project folder that moved keeps its old absolute paths in the
            # run JSON.  The tail after ``/runs/<one of its runs>/`` names the
            # same file under the current folder, and is protected as such.
            index=value.find('/runs/')
            while index>=0:
                tail=value[index+6:]
                if tail.split('/',1)[0] in runs:
                    self.paths.add(os.path.normpath(os.path.join(prefix,'runs',tail)));return
                index=value.find('/runs/',index+1)
        def visit(value):
            if isinstance(value,str):
                if value.startswith(prefix):self.paths.add(os.path.normpath(value))
                elif value.startswith(alias+'/'):self.paths.add(os.path.normpath(prefix+value[len(alias):]))
                elif value.startswith('/') and '/runs/' in value:relocated(value)
            elif isinstance(value,dict):
                for key,item in value.items():
                    visit(key);visit(item)
            elif isinstance(value,list):
                for item in value:visit(item)
        self.originals=set();decoded=[]
        for run_id in sorted(runs):
            row=db.execute('SELECT stages FROM runs WHERE id=?',(run_id,)).fetchone()
            try:
                stages=json.loads(row[0])
            except (TypeError,ValueError):
                # An unreadable run cannot say what it holds: nothing in its
                # folder may be considered unreferenced.
                self.folders.add(os.path.normpath(str(self.root/'runs'/run_id)));continue
            visit(stages)
            # Only the supplied stages are kept for the originals rule; a
            # run's descriptors are released before the next one is read.
            decoded.append((run_id,[item for item in stages if isinstance(item,dict) and
                                    (item.get('operation')=='import_results' or item.get('provided')
                                     or (item.get('configuration') or {}).get('provided_results'))]))
            stages=row=None
        originals=protected_originals(db,self.root,project_id,decoded)
        self.assets={os.path.normpath(row[0]) for row in db.execute('SELECT path FROM assets WHERE project_id=?',(project_id,))}
        self.originals={os.path.normpath(str(path)) for path in originals}-self.assets
        self.paths|=self.assets|self.originals
        for table,column in (('artifact_instances','storage_path'),('content_observations','storage_path')):
            try:
                self.paths.update(os.path.normpath(row[0]) for row in db.execute(
                    f'SELECT DISTINCT {column} FROM {table} WHERE project_id=?',(project_id,)))
            except Exception:  # noqa: BLE001 - a table an older catalog lacks
                pass
        self.active={row[0] for row in db.execute(
            f"SELECT id FROM runs WHERE project_id=? AND status IN ({','.join('?'*len(ACTIVE))})",(project_id,*ACTIVE))}
        for path in list(self.paths):
            if os.path.isdir(path):self.folders.add(path)
        self.parents=set()
        for path in self.paths:
            parent=os.path.dirname(path)
            while parent.startswith(prefix) and parent not in self.parents:
                self.parents.add(parent);parent=os.path.dirname(parent)

    def protects(self,path):
        path=os.path.normpath(str(path))
        if path in self.paths:return True
        parent=os.path.dirname(path)
        while parent.startswith(str(self.root)) and parent!=str(self.root):
            if parent in self.folders:return True
            parent=os.path.dirname(parent)
        return False

    def sibling(self,path):
        """A file beside a referenced one: publication metadata, companions."""
        return os.path.dirname(os.path.normpath(str(path))) in self.parents

    def active_run(self,path):
        parts=Path(path).relative_to(self.root).parts
        return len(parts)>1 and parts[0]=='runs' and parts[1] in self.active


def _store_items(db,root,references):
    from .artifact_manager import STORE_FOLDER
    from .content_store import ContentStore
    store=ContentStore(root.joinpath(*STORE_FOLDER))
    prefix='/'.join((*STORE_FOLDER,'objects'))+'/'
    try:
        registered={row[0] for row in db.execute('SELECT sha256 FROM content_objects WHERE storage_ref LIKE ?',(prefix+'%',))}
    except Exception:  # noqa: BLE001
        registered=set()
    used={row[0] for row in db.execute('SELECT DISTINCT content_sha256 FROM artifact_instances WHERE content_sha256 IS NOT NULL')}
    for path in _walk(store.objects):
        if path.name.startswith('.publishing-'):yield path
        elif path.name not in registered and path.name not in used:yield path


def _input_items(root):
    """Input views, and the objects of their store that no view references.

    An input view is a hard link to a read-only object of the store inside
    ``.input-cache`` (#40), so an object's only reference is its own link count:
    one name means the store holds bytes nothing reads.  Deleting a view drops
    its link, which makes the object reclaimable on the next plan — the same two
    steps a reference count gives, without a second place to keep it.
    """
    from .project_state import INPUT_OBJECTS
    objects=(root/'.input-cache'/INPUT_OBJECTS).resolve()
    for path in _walk(root/'.input-cache'):
        if path==objects or objects in path.parents:
            try:
                if os.lstat(path).st_nlink>1:continue
            except OSError:
                continue
        yield path


def _leftovers(root,journals):
    history=root/'.history'
    staged={Path(saved).resolve().parent for moves in journals for _,saved in moves}
    for pattern in ('.clear-*','restore-*','.cleanup-*'):
        for folder in history.glob(pattern) if history.is_dir() else []:
            if folder.resolve() in staged:continue  # A live journal still needs it.
            yield from _walk(folder) if folder.is_dir() else [folder]
    for pattern,folder in (('pending-*',history/'run-stages'),('index-*',history/'run-stages'),
                           ('*.*',history/'blobs'),('.compact-*',history/'snapshots')):
        for path in folder.glob(pattern) if folder.is_dir() else []:
            if folder.name=='blobs' and (len(path.name.split('.')[0])!=64):continue
            if path.is_file():yield path
    for path in root.glob('.project-*'):
        if path.is_file():yield path


def _journals(root):
    folder=root/'.history'/'.result-transactions'
    moves=[]
    for path in folder.glob('*.json') if folder.is_dir() else []:
        try:
            moves.append(json.loads(path.read_text()).get('moves',[]))
        except (OSError,ValueError):
            continue
    return moves


def _history_items(root):
    from .integrity import snapshot_references
    blobs,stages,unreadable=snapshot_references(root)
    if unreadable:
        # A snapshot that cannot be read may refer to anything: nothing in
        # the history is considered orphaned while one exists.
        return
    for path in _walk(root/'.history'/'blobs'):
        if len(path.name)==64 and path.name not in blobs:yield path
    for path in _walk(root/'.history'/'run-stages'):
        if len(path.stem)==64 and path.suffix=='.json' and path.stem not in stages:yield path


def _run_items(root,references,materialized):
    runs=root/'runs'
    for path in _walk(runs):
        if references.active_run(path) or references.protects(path):continue
        parts=Path(path).relative_to(runs).parts
        copy=any(part in ('inputs','.quality-inputs','redocking-inputs') for part in parts[:-1])
        if copy!=materialized:continue
        # Beside a referenced file lie its publication metadata and the
        # companions a consumer reads with it; they stay.
        if not materialized and (references.sibling(path) or path.name.startswith('.artifact-')):continue
        yield path


# ``calculation_cache`` keeps its checkpoints in a ``.calculation-cache``
# folder inside whatever destination it is given, which can be
# ``.input-cache`` or a run folder; and ``.biomolexplorer/cache/calculations``
# holds the shared ones.  They are reusable scientific work, whatever class
# would otherwise list them.
CHECKPOINT_FOLDERS=('.calculation-cache',)


def _checkpoint(root,path):
    parts=Path(path).relative_to(root).parts
    return any(part in CHECKPOINT_FOLDERS for part in parts[:-1]) or parts[:3]==('.biomolexplorer','cache','calculations')


def _collect(db,root,references,name):
    if name=='derived_views':
        for parts in DERIVED_FOLDERS:yield from _walk(root.joinpath(*parts))
    elif name=='input_views':
        yield from _input_items(root)
    elif name=='orphaned_objects':
        yield from _store_items(db,root,references)
    elif name=='interrupted_leftovers':
        yield from _leftovers(root,_journals(root))
    elif name=='orphaned_history':
        yield from _history_items(root)
    elif name=='materialized_inputs':
        yield from _run_items(root,references,True)
    elif name=='unreferenced_run_files':
        yield from _run_items(root,references,False)


def _snapshots(root):
    from .history_compaction import assess
    folder=root/'.history'/'snapshots'
    existing={path.stem for path in (root/'.history'/'run-stages').glob('*.json')}
    items=[];seen=set()
    for path in sorted(folder.glob('*.json')) if folder.is_dir() else []:
        found=assess(path)
        if found is None:continue
        new=sum(size for digest,size in {digest:size for digest,size in found['blobs']}.items() if digest not in existing and digest not in seen)
        entry=_entry(path)
        if entry is None:continue
        # Each new stage blob is charged once, to the first snapshot that
        # writes it; the snapshots after it that repeat the run only gain.
        seen.update(digest for digest,_ in found['blobs'])
        items.append(dict(path=path,size=entry[0],mtime_ns=entry[1],reclaimed=found['size']-found['compact_size']-new))
    # Compacting snapshots whose runs appear only once would grow the disk
    # slightly (each reference costs more than nothing); then none is listed.
    return items if sum(item['reclaimed'] for item in items)>0 else []


def plan(store,token,project_id,classes=None):
    """Dry run: what each selected class would reclaim, and the digest to confirm it."""
    store.project(token,project_id,'owner')
    return plan_project(store,project_id,classes)


def plan_project(store,project_id,classes=None):
    """The dry run without the owner check, for local maintenance; it only reads."""
    selected=list(DEFAULT if classes is None else classes)
    unknown=[name for name in selected if name not in CLASSES]
    if unknown:raise ValueError('Classe de limpeza desconhecida: '+', '.join(unknown))
    with store.connect() as db:
        root=store.project_dir(project_id,db).resolve()
        references=References(db,root,project_id)
        report={};listing=[]
        for name in selected:
            if name=='history_snapshots':
                items=_snapshots(root)
                rows=[(str(item['path'].relative_to(root)),item['size'],item['mtime_ns']) for item in items]
                reclaimed=sum(item['reclaimed'] for item in items)
            else:
                rows=[]
                for path in _collect(db,root,references,name):
                    path=Path(path)
                    if references.protects(path) or references.active_run(path) or _checkpoint(root,path):continue
                    entry=_entry(path)
                    if entry is None:continue
                    rows.append((str(path.relative_to(root)),*entry))
                rows=sorted(set(rows));reclaimed=sum(size for _,size,_ in rows)
            report[name]=dict(files=len(rows),bytes=reclaimed,examples=[row[0] for row in rows[:EXAMPLES]],
                              description=CLASSES[name]['description'])
            listing.append([name,rows])
        protected=_protected_summary(references)
        active=bool(references.active)
    digest=hashlib.sha256(json.dumps([project_id,listing],separators=(',',':')).encode()).hexdigest()
    return dict(project_id=project_id,classes=report,protected=protected,digest=digest,active_runs=active,
                bytes=sum(value['bytes'] for value in report.values()),generated=time.time(),
                _listing={name:rows for name,rows in listing})


def _protected_summary(references):
    """What the project keeps, counted as bytes it holds rather than frees.

    Nothing here is ever deleted, so the question is how much a project's
    authoritative content occupies -- and since ADR-013 each published result
    shares its inode with its object in the store.  ``shared`` names that part:
    bytes the store also holds under its own address, paid once for both names
    together.
    """
    return {label:_held(paths) for label,paths in
            (('uploads',references.assets|references.originals),('referenced',references.paths))}


def apply(store,token,project_id,digest,classes=None,progress=None):
    """Delete exactly what the confirmed dry run listed."""
    store.project(token,project_id,'owner')
    return apply_project(store,project_id,digest,classes,progress=progress)


def apply_project(store,project_id,digest,classes=None,progress=None):
    """The application without the owner check, for local maintenance.

    Mirrors ``plan_project``: the owner check belongs to the application, and a
    maintenance script run by the person who owns the files has no session.
    Everything else is the same path, including the digest of the listing that
    the dry run produced and the row in ``lifecycle_actions``.
    """
    from .result_transactions import ResultTransaction
    from .history_compaction import compact
    current=plan_project(store,project_id,classes)
    if current['active_runs']:
        raise ValueError('Aguarde ou cancele a execução antes de limpar o armazenamento.')
    if current['digest']!=digest:
        raise ValueError('O projeto mudou desde a simulação. Revise a limpeza novamente antes de confirmá-la.')
    action=uuid4().hex;root=store.project_dir(project_id).resolve()
    listing=current.pop('_listing')
    summary=dict(action_id=action,project_id=project_id,classes={},bytes=0)
    with store.connect() as db:
        db.execute('INSERT INTO lifecycle_actions VALUES (?,?,?,?,?,?,?)',
                   (action,project_id,'cleanup',digest,json.dumps({name:current['classes'][name]['bytes'] for name in listing}),time.time(),None))
    # Snapshots are replaced one by one by a verified equivalent: each step is
    # atomic and loses nothing, so it needs no journal.
    if 'history_snapshots' in listing:
        before=after=0;count=0
        for index,(relative,_,_) in enumerate(listing['history_snapshots']):
            done=compact(root/relative)
            # Net of the stage blobs the compaction had to write.
            if done:before+=done[0];after+=done[1]+done[2];count+=1
            if progress:progress(dict(event='history_snapshot',index=index+1,
                total=len(listing['history_snapshots']),path=relative,
                before=done[0] if done else None,after=done[1] if done else None,
                blobs=done[2] if done else None))
        summary['classes']['history_snapshots']=dict(files=count,bytes=before-after)
    moves=[(root/relative,size) for name,rows in listing.items() if name!='history_snapshots' for relative,size,_ in rows]
    staging=root/'.history'/('.cleanup-'+action)
    journal=None;moved=[]
    try:
        if moves:
            staging.mkdir(parents=True)
            with store.connect() as db:
                db.execute('BEGIN IMMEDIATE')
                if db.execute(f"SELECT 1 FROM runs WHERE project_id=? AND status IN ({','.join('?'*len(ACTIVE))})",(project_id,*ACTIVE)).fetchone():
                    raise ValueError('Aguarde ou cancele a execução antes de limpar o armazenamento.')
                journal=ResultTransaction(store,db,project_id,scope='lifecycle')
                pairs=[(path,staging/str(index)) for index,(path,_) in enumerate(moves)]
                journal.prepare(pairs)
                for source,destination in pairs:
                    if source.exists() or source.is_symlink():journal.move(source,destination);moved.append((source,destination))
                journal.flush()
                db.execute('UPDATE lifecycle_actions SET finished=? WHERE id=?',(time.time(),action))
        else:
            with store.connect() as db:
                db.execute('UPDATE lifecycle_actions SET finished=? WHERE id=?',(time.time(),action))
    except BaseException:
        for source,saved in reversed(moved):
            if saved.exists():source.parent.mkdir(parents=True,exist_ok=True);saved.replace(source)
        shutil.rmtree(staging,ignore_errors=True)
        if journal:journal.finish()
        raise
    shutil.rmtree(staging,ignore_errors=True)
    if journal:journal.finish()
    _prune_empty(root,[path for path,_ in moves])
    for name,rows in listing.items():
        if name=='history_snapshots':continue
        summary['classes'][name]=dict(files=len(rows),bytes=sum(size for _,size,_ in rows))
    summary['bytes']=sum(value['bytes'] for value in summary['classes'].values())
    _audit(root,action,digest,summary,listing)
    return summary


def _prune_empty(root,paths):
    """Remove folders a cleanup emptied, never the project's own top folders."""
    keep={root,root/'runs',root/'.history',root/'.biomolexplorer',root/'.input-cache'}
    for folder in sorted({path.parent for path in paths},key=lambda value:-len(value.parts)):
        while folder not in keep and folder.is_relative_to(root):
            try:
                folder.rmdir()
            except OSError:
                break
            folder=folder.parent


def _audit(root,action,digest,summary,listing):
    from .storage import write_json
    folder=root/'.history'/'cleanup';folder.mkdir(parents=True,exist_ok=True)
    write_json(dict(schema=1,action_id=action,plan_digest=digest,finished=time.time(),summary=summary,
                    items={name:[dict(path=path,size=size) for path,size,_ in rows] for name,rows in listing.items()}),
               folder/(action+'.json'))


def protected_originals(db,root,project_id,runs):
    """Uploads and supplied results that may be the only copy of an original.

    The one rule ``clear_results`` and :class:`References` share: neither a
    result cleanup nor a lifecycle cleanup may remove these.  ``runs`` is a
    list of ``(run_id, stages)``; paths outside ``root`` are not returned.
    """
    from .clear_results import unregistered_original
    root=Path(root)
    def scoped(value):
        path=Path(value)
        path=(root/path).resolve() if not path.is_absolute() else path.resolve()
        return path if path.is_relative_to(root) and path!=root else None
    protected={path for row in db.execute('SELECT path FROM assets WHERE project_id=?',(project_id,)) if (path:=scoped(row[0]))}
    for _,stages in runs:
        for item in stages:
            if unregistered_original(item):protected.update(path for value in item.get('artifacts',[]) if (path:=scoped(value)))
    return protected


def record_action(db,project_id,action,summary):
    """Audit a lifecycle action that ran inside the caller's transaction."""
    now=time.time()
    db.execute('INSERT INTO lifecycle_actions VALUES (?,?,?,?,?,?,?)',
               (uuid4().hex,project_id,action,'',json.dumps(summary,sort_keys=True),now,now))


# -- projects deleted by an earlier release (F-09) --------------------------

RETENTION_DAYS=30


def deleted_projects(store,token,*,retention_days=RETENTION_DAYS,now=None):
    """Dry run: projects an earlier release marked deleted and kept on disk.

    Releases before the current deletion flow only set ``deleted=1``; their
    folders and rows stayed.  A project is eligible once it has been deleted
    for ``retention_days`` (its last update is the deletion time).
    """
    user=store.user(token);now=now or time.time();items=[]
    with store.connect() as db:
        rows=[dict(row) for row in db.execute('SELECT id,name,updated FROM projects WHERE deleted=1 AND owner=?',(user['id'],))]
        for row in rows:
            folder=store.project_dir(row['id'],db)
            # The whole folder goes, published results and the store inside it
            # together, so each inode is counted once (ADR-013): the per-name
            # rule of ``_entry`` would report an adopted project as holding no
            # bytes at all and promise nothing for a purge that frees them.
            held=_held(_walk(folder))
            age=(now-row['updated'])/86400
            items.append(dict(project_id=row['id'],name=row['name'],folder=str(folder),exists=folder.is_dir(),
                              files=held['files'],bytes=held['bytes'],inodes=held['inodes'],
                              deleted_days=round(age,1),eligible=age>=retention_days))
    items.sort(key=lambda item:item['project_id'])
    digest=hashlib.sha256(json.dumps([[item['project_id'],item['files'],item['bytes'],item['eligible']] for item in items]).encode()).hexdigest()
    return dict(projects=items,digest=digest,retention_days=retention_days,
                bytes=sum(item['bytes'] for item in items if item['eligible']))


def purge_deleted_projects(store,token,digest,*,retention_days=RETENTION_DAYS,now=None):
    """Remove the eligible projects of a confirmed dry run, folder and rows."""
    from .project_folders import finish,park,purge_rows
    current=deleted_projects(store,token,retention_days=retention_days,now=now)
    if current['digest']!=digest:
        raise ValueError('Os projetos excluídos mudaram desde a simulação. Revise a limpeza novamente.')
    user=store.user(token);purged=[]
    for item in current['projects']:
        if not item['eligible']:continue
        action=uuid4().hex
        with store.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            row=db.execute('SELECT owner,deleted FROM projects WHERE id=?',(item['project_id'],)).fetchone()
            if row is None or row['owner']!=user['id'] or not row['deleted']:continue
            folder=store.project_dir(item['project_id'],db)
            # The pending-deletion journal of project_folders makes this
            # recoverable: a crash before the commit keeps the folder, one
            # after it finishes the removal on the next open.
            park(store,db,folder,user['id'],item['project_id'])
            purge_rows(store,db,item['project_id'])
            db.execute('INSERT INTO lifecycle_actions VALUES (?,?,?,?,?,?,?)',
                       (action,item['project_id'],'purge_deleted_project',digest,
                        json.dumps(dict(name=item['name'],files=item['files'],bytes=item['bytes'])),time.time(),time.time()))
        finish(store,item['project_id'])
        purged.append(dict(project_id=item['project_id'],bytes=item['bytes'],files=item['files']))
    return dict(purged=purged,bytes=sum(item['bytes'] for item in purged))
