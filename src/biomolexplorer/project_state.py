"""Portable project snapshots, audit history and content-addressed file versions."""
import copy
import hashlib
import json
import os
import shutil
import time
from pathlib import Path
from uuid import uuid4

EXCLUDED = {'.history', '.exports', '.input-cache', 'project.json'}
# The store the input views of ``.input-cache`` reference instead of copying
# (#40), inside the cache itself so it stays one removable unit.  Declared here,
# with the rest of the project layout, because ``pipeline`` writes it and
# ``lifecycle`` reclaims from it.
INPUT_OBJECTS = '.store'
_DIGESTS = {}


def translate(value, old, new):
    if isinstance(value, str):
        return new + value[len(old):] if value == old or value.startswith(old + '/') else value
    if isinstance(value, list):
        return [translate(v, old, new) for v in value]
    if isinstance(value, dict):
        return {translate(k, old, new): translate(v, old, new) for k, v in value.items()}
    return value


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def snapshot(store, db, project_id, *, compact_runs=True):
    """The project's state for the audit history and for export.

    The compact form is the default on write (#41): the execution JSON goes to
    a content-addressed blob and the snapshot refers to it, which the reference
    workspace measured at 504.9 MB against 105.4 MB per snapshot of its large
    project.  ``read_snapshot`` reads both forms, so a project written by an
    older release keeps working; ``compact_runs=False`` is for the one caller
    that needs the runs inline, the ``.bme.zip`` export, whose archive leaves
    the blobs out on purpose.  The marker is set here, and not by the callers,
    so no caller can write a compact state that does not declare itself."""
    root = store.project_dir(project_id,db)
    project = dict(db.execute('SELECT * FROM projects WHERE id=?', (project_id,)).fetchone())
    project['pipeline'] = json.loads(project['pipeline'])
    project['tags'] = json.loads(project['tags'])
    assets = [dict(r) for r in db.execute('SELECT * FROM assets WHERE project_id=?', (project_id,))]
    if compact_runs:
        runs=_snapshot_runs(db,project_id,root)
    else:
        runs = [dict(r) for r in db.execute("SELECT * FROM runs WHERE project_id=? AND status NOT IN ('queued','running','awaiting_input')", (project_id,))]
        for run in runs:
            run['stages'] = json.loads(run['stages'])
    members = [dict(r) for r in db.execute('SELECT m.*,u.email FROM members m JOIN users u ON u.id=m.user_id WHERE project_id=?', (project_id,))]
    active = {r[0] for r in db.execute("SELECT id FROM runs WHERE project_id=? AND status IN ('queued','running','awaiting_input')", (project_id,))}
    registered_assets = {a['id'] for a in assets}
    files, directories = {}, []
    blobs = root / '.history' / 'blobs'
    blobs.mkdir(parents=True, exist_ok=True, mode=0o700)
    for folder, subfolders, filenames in os.walk(root, followlinks=False):
        relative = Path(folder).relative_to(root)
        subfolders[:] = [name for name in subfolders if name not in EXCLUDED and not (Path(folder) / name).is_symlink()
                         and not (name in ('cache','.calculation-cache','matplotlib','__pycache__') and
                                  ('.biomolexplorer' in relative.parts or 'artifacts' in relative.parts))
                         and not (relative == Path('runs') and name in active)
                         and not (relative == Path('assets') and name not in registered_assets)]
        if relative.parts:
            directories.append(relative.as_posix())
        for name in filenames:
            if name in EXCLUDED:
                continue
            path = Path(folder) / name
            if path.is_symlink() or not path.is_file():
                raise ValueError('O projeto contém um arquivo simbólico. Use arquivos regulares para versionar e exportar.')
            stat = path.stat()
            signature=(stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)
            cached=_DIGESTS.get(str(path))
            key=cached[1] if cached and cached[0]==signature else digest(path)
            _DIGESTS[str(path)]=(signature,key)
            blob = blobs / key
            if not blob.exists():
                temporary = blobs / (key + '.' + uuid4().hex)
                shutil.copyfile(path, temporary)
                temporary.replace(blob)
            files[path.relative_to(root).as_posix()] = {'sha256': key, 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns}
    edits=[dict(r) for r in db.execute('SELECT * FROM compound_edits WHERE project_id=?',(project_id,))] if db.execute("SELECT 1 FROM sqlite_master WHERE name='compound_edits'").fetchone() else []
    state = translate({'project': project, 'assets': assets, 'runs': runs, 'members': members, 'edits':edits}, str(root), '@project')
    state.update(files=files, directories=directories)
    preference=db.execute('SELECT stage_ids,confirmed,updated FROM execution_preferences WHERE project_id=?',(project_id,)).fetchone()
    state['execution_preferences']=dict(order=json.loads(preference[0]),confirmed=bool(preference[1]),updated=preference[2]) if preference else None
    state['block_registry']=[dict(id=row[0],block_id=row[1]) for row in db.execute(
        'SELECT stage_id,block_id FROM block_ids WHERE project_id=?',(project_id,))]
    return {'_compact_runs':True,**state} if compact_runs else state


def mirror(store, db, project_id):
    row = dict(db.execute('SELECT * FROM projects WHERE id=?', (project_id,)).fetchone())
    for key in ('tags', 'pipeline'):
        row[key] = json.loads(row[key])
    root = store.project_dir(project_id,db)
    value = translate(row, str(root), '@project')
    value.pop('owner', None)
    temporary = root / ('.project-' + uuid4().hex)
    temporary.write_text(json.dumps({'format': 'biomolexplorer-project', 'version': 1, **value}, ensure_ascii=False, indent=2), encoding='utf-8')
    temporary.replace(root / 'project.json')


def record(store, db, project_id, user_id, action, summary, before=None, reuse_snapshot=False, *, compact_runs=True):
    root = store.project_dir(project_id,db)
    if reuse_snapshot and before is not None:
        # Pipeline-only saves do not modify assets, results, members or files.
        # Preserve the complete rollback snapshot while avoiding a second walk
        # over every scientific artifact and a second serialization of runs.
        state=copy.deepcopy(before)
        project=dict(db.execute('SELECT * FROM projects WHERE id=?',(project_id,)).fetchone())
        project['pipeline']=json.loads(project['pipeline']);project['tags']=json.loads(project['tags'])
        state['project']=translate(project,str(root),'@project')
        state['block_registry']=[dict(id=row[0],block_id=row[1]) for row in db.execute(
            'SELECT stage_id,block_id FROM block_ids WHERE project_id=?',(project_id,))]
    else:
        state = snapshot(store, db, project_id, compact_runs=compact_runs)
    folder = root / '.history' / 'snapshots'
    folder.mkdir(parents=True, exist_ok=True)
    event_id = uuid4().hex
    for suffix, value in (('after', state), ('before', before)):
        if value is not None:
            (folder / f'{event_id}-{suffix}.json').write_text(json.dumps(value, ensure_ascii=False), encoding='utf-8')
    actor = db.execute('SELECT name,email FROM users WHERE id=?', (user_id,)).fetchone()
    db.execute('INSERT INTO project_history VALUES (?,?,?,?,?,?,?,?,?)',
               (event_id, project_id, user_id, actor['name'] if actor else 'Sistema', actor['email'] if actor else '',
                action, summary, time.time(), int(before is not None)))
    db.execute('UPDATE projects SET updated=? WHERE id=?', (time.time(), project_id))
    mirror(store, db, project_id)
    return event_id


def _snapshot_runs(db,project_id,root):
    """Archive exact execution JSON as immutable blobs, bounded to 1 MiB RAM."""
    folder=root/'.history'/'run-stages'
    folder.mkdir(parents=True,exist_ok=True)
    index_path=folder/'index.json'
    try:index=json.loads(index_path.read_text())
    except (OSError,ValueError):index={}
    revisions={row[0]:row[1] for row in db.execute('SELECT run_id,revision FROM result_read_versions')} if db.execute(
        "SELECT 1 FROM sqlite_master WHERE name='result_read_versions'").fetchone() else {}
    revisioned=db.execute("SELECT 1 FROM sqlite_master WHERE type='trigger' AND name='result_read_update'").fetchone() is not None
    runs=[]
    for row in db.execute("SELECT rowid AS blob_id,id,project_id,user_id,status,created,updated,error FROM runs WHERE project_id=? AND status NOT IN ('queued','running','awaiting_input')",(project_id,)):
        run=dict(row);rowid=run.pop('blob_id')
        stamp=[rowid,revisions.get(run['id'],0 if revisioned else None),run['updated']]
        previous=index.get(run['id'],{})
        key=previous.get('sha256','')
        valid_key=isinstance(key,str) and len(key)==64 and all(c in '0123456789abcdef' for c in key)
        blob_stamp=None
        if valid_key:
            try:
                stat=(folder/(key+'.json')).stat()
                blob_stamp=[stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns]
            except OSError:blob_stamp=None
        if previous.get('stamp')!=stamp or stamp[1] is None or not valid_key or blob_stamp is None or previous.get('blob_stamp')!=blob_stamp:
            temporary=folder/('pending-'+uuid4().hex)
            digest_value=hashlib.sha256()
            try:
                with db.blobopen('runs','stages',rowid,readonly=True) as blob,temporary.open('wb') as stream:
                    for chunk in iter(lambda:blob.read(1024*1024),b''):
                        digest_value.update(chunk);stream.write(chunk)
                key=digest_value.hexdigest()
                temporary.replace(folder/(key+'.json'))
            finally:temporary.unlink(missing_ok=True)
            stat=(folder/(key+'.json')).stat()
            index[run['id']]={'stamp':stamp,'sha256':key,
                'blob_stamp':[stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns]}
        run['stages']={'_stage_blob':key,'source_root_json':json.dumps(str(root))}
        runs.append(run)
    temporary=index_path.with_name('index-'+uuid4().hex)
    try:
        temporary.write_text(json.dumps(index));temporary.replace(index_path)
    finally:temporary.unlink(missing_ok=True)
    return runs


def read_snapshot(store, project_id, event_id, side='before', db=None):
    root=store.project_dir(project_id,db)
    seen=set()
    while True:
        key=(event_id,side)
        if key in seen:raise ValueError('Cyclic audit snapshot reference')
        seen.add(key)
        path=root/'.history'/'snapshots'/f'{event_id}-{side}.json'
        state=json.loads(path.read_text(encoding='utf-8'))
        if '_snapshot_reference' not in state:break
        event_id=state['_snapshot_reference'];side=state['side']
        if (not isinstance(event_id,str) or len(event_id)!=32 or
                any(c not in '0123456789abcdef' for c in event_id) or side not in ('before','after')):
            raise ValueError('Invalid audit snapshot reference')
    for run in state.get('runs',[]):
        reference=run.get('stages')
        if not isinstance(reference,dict) or '_stage_blob' not in reference:continue
        key=reference['_stage_blob']
        if not isinstance(key,str) or len(key)!=64 or any(c not in '0123456789abcdef' for c in key):
            raise ValueError('Invalid audit stage blob')
        blob=root/'.history'/'run-stages'/(key+'.json')
        if blob.is_symlink():raise ValueError('Invalid audit stage blob link')
        if digest(blob)!=key:raise ValueError('Corrupt audit stage blob')
        run['stages']=translate(json.loads(blob.read_text()),json.loads(reference['source_root_json']),'@project')
    return state


def restore_database(store, db, project_id, state, owner=None):
    root = store.project_dir(project_id,db)
    state = translate(state, '@project', str(root))
    project = state['project']
    db.execute('DELETE FROM execution_preferences WHERE project_id=?',(project_id,))
    preference=state.get('execution_preferences')
    if preference:
        db.execute('INSERT INTO execution_preferences VALUES(?,?,?,?)',(project_id,json.dumps(preference['order']),int(preference['confirmed']),preference['updated']))
    for item in state.get('block_registry',project['pipeline']):
        if item.get('block_id'):
            db.execute('INSERT OR IGNORE INTO block_ids VALUES (?,?,?)',(project_id,item['id'],item['block_id']))
    db.execute('UPDATE projects SET name=?,description=?,color=?,tags=?,pipeline=?,archived=?,deleted=?,revision=revision+1,updated=? WHERE id=?',
               (project['name'], project['description'], project['color'], json.dumps(project['tags']),
                json.dumps(project['pipeline']), project['archived'], 0, time.time(), project_id))
    for table in ('assets', 'runs', 'members'):
        db.execute(f'DELETE FROM {table} WHERE project_id=?', (project_id,))
    for row in state['assets']:
        db.execute('INSERT INTO assets VALUES (?,?,?,?,?,?,?)', (row['id'], project_id, row['name'], row['path'], row['size'], row['kind'], row['created']))
    current_owner = owner or db.execute('SELECT owner FROM projects WHERE id=?', (project_id,)).fetchone()[0]
    for row in state['runs']:
        user_id = row['user_id'] if db.execute('SELECT 1 FROM users WHERE id=?', (row['user_id'],)).fetchone() else current_owner
        db.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,?)', (row['id'], project_id, user_id, row['status'], json.dumps(row['stages']), row['created'], row['updated'], row['error']))
    for row in state['members']:
        user = db.execute('SELECT id FROM users WHERE email=?', (row['email'],)).fetchone()
        if user and user[0] != current_owner:
            db.execute('INSERT INTO members VALUES (?,?,?,?)', (project_id, user[0], row['role'], row['accepted'] if owner is None else 0))
    if state.get('edits') or db.execute("SELECT 1 FROM sqlite_master WHERE name='compound_edits'").fetchone():
        db.execute('CREATE TABLE IF NOT EXISTS compound_edits(id TEXT PRIMARY KEY, project_id TEXT, user_id TEXT, run_id TEXT, stage_id TEXT, path TEXT, compound_id TEXT, backup TEXT, created REAL)')
        db.execute('DELETE FROM compound_edits WHERE project_id=?',(project_id,))
        for row in state.get('edits',[]):
            db.execute('INSERT INTO compound_edits VALUES (?,?,?,?,?,?,?,?,?)',(row['id'],project_id,current_owner if owner else row['user_id'],row['run_id'],row['stage_id'],row['path'],row['compound_id'],row['backup'],row['created']))


def rollback(store, token, project_id, event_id):
    actor = store.user(token)
    store.project(token, project_id, 'owner')
    root = store.project_dir(project_id)
    with store.connect() as db:
        db.execute('BEGIN IMMEDIATE')
        store._require_user(actor['id'], project_id, 'owner')
        event = db.execute('SELECT * FROM project_history WHERE id=? AND project_id=? AND has_before=1', (event_id, project_id)).fetchone()
        if not event:
            raise ValueError('Esta alteração não possui uma versão anterior disponível.')
        if db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running','awaiting_input')", (project_id,)).fetchone():
            raise ValueError('Aguarde ou cancele a execução antes de restaurar uma versão.')
        before = snapshot(store, db, project_id)
        target = read_snapshot(store, project_id, event_id, db=db)
        recovery = root / '.history' / ('restore-' + uuid4().hex)
        staged, backup = recovery / 'staged', recovery / 'backup'
        staged.mkdir(parents=True)
        backup.mkdir()
        moved = []
        try:
            for directory in target['directories']:
                (staged / directory).mkdir(parents=True, exist_ok=True)
            for name, info in target['files'].items():
                path = Path(name)
                if path.is_absolute() or '..' in path.parts or path.parts[0] in EXCLUDED:
                    raise ValueError('Caminho inválido na versão do projeto.')
                blob = root / '.history' / 'blobs' / info['sha256']
                if digest(blob) != info['sha256']:
                    raise ValueError('Um arquivo do histórico está incompleto ou foi alterado.')
                destination = staged / path
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(blob, destination)
                os.utime(destination, ns=(info['mtime_ns'], info['mtime_ns']))
            for path in list(root.iterdir()):
                if path.name not in EXCLUDED:
                    path.replace(backup / path.name)
                    moved.append(path.name)
            for path in list(staged.iterdir()):
                path.replace(root / path.name)
            restore_database(store, db, project_id, target)
            record(store, db, project_id, actor['id'], 'rollback', f'Restauração para antes de: {event["summary"]}', before)
            db.commit()
        except BaseException:
            for path in list(root.iterdir()):
                if path.name not in EXCLUDED and path.name not in moved:
                    shutil.rmtree(path) if path.is_dir() else path.unlink()
            for path in backup.iterdir():
                destination = root / path.name
                if destination.exists():
                    shutil.rmtree(destination) if destination.is_dir() else destination.unlink()
                path.replace(destination)
            db.rollback()
            mirror(store,db,project_id)
            raise
        finally:
            shutil.rmtree(recovery, ignore_errors=True)
    return store.project(token, project_id)
