"""Two maintenance leftovers that no path of the product reached (#77).

Both follow the two steps of every other maintenance of the project: a dry run
that reports exactly what would change and returns a digest of that report, and
an application that recomputes the dry run and refuses a digest that no longer
matches.  Neither runs by itself.

**Free database pages.** SQLite only returns free pages to the file system in a
``VACUUM``, and no path of the product ran one: not a command of
``catalog_maintenance.py``, not the opening of the workspace, not ADR-010's
cleanup.  Whoever deleted many results kept the file at its peak size -- 15.5%
of a 9.16 GB database was free pages after #43's four steps.  This does not run
on its own either: rewriting a database of that size is expensive and needs
temporary space of the same order, which is why it is something to be able to
*ask for*, with the numbers in front of you.

**Project locations.** ``WorkspaceStore.project_dir`` reads
``project_locations`` and falls back to ``<root>/projects/<id>``.  Two
asymmetries survive there, and neither was reachable by any maintenance:

* a row naming a folder that is gone.  Removing only the row does **not** fix
  it: resolution then falls back to the default path, which is absent as well,
  so the ``dangling_location`` error simply moves.  For a project that is
  already logically deleted and has nothing on disk there is nothing to keep,
  so its rows go, through the same ``purge_rows`` the deletion flow uses.  For
  a project that is **not** deleted, nothing is touched: a live project whose
  folder vanished is the owner's decision, not a maintenance's.
* no row at all, with the folder present at the default path.  It resolves, so
  nothing is broken -- until the database is copied, where the fallback lands
  inside the copy, which holds no files.  That already turned one published
  measurement into zeros (corrected in #74).  The row is written so that
  resolution is explicit.

That second asymmetry is also why a project with **no** row and nothing at the
default path is only reported, never purged: that reading is exactly what a copy
of the database produces for a project whose folder is perfectly fine.  Only a
recorded row naming an absent folder is an unambiguous statement about the
workspace in front of us.  This was found by running the dry run against a copy
and watching it propose purging a project whose data was there all along.
"""
import hashlib
import json
import shutil
import sqlite3
import time
from pathlib import Path
from uuid import uuid4

#: A ``VACUUM`` writes a full temporary copy before replacing the original.
#: Asking for this much free space is the difference between refusing up front
#: and failing with the rewrite half done.
TEMPORARY_SPACE = 1.1


def _pragma(db, name):
    return db.execute('PRAGMA ' + name).fetchone()[0]


def _counts(db):
    """Row count of every table, which a ``VACUUM`` must not change."""
    names = [row[0] for row in db.execute(
        "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%' ORDER BY name")]
    return {name: db.execute('SELECT count(*) FROM "%s"' % name).fetchone()[0] for name in names}


def _digest(payload):
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def _database(data_dir):
    database = Path(data_dir) / 'workspace.sqlite3'
    if not database.is_file():
        raise ValueError('Banco de dados não encontrado: ' + str(database))
    return database


def free_pages(data_dir):
    """Dry run: what the free pages hold, and what reclaiming them would cost.

    Read-only, and deliberately not through ``WorkspaceStore``: constructing one
    migrates the schema, and a report must not change what it reports.
    """
    database = _database(data_dir)
    db = sqlite3.connect(f'{database.resolve().as_uri()}?mode=ro', uri=True)
    try:
        db.execute('PRAGMA query_only=ON')
        page_size = _pragma(db, 'page_size')
        pages = _pragma(db, 'page_count')
        free = _pragma(db, 'freelist_count')
        auto = _pragma(db, 'auto_vacuum')
    finally:
        db.close()
    file_bytes = database.stat().st_size
    wal = database.with_name(database.name + '-wal')
    report = dict(database=str(database), file_bytes=file_bytes,
                  wal_bytes=wal.stat().st_size if wal.is_file() else 0,
                  page_size=page_size, pages=pages, free_pages=free, free_bytes=free * page_size,
                  free_share=round(100 * free / pages, 2) if pages else 0.0,
                  estimated_bytes_after=(pages - free) * page_size,
                  temporary_space_needed=int(file_bytes * TEMPORARY_SPACE),
                  disk_free=shutil.disk_usage(database.parent).free,
                  auto_vacuum=('none', 'full', 'incremental')[auto] if auto in (0, 1, 2) else auto)
    report['enough_space'] = report['disk_free'] >= report['temporary_space_needed']
    # Asked for in #77 and answered here rather than applied: switching
    # auto_vacuum on an existing database requires a VACUUM of its own, and
    # from then on every page of the database carries pointer-map overhead.
    # The numbers to decide with belong in the report; the switch does not.
    report['incremental_note'] = (
        'auto_vacuum=INCREMENTAL devolveria espaço em pedaços, sem reescrever tudo, mas mudá-lo '
        'num banco existente exige ele mesmo um VACUUM completo, e passa a reservar páginas de '
        'ponteiro em todo o banco. Hoje o modo é ' + str(report['auto_vacuum']) + '.')
    report['digest'] = _digest([report['file_bytes'], report['page_size'], report['pages'], report['free_pages']])
    return report


def reclaim_free_pages(data_dir, digest, *, progress=None):
    """Run the ``VACUUM`` a dry run reported, and prove it changed no data.

    The row count of every table and ``PRAGMA integrity_check`` are taken before
    and after.  A ``VACUUM`` that moved a single row would be a defect of
    SQLite, not of this call, which is exactly why it is worth asserting here:
    the operation rewrites the whole file, and the report is what the owner has
    to go on.
    """
    current = free_pages(data_dir)
    if current['digest'] != digest:
        raise ValueError('O banco mudou desde a simulação. Revise as páginas livres novamente.')
    if not current['enough_space']:
        raise ValueError('Espaço livre insuficiente para o VACUUM: são necessários cerca de %d B e há %d B.'
                         % (current['temporary_space_needed'], current['disk_free']))
    if not current['free_pages']:
        return dict(skipped='Não há páginas livres a devolver.', **{
            key: current[key] for key in ('file_bytes', 'pages', 'free_pages')})
    database = Path(current['database'])
    action = uuid4().hex
    started = time.time()
    # Its own connection, with no implicit transaction: a VACUUM cannot run
    # inside one, and WorkspaceStore.connect opens one for every statement.
    db = sqlite3.connect(str(database), timeout=60, isolation_level=None)
    try:
        before = _counts(db)
        if _pragma(db, 'integrity_check') != 'ok':
            raise ValueError('O banco já apresenta erro de integridade; o VACUUM não é o passo certo agora.')
        if progress:
            progress(dict(phase='vacuum', bytes=current['file_bytes'], free_bytes=current['free_bytes']))
        db.execute('VACUUM')
        # So the reported size is the file's own, not the file plus a WAL that
        # still holds pages the VACUUM freed.
        db.execute('PRAGMA wal_checkpoint(TRUNCATE)')
        after = _counts(db)
        integrity = _pragma(db, 'integrity_check')
        remaining = _pragma(db, 'freelist_count')
    finally:
        db.close()
    file_bytes = database.stat().st_size
    moved = {name: [before.get(name), after.get(name)] for name in set(before) | set(after)
             if before.get(name) != after.get(name)}
    report = dict(action_id=action, bytes_before=current['file_bytes'], bytes_after=file_bytes,
                  bytes_freed=current['file_bytes'] - file_bytes,
                  predicted_bytes_after=current['estimated_bytes_after'],
                  free_pages_before=current['free_pages'], free_pages_after=remaining,
                  integrity=integrity, tables=len(after), rows_changed=moved,
                  seconds=round(time.time() - started, 1))
    with sqlite3.connect(str(database), timeout=60) as db:
        db.execute('INSERT INTO lifecycle_actions VALUES (?,?,?,?,?,?,?)',
                   (action, None, 'reclaim_free_pages', digest,
                    json.dumps({key: report[key] for key in
                                ('bytes_before', 'bytes_after', 'bytes_freed', 'free_pages_before')}),
                    started, time.time()))
    db.close()
    return report


LOCATION_ACTIONS = {
    'purge_rows': 'O projeto está excluído e a pasta que a sua linha nomeia não existe: as linhas são removidas.',
    'record_row': 'A pasta existe no caminho padrão: a localização passa a ser explícita.',
    'report_only': 'Só o dono decide este caso.',
    'none': 'A localização já está consistente.',
}
#: Why ``report_only`` was reached, which is never one single situation.
LOCATION_REPORTS = {
    'live_folder_missing': 'O projeto não está excluído e a pasta não existe: só o dono decide isto.',
    'no_row_nothing_there': (
        'Sem linha e sem pasta no caminho padrão. Isto é indistinguível de estar medindo uma cópia do '
        'banco, onde o caminho padrão cai dentro da cópia, que não tem arquivo nenhum -- foi o que já '
        'transformou uma medição publicada em zeros (#74). Nada é removido com base nisso.'),
}


def locations(store):
    """Dry run: how each project resolves its folder, and what is inconsistent.

    Opens nothing on disk beyond a ``is_dir`` per project.  The classification
    is the whole point: the two inconsistencies look alike in a report and need
    opposite treatments.
    """
    from .integrity import project_directories
    items = []
    with store.connect() as db:
        rows = {row[0]: row[1] for row in db.execute('SELECT project_id,path FROM project_locations')}
        folders = project_directories(db, store.root)
        projects = [dict(row) for row in db.execute('SELECT id,name,deleted FROM projects ORDER BY id')]
        orphans = sorted(set(rows) - {project['id'] for project in projects})
    for project in projects:
        pid = project['id']
        folder = folders.get(pid)
        exists = bool(folder and Path(folder).is_dir())
        recorded = pid in rows
        detail = None
        if exists and recorded:
            action = 'none'
        elif exists:
            action = 'record_row'
        elif not recorded:
            # No row and nothing at the default path says nothing certain: the
            # same reading comes from a copy of the database, where the default
            # path lands inside the copy.  Only a recorded row that names an
            # absent folder is an unambiguous statement about this workspace.
            action = 'report_only'
            detail = 'no_row_nothing_there'
        elif project['deleted']:
            action = 'purge_rows'
        else:
            action = 'report_only'
            detail = 'live_folder_missing'
        items.append(dict(project_id=pid, name=project['name'], deleted=bool(project['deleted']),
                          recorded=recorded, path=str(rows.get(pid) or ''), resolved=str(folder or ''),
                          folder_exists=exists, action=action,
                          reason=LOCATION_REPORTS[detail] if detail else LOCATION_ACTIONS[action]))
    # A row whose project no longer exists is not a location problem of any
    # project; _orphan_rows of the integrity assessment already reports it.
    for pid in orphans:
        items.append(dict(project_id=pid, name=None, deleted=None, recorded=True, path=str(rows[pid]),
                          resolved=str(rows[pid]), folder_exists=Path(rows[pid]).is_dir(),
                          action='purge_rows', reason='Linha de um projeto que não existe mais.'))
    summary = {name: sum(1 for item in items if item['action'] == name) for name in LOCATION_ACTIONS}
    return dict(projects=items, summary=summary,
                digest=_digest([[item['project_id'], item['action'], item['resolved']] for item in items]))


def reconcile_locations(store, digest, *, progress=None):
    """Apply the reconciliation a dry run reported, and nothing else."""
    from .project_folders import purge_rows
    current = locations(store)
    if current['digest'] != digest:
        raise ValueError('As localizações mudaram desde a simulação. Revise a reconciliação novamente.')
    purged = []
    recorded = []
    reported = [item['project_id'] for item in current['projects'] if item['action'] == 'report_only']
    for item in current['projects']:
        if item['action'] not in ('purge_rows', 'record_row'):
            continue
        action = uuid4().hex
        started = time.time()
        if progress:
            progress(dict(phase='locations', project_id=item['project_id'], action=item['action']))
        with store.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            row = db.execute('SELECT deleted FROM projects WHERE id=?', (item['project_id'],)).fetchone()
            if item['action'] == 'purge_rows':
                # Re-read under the lock: a folder that came back, or a project
                # that stopped being deleted, must not be purged on the
                # strength of a report taken before the lock.
                if row is not None:
                    if not row['deleted'] or Path(item['resolved']).is_dir():
                        continue
                    purge_rows(store, db, item['project_id'])
                else:
                    db.execute('DELETE FROM project_locations WHERE project_id=?', (item['project_id'],))
                purged.append(item['project_id'])
            else:
                if row is None or not Path(item['resolved']).is_dir():
                    continue
                if db.execute('SELECT 1 FROM project_locations WHERE project_id=?',
                              (item['project_id'],)).fetchone():
                    continue
                db.execute('INSERT INTO project_locations VALUES (?,?)',
                           (item['project_id'], item['resolved']))
                recorded.append(item['project_id'])
            db.execute('INSERT INTO lifecycle_actions VALUES (?,?,?,?,?,?,?)',
                       (action, item['project_id'], 'reconcile_location', digest,
                        json.dumps(dict(action=item['action'], resolved=item['resolved'])),
                        started, time.time()))
    return dict(purged=purged, recorded=recorded, reported=reported)
