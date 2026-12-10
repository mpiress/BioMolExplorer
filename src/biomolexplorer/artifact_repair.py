"""Repair artifacts a consumer rewrote in their producer's folder (#85).

``perform_redocking`` used to write ``pdb_codes.csv`` into the folder it read
the complexes from, and that folder is the artifact folder of whoever retrieved
the structures.  It wrote the index down to the pairs that survived preparation,
so a single failed preparation truncated the producer's own table.  Nobody
re-recorded the producer's manifest afterwards, and a unit whose manifest does
not match is never reused again: on the reference workspace that left 57 units
unreusable over three files.  The wrapper no longer writes there (it gives the
index back exactly as it found it), which stops new damage but does not undo
what is already recorded.

This is the undo, in the two steps every other maintenance of the project
follows: a dry run that reports exactly what would change and returns a digest
of that report, and an application that recomputes the dry run and refuses a
digest that no longer matches.  Neither runs by itself.

The important part is that it **restores** rather than blesses.  Re-recording a
manifest against whatever is on disk would make the units reusable again while
writing the damage into the record as if it were the producer's output.  Instead
the producer's table is rebuilt from the two intact files beside it --
``ligand_candidates.csv`` and ``retrieval_report.json``, which the same
execution wrote and nothing ever rewrote -- through the producer's own writer
and its own selection rule.  The rebuild is accepted **only** when its sha256
equals the digest the damaged units recorded, so a restoration is proved, not
argued: either the bytes come back exactly as they were or the file is reported
and left alone.

Units that recorded the *damaged* bytes exist as well, and they are the other
half of the same defect: a stage re-records its manifest on every reuse, so the
stages picked the truncated file up and have been carrying it ever since.
Restoring the file would break exactly those, which is why their entries are
re-recorded to the restored digest in the same step -- truthful, because the
restored bytes are that producer's own output.
"""
import hashlib
import json
import os
import time
from pathlib import Path
from uuid import uuid4

#: Rebuilt by :func:`_rebuilt`, from the files named here in the same folder.
REPAIRABLE = 'pdb_codes.csv'
NEIGHBOURS = ('ligand_candidates.csv', 'retrieval_report.json')
#: The operation whose folder it is.  A table of the same name under any other
#: operation is a different file with a different writer, and is not touched.
PRODUCER = 'retrieve_structures'

ACTIONS = {
    'restore': 'Os bytes do produtor são reconstruídos e conferem com o digest registrado.',
    'report_only': 'Só o dono decide este caso.',
}
REPORTS = {
    'not_repairable': (
        'Não é um índice de produtor que esta manutenção saiba reconstruir. Nada é escrito com base '
        'em bytes que não se possa provar.'),
    'neighbours_missing': (
        'Os arquivos intactos ao lado do índice não estão lá, e são eles que permitem reconstruí-lo.'),
    'rebuild_differs': (
        'A reconstrução não confere com nenhum digest registrado para este arquivo: o que está em '
        'disco não é só o índice truncado, e restaurá-lo seria um palpite.'),
    'several_candidates': (
        'Mais de um digest registrado confere com a reconstrução, o que não deveria ser possível; '
        'o caso é reportado em vez de resolvido por conta própria.'),
    'shared_inode': (
        'O arquivo tem mais de um nome no sistema de arquivos: escrever por ele alteraria também o '
        'objeto que o outro nome aponta (ADR-013).'),
    'rebuild_failed': (
        'Os arquivos ao lado do índice não puderam ser lidos como a reconstrução exige. O arquivo é '
        'relatado, e a simulação dos demais segue.'),
    'rows_would_be_lost': (
        'O arquivo em disco tem linhas que a reconstrução não tem, então o que está lá não é o índice '
        'do produtor truncado: restaurá-lo descartaria essas linhas. O caso é reportado.'),
}


def _digest(payload):
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def _file_digest(path):
    # The same function the manifest was written with, so a comparison means
    # what it looks like it means.
    from .stage_cache import file_digest
    return file_digest(path)


def _units(stages):
    """Every unit of the census: a stage, and each of its batches."""
    for stage in stages:
        yield stage, stage
        for batch in stage.get('batches') or []:
            yield stage, batch


def _rebuilt(folder, selection):
    """The producer's table, through the producer's own rule and writer.

    ``crawlers.complex`` keeps one row per selected ligand, in the order the
    candidates were written, with the structure's resolution.  Reproducing the
    rule here and the bytes through :func:`storage.write_dataframe` is what
    makes the result comparable to a recorded digest at all.
    """
    from pandas import DataFrame, read_csv
    from .storage import write_dataframe
    from tempfile import TemporaryDirectory
    candidates = read_csv(folder / 'ligand_candidates.csv', dtype=str, keep_default_na=False)
    records = [[row['PDB_CODE'], row['LIGAND'], row['RESNUM'], row['CHAIN'], row['RESOLUTION']]
               for _, row in candidates.iterrows()
               if selection == 'all' or str(row['RECOMMENDED']).lower() == 'true']
    frame = DataFrame(records, columns=['PDB_CODE', 'LIGAND', 'RESNUM', 'CHAIN', 'RESOLUTION'])
    with TemporaryDirectory() as temporary:
        target = Path(temporary) / REPAIRABLE
        write_dataframe(frame, target)
        return target.read_bytes(), len(records)


def _rows_only_on_disk(path, rebuilt):
    """Rows the file holds that the reconstruction does not, header aside.

    A truncation leaves a subset, which is the only shape this maintenance
    restores.  Anything the reconstruction cannot account for is somebody's
    data, and it stays.
    """
    import csv
    import io

    def rows(text):
        reader = csv.reader(io.StringIO(text))
        return [tuple(row) for row in reader if row][1:]

    try:
        found = rows(path.read_text(encoding='utf-8-sig'))
    except (OSError, UnicodeDecodeError):
        return [['<ilegível>']]
    expected = rows(rebuilt.decode('utf-8'))
    return [list(row) for row in found if row not in expected]


def _selection(folder):
    report = json.loads((folder / 'retrieval_report.json').read_text(encoding='utf-8'))
    triage = report.get('ligand_triage') or {}
    return triage.get('selection') or (report.get('filters') or {}).get('ligand_selection') or 'recommended'


def plan(store):
    """Dry run: every manifest entry whose bytes diverge, and what to do with it.

    Reads the database and the artifacts; writes nothing.
    """
    files = {}
    with store.connect() as db:
        runs = [(row['id'], row['project_id'], json.loads(row['stages']))
                for row in db.execute('SELECT id,project_id,stages FROM runs ORDER BY created')]
    computed = {}
    for run_id, project_id, stages in runs:
        for stage, unit in _units(stages):
            for path, recorded in (unit.get('artifact_manifest') or {}).items():
                if not os.path.isfile(path):
                    continue
                if path not in computed:
                    computed[path] = _file_digest(path)
                if computed[path] == recorded:
                    continue
                entry = files.setdefault(path, dict(project_id=project_id, operations=set(), recorded={}))
                entry['operations'].add(stage.get('operation'))
                entry['recorded'].setdefault(recorded, []).append(
                    dict(run_id=run_id, stage_id=stage.get('id'), label=unit.get('label')))
    items = []
    for path in sorted(files):
        entry = files[path]
        folder = Path(path).parent
        current = computed[path]
        item = dict(path=path, project_id=entry['project_id'], operations=sorted(entry['operations']),
                    current=current, current_bytes=os.path.getsize(path),
                    recorded=sorted(entry['recorded']), units=sum(len(v) for v in entry['recorded'].values()),
                    action='report_only', target=None, restored_bytes=None, rows=None, re_record=[])
        detail = None
        data = None
        if Path(path).name != REPAIRABLE or entry['operations'] != {PRODUCER}:
            detail = 'not_repairable'
        elif not all((folder / name).is_file() for name in NEIGHBOURS):
            detail = 'neighbours_missing'
        elif os.stat(path).st_nlink != 1:
            detail = 'shared_inode'
        else:
            try:
                data, rows = _rebuilt(folder, _selection(folder))
            except Exception:
                # One unreadable neighbour is a file to report, not a reason to
                # abandon the dry run of every other one.
                data = None
                detail = 'rebuild_failed'
        if detail is None and data is not None:
            rebuilt = hashlib.sha256(data).hexdigest()
            matching = [recorded for recorded in entry['recorded'] if recorded == rebuilt]
            lost = _rows_only_on_disk(Path(path), data)
            if len(matching) > 1:
                detail = 'several_candidates'
            elif not matching:
                detail = 'rebuild_differs'
            elif lost:
                # Found on the reference workspace: one of the three indexes
                # held two structures the candidates beside it never listed, one
                # of them the very structure published in that folder.  The
                # digest matched all the same, so matching alone is not enough:
                # a repair that discards rows is not a repair.
                detail = 'rows_would_be_lost'
                item['would_lose'] = lost
            else:
                item.update(action='restore', target=rebuilt, restored_bytes=len(data), rows=rows)
        if detail:
            item['reason'] = REPORTS[detail]
        else:
            item['reason'] = ACTIONS['restore']
        items.append(item)
    # A unit that recorded the damaged bytes is the other half of the defect,
    # and restoring the file is what makes its entry wrong.  Both halves move
    # together or neither does.
    for item in items:
        if item['action'] != 'restore':
            continue
        for run_id, project_id, stages in runs:
            for stage, unit in _units(stages):
                recorded = (unit.get('artifact_manifest') or {}).get(item['path'])
                if recorded is not None and recorded != item['target']:
                    item['re_record'].append(dict(run_id=run_id, stage_id=stage.get('id'),
                                                  label=unit.get('label'), was=recorded, field='artifact_manifest'))
                for record in unit.get('artifact_records') or []:
                    if record.get('path') == item['path'] and \
                            record.get('content_sha256') not in (None, item['target']):
                        item['re_record'].append(dict(run_id=run_id, stage_id=stage.get('id'),
                                                      label=unit.get('label'),
                                                      was=record.get('content_sha256'), field='content_sha256'))
    summary = dict(files=len(items),
                   restore=sum(1 for item in items if item['action'] == 'restore'),
                   report_only=sum(1 for item in items if item['action'] == 'report_only'),
                   units_unreusable=sum(item['units'] for item in items),
                   units_reusable_after=sum(item['units'] for item in items if item['action'] == 'restore'),
                   entries_re_recorded=sum(len(item['re_record']) for item in items))
    return dict(files=items, summary=summary,
                digest=_digest([[item['path'], item['action'], item['current'], item['target'],
                                 sorted({(ref['run_id'], ref['stage_id']) for ref in item['re_record']})]
                                for item in items]))


def apply(store, digest, *, progress=None):
    """Restore exactly what a dry run listed, and nothing else."""
    current = plan(store)
    if current['digest'] != digest:
        raise ValueError('Os artefatos mudaram desde a simulação. Revise o reparo novamente.')
    planned = [item for item in current['files'] if item['action'] == 'restore']
    if not planned:
        return dict(skipped='Não há artefato a restaurar.', reported=[item['path'] for item in current['files']])
    action = uuid4().hex
    started = time.time()
    restored = []
    for item in planned:
        path = Path(item['path'])
        folder = path.parent
        if progress:
            progress(dict(phase='restore', path=str(path), rows=item['rows']))
        data, rows = _rebuilt(folder, _selection(folder))
        # Re-proved under the hand that writes, not only in the report: the
        # rebuild is the whole licence to overwrite the file.
        if hashlib.sha256(data).hexdigest() != item['target']:
            raise ValueError('A reconstrução de %s deixou de conferir com o digest registrado.' % path)
        if os.stat(path).st_nlink != 1:
            raise ValueError('%s passou a ter mais de um nome; o reparo não escreve por ele.' % path)
        # Written as bytes and verified in place *before* the file is replaced,
        # so a write that did not produce the proved bytes never becomes the
        # artifact: the temporary file is what is discarded, not the original.
        mode = os.stat(path).st_mode & 0o777
        temporary = path.with_name(path.name + '.repair.tmp')
        try:
            with temporary.open('wb') as stream:
                stream.write(data)
                stream.flush()
                os.fsync(stream.fileno())
            if _file_digest(temporary) != item['target']:
                raise ValueError('A escrita de %s não resultou nos bytes esperados.' % path)
            os.chmod(temporary, mode)
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)
        restored.append(dict(path=str(path), digest=item['target'], bytes=len(data), rows=rows,
                             units_reusable=item['units']))
    targets = {item['path']: item['target'] for item in planned}
    re_recorded = 0
    with store.connect() as db:
        db.execute('BEGIN IMMEDIATE')
        for row in db.execute('SELECT id,stages FROM runs').fetchall():
            stages = json.loads(row['stages'])
            changed = False
            for _, unit in _units(stages):
                manifest = unit.get('artifact_manifest') or {}
                for path, target in targets.items():
                    if manifest.get(path) not in (None, target):
                        manifest[path] = target
                        changed = True
                        re_recorded += 1
                # The result index records the same bytes under its own field,
                # and it recorded the damaged ones: a stage re-records on every
                # reuse, so this is where the truncated file was written down.
                for record in unit.get('artifact_records') or []:
                    target = targets.get(record.get('path'))
                    if target and record.get('content_sha256') not in (None, target):
                        record['content_sha256'] = target
                        changed = True
                        re_recorded += 1
            if changed:
                db.execute('UPDATE runs SET stages=? WHERE id=?', (json.dumps(stages), row['id']))
        db.execute('INSERT INTO lifecycle_actions VALUES (?,?,?,?,?,?,?)',
                   (action, None, 'repair_artifacts', digest,
                    json.dumps(dict(restored=[item['path'] for item in restored], entries=re_recorded)),
                    started, time.time()))
    return dict(action_id=action, restored=restored, entries_re_recorded=re_recorded,
                reported=[item['path'] for item in current['files'] if item['action'] != 'restore'],
                seconds=round(time.time() - started, 1))
