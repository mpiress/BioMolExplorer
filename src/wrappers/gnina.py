"""GNINA rescoring wrapper (Mode A): score poses other engines already produced.

Nothing here docks anything.  Each pose arrives as the file Vina, DOCK6 or the
consensus published, is handed to GNINA with ``--score_only``, and comes back
with the convolutional metrics attached to the very same coordinates.  Two
properties follow from that and are the reason the block exists:

The original number is never replaced.  ``source_engine`` and ``source_score``
carry the score the producing engine wrote, in its own column, beside the GNINA
metrics in theirs.  A campaign that was ranked by Vina stays ranked by Vina;
this block adds a second reading, it does not reclassify the first.

The geometry is never touched.  ``pose_coordinates`` says ``original`` on every
row, and the published pose is a copy of the file that came in, byte for byte.
When that stops being true, it will be because the docking fraction wrote this
table, and the column will say so.

One pose per file is read.  Vina publishes a compound's poses in a single
PDBQT wrapped in MODEL/ENDMDL and its table cites the first; GNINA reads one
conformation per file and rejects that wrapper outright, so the block hands it
the cited conformation alone, atoms copied verbatim.  ``conformer_index`` and
``conformers_in_file`` put that choice in the report instead of leaving it to
be inferred from a filename.

The engine is optional.  A project without GNINA runs every other block exactly
as before; only this one refuses to start, and it says which setting to fill.

Scientific dependencies are imported inside the functions; importing this
module costs nothing beyond the standard library.
"""
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from biomolexplorer.paths import worker_count

REPORT = 'gnina_rescoring.csv'
SUMMARY = 'gnina_rescoring.json'
# The method this block implements, versioned: a later fraction that scores
# with a different strategy must not be mistaken for this one in a report.
METHOD = 'gnina-score-only-v1'
# Mode A runs on CPU by contract, so the report states it rather than leaving a
# reader to infer it from an absent flag.
HARDWARE = 'cpu'
# ``canonical_smiles`` is deliberately absent: a column by that name would make
# this report read as a compound table to the molecular boundary, which would
# then rewrite it row by row. The compound's identity here is ``compound_id``,
# and its structure belongs to the compound table that produced it.
FIELDS = ('pose_id', 'receptor_id', 'ligand_id', 'compound_id',
          'source_engine', 'source_score', 'source_table', 'source_row', 'resolved_by',
          'CNNscore', 'CNNaffinity', 'minimizedAffinity', 'CNNvariance', 'intramolecular_energy',
          'ranking_metric', 'ranking_score', 'ranking_direction',
          'method', 'gnina_version', 'cnn_scoring', 'cnn_model', 'hardware',
          'pose_coordinates', 'conformer_index', 'conformers_in_file', 'status', 'error',
          'pose_file', 'receptor_file', 'published_pose_file')


def _conformers(path):
    """How many conformations a published pose file holds, and which was read.

    Vina publishes every pose of a compound in one PDBQT and its table cites
    the first, so this block reads the first and the report says so.  Without
    these two columns a row would name a file of ten poses and leave which one
    was scored to be guessed, and the nine unscored ones differ from the scored
    one by far more than the numbers beside them.
    """
    from biomolexplorer.gnina_engine import model_count
    try:
        if Path(path).suffix.lower() != '.pdbqt':
            return 1, 1
        return 1, max(model_count(Path(path).read_text()), 1)
    except OSError:
        return 1, 1


def _logger():
    from biomolexplorer.diagnostics import get_logger
    return get_logger('gnina_rescoring')


def rescore_poses(base_input_path: str, base_output_path: str, target: str = 'MeuAlvo',
                  base_selected_mols: str = None, pose_inputs: list = None,
                  selected_receptors: list = None, selected_ligands: list = None,
                  excluded_pairs: list = None, gnina_path: str = None,
                  ranking_metric: str = 'CNNaffinity', cnn_scoring: str = 'rescore',
                  cnn_model: str = '', cpu_count: int = 0, timeout: float = 600.0):
    from biomolexplorer import gnina_tools, pose_sources
    from biomolexplorer.diagnostics import event
    from biomolexplorer.gnina_config import validate_parameters
    from biomolexplorer.gnina_engine import METRICS, OPTIONAL, score_pose
    from biomolexplorer.progress import report_progress
    validate_parameters({'ranking_metric': ranking_metric, 'cnn_scoring': cnn_scoring,
                         'cnn_model': cnn_model, 'cpu_count': cpu_count, 'timeout': timeout,
                         'gnina_path': gnina_path})
    logger = _logger()
    output = Path(base_output_path)
    executable = gnina_tools.gnina_executable(gnina_path)
    if executable is None:
        # Said once, before anything is written: a block that cannot run must
        # not leave a report that looks like an evaluation of nothing.
        raise ValueError('GNINA não foi encontrado nesta instalação. Informe o executável em "Instalação do GNINA", '
                         'defina BIOMOL_GNINA_PATH ou instale o motor antes de reavaliar poses. '
                         'Os demais blocos não dependem dele.')
    version = gnina_tools.gnina_version(executable)
    records = [dict(record) for record in (pose_inputs or [])]
    if not records:
        # Standalone and CLI execution resolve the poses from the input folder.
        records = pose_sources.from_directory(base_selected_mols or base_input_path, base_input_path)
    records = _selected(records, selected_receptors, selected_ligands, excluded_pairs)
    records = [record for record in records if record.get('pose')]
    if not records:
        raise ValueError('Nenhuma pose foi encontrada para reavaliar. Conecte resultados de Vina, DOCK6 ou Consenso, '
                         'ou selecione os arquivos de pose nas configurações do bloco.')
    output.mkdir(parents=True, exist_ok=True)
    event(logger, 'gnina_rescoring.started',
          f'GNINA rescoring started for {len(records)} poses',
          poses=len(records), method=METHOD, metric=ranking_metric, cnn_scoring=cnn_scoring,
          version=version or 'unknown', hardware=HARDWARE)
    report_progress(key='gnina.rescoring', completed=0, total=len(records))
    options = dict(cnn_scoring=cnn_scoring, cnn_model=cnn_model or '', cpu_count=cpu_count or 0)
    direction = METRICS[ranking_metric]['direction']

    def evaluate(record):
        try:
            if not record.get('receptor'):
                # GNINA scores a complex. A pose whose receptor was never
                # resolved is reported as such, not as a tool failure whose
                # message would name a missing dictionary key.
                raise ValueError('Receptor preparado não encontrado para '
                                 +str(record.get('receptor_id') or record.get('pose_id') or ''))
            return record, score_pose(executable, record['receptor'], record['pose'],
                                      timeout=timeout, **options), ''
        except Exception as error:                      # noqa: BLE001 - one pose must not stop the batch
            logger.warning('GNINA rescoring failed for %s', record.get('pose'), exc_info=True)
            return record, {}, str(error)[:400]

    rows = []; completed = 0
    with ThreadPoolExecutor(max_workers=_pool_size(len(records), cpu_count)) as pool:
        for record, metrics, failure in pool.map(evaluate, records):
            completed += 1
            if completed % 10 == 0 or completed == len(records):
                report_progress(key='gnina.rescoring', completed=completed, total=len(records))
            row = {key: '' for key in FIELDS}
            conformer, conformers = _conformers(record['pose'])
            row.update(pose_id=record.get('pose_id') or Path(record['pose']).name.split('.', 1)[0],
                       receptor_id=record.get('receptor_id') or '', ligand_id=record.get('ligand_id') or '',
                       compound_id=record.get('compound_id') or record.get('ligand_id') or '',
                       # The producing engine and its own number, untouched.
                       source_engine=record.get('engine') or '',
                       source_score=record.get('score') if record.get('score') not in (None, '') else '',
                       source_table=str(record.get('table') or ''),
                       source_row=record.get('row') if record.get('row') is not None else '',
                       resolved_by=record.get('resolved_by') or 'binding',
                       ranking_metric=ranking_metric, ranking_direction=direction,
                       method=METHOD, gnina_version=version, cnn_scoring=cnn_scoring,
                       cnn_model=cnn_model or '', hardware=HARDWARE,
                       pose_coordinates='original',
                       conformer_index=conformer, conformers_in_file=conformers,
                       status='scored' if metrics else 'failed', error=failure,
                       pose_file=str(record['pose']), receptor_file=str(record.get('receptor') or ''))
            for name in tuple(METRICS)+OPTIONAL:
                if name in metrics:
                    row[name] = metrics[name]
            if ranking_metric in metrics:
                row['ranking_score'] = metrics[ranking_metric]
            rows.append(row)
    _publish(rows, output)
    rows.sort(key=_order(direction))
    with (output/REPORT).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(FIELDS), extrasaction='ignore')
        writer.writeheader(); writer.writerows(rows)
    scored = sum(1 for row in rows if row['status'] == 'scored')
    engines = {}
    for row in rows:
        engines[row['source_engine'] or 'unknown'] = engines.get(row['source_engine'] or 'unknown', 0)+1
    summary = {'target': target, 'poses': len(rows), 'scored_poses': scored, 'failed_poses': len(rows)-scored,
               'method': METHOD, 'hardware': HARDWARE, 'conformational_search': False,
               'pose_coordinates': 'original', 'conformer_read': 1,
               'gnina_version': version, 'gnina_source': gnina_tools.gnina_source(gnina_path),
               'cnn_scoring': cnn_scoring, 'cnn_model': cnn_model or '',
               'ranking_metric': ranking_metric, 'ranking_direction': direction,
               'metrics': {name: {'direction': declared['direction'], 'description': declared['description']}
                           for name, declared in METRICS.items()},
               'source_engines': engines,
               'unresolved_inputs': sum(1 for row in rows if row['resolved_by'] == 'unresolved')}
    (output/SUMMARY).write_text(json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True), encoding='utf-8')
    event(logger, 'gnina_rescoring.completed',
          f'GNINA rescoring completed: {scored}/{len(rows)} poses scored',
          **{key: summary[key] for key in ('poses', 'scored_poses', 'failed_poses', 'ranking_metric')})
    report_progress(key='gnina.done', completed=len(rows), total=len(rows))
    return summary


def _selected(records, selected_receptors, selected_ligands, excluded_pairs):
    """The same selection the editor applies, for a standalone or CLI run."""
    receptors = {str(value) for value in (selected_receptors or []) if str(value).strip()}
    ligands = {str(value) for value in (selected_ligands or []) if str(value).strip()}
    if receptors:
        records = [r for r in records if str(r.get('receptor_id') or '') in receptors]
    if ligands:
        records = [r for r in records if {str(r.get('compound_id') or ''), str(r.get('ligand_id') or '')} & ligands]
    excluded = {str(value) for value in (excluded_pairs or []) if str(value).strip()}
    if excluded:
        from biomolexplorer.pose_catalog import complex_key
        records = [r for r in records if complex_key(r.get('compound_id') or r.get('ligand_id'),
                                                     r.get('receptor_id')) not in excluded]
    return records


def _pool_size(poses, cpu_count):
    """How many engines to run at once, without oversubscribing the machine.

    ``cpu_count`` is what each GNINA process is told it may use. Starting one
    process per worker thread on top of that would hand the machine several
    times its own cores and make every pose slower than running them in turn.
    """
    workers = worker_count()
    if cpu_count:
        workers = max(1, workers//int(cpu_count))
    return max(1, min(workers, poses))


def _order(direction):
    """Scored poses first, then by the ranking metric in its own direction."""
    from biomolexplorer.consensus_model import ASCENDING

    def key(row):
        value = row.get('ranking_score')
        ranked = isinstance(value, (int, float))
        return (not ranked, (value if direction == ASCENDING else -value) if ranked else 0.0,
                str(row['receptor_id']), str(row['compound_id']), str(row['pose_id']))
    return key


def _publish(rows, output):
    """Copy the evaluated poses and their receptors beside the report.

    Every pose keeps its own file. DOCK6 names a pose after its compound, so one
    compound docked to three receptors arrives three times under the same name;
    overwriting one with another would hand the next block a complex this run
    never scored.
    """
    from biomolexplorer.calculation_cache import copy_artifact
    poses = output/'poses'; context = output/'receptors'; owners = {}; published = 0
    for row in rows:
        source = Path(row['pose_file'])
        if row['status'] != 'scored' or not source.is_file():
            continue
        poses.mkdir(parents=True, exist_ok=True)
        name = (source.name if str(row['compound_id'] or '').casefold() in source.name.casefold()
                else row['pose_id']+''.join(source.suffixes[-2:] if '.lig' in source.suffixes
                                            else source.suffixes[-1:]))
        owner = (str(row['receptor_id'] or ''), str(row['pose_id'] or ''), str(source))
        qualified = [name]+[prefix+'_'+name for prefix in
                            (str(row['receptor_id'] or ''), str(row['pose_id'] or '')) if prefix]
        qualified.append(str(published)+'_'+name)
        destination = next((poses/candidate for candidate in qualified
                            if owners.setdefault(candidate, owner) == owner), poses/name)
        copy_artifact(source, destination)
        row['published_pose_file'] = str(destination)
        published += 1
        receptor = Path(row['receptor_file']) if row['receptor_file'] else None
        if receptor and receptor.is_file() and receptor.suffix.lower() == '.pdb':
            context.mkdir(parents=True, exist_ok=True)
            copy = context/receptor.name
            if not copy.exists():
                copy_artifact(receptor, copy)
    return published
