"""GNINA docking wrapper (Mode B): a third engine, beside Vina and DOCK6.

This block searches.  It takes the receptors the campaign prepared and the
compounds it selected, generates conformations inside a declared box, and ranks
them with the convolutional network.  Four properties are deliberate:

It is a peer, not a replacement.  The result is a ``docking_results.csv`` with
the same identities, the same ``receptor_id``, the same ``engine`` and ``score``
columns the other two engines write, which is what lets the generalized
consensus read it as one more ranking source without knowing it exists.

It shares the preparation.  The ligand handed to GNINA is the same prepared
conformer Vina receives, and the box centre is the one the receptor preparation
wrote for this complex.  Two engines told to dock "the same site" search the
same volume; otherwise the consensus between them compares two sites.

What ranked the table is written in the table.  One run yields three metrics
that disagree, so ``ranking_metric`` and ``ranking_direction`` travel on every
row, and ``score`` holds the metric those columns name.

Where it ran is part of the result.  ``hardware`` says cpu or gpu, ``seed``
says which seed the search was given, and the model and strategy are recorded,
because all of them change what the numbers mean.

A seed is not by itself a promise of repetition.  Measured against the real
engine: with ``--seed 42`` and a single thread, two runs come back identical;
with the same seed across sixteen threads, or on the GPU, four compounds out of
five land on different minima, and the published order changes.  The search is
pinned by the seed and the thread count together, so ``cpu_threads`` travels
beside ``seed``, and ``repeatable`` says plainly whether this run's combination
pins it.  Without that column a reader sees ``seed 42`` and concludes something
the number does not support.

Scientific dependencies are imported inside the functions; importing this
module costs nothing beyond the standard library.
"""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from biomolexplorer.paths import worker_count

SUMMARY = 'gnina_docking.json'
# The method this block implements, versioned so that a later fraction which
# docks differently is not mistaken for this one in a published result.
METHOD = 'gnina-dock-v1'
ENGINE = 'gnina'
# Where the poses of this engine land, beside Vina/ and Dock6/.
FOLDER = 'Gnina'
# Every column this engine adds to the shared docking table. The shared ones
# (molecule_chembl_id, canonical_smiles, receptor_id, engine, score,
# conformer_file) come from the table contract, not from here.
EXTRA_FIELDS = ('CNNscore', 'CNNaffinity', 'minimizedAffinity', 'CNNvariance',
                'ranking_metric', 'ranking_direction', 'conformer_index', 'poses_generated',
                'method', 'gnina_version', 'cnn_scoring', 'cnn_model', 'empirical_scoring',
                'hardware', 'seed', 'cpu_threads', 'gpu_device', 'repeatable',
                'exhaustiveness', 'num_modes', 'box_center', 'box_size',
                'pose_coordinates')


def _logger():
    from biomolexplorer.diagnostics import get_logger
    return get_logger('gnina_docking')


def perform_docking_gnina(base_input_path: str, target: str, base_output_path: str,
                          base_selected_mols: str, mol_filename: str, pdb_code=None,
                          pH: float = 7.4, sizeof_box: list = [24, 24, 24], exhaustiveness: int = 20,
                          num_modes: int = 10, preparation_options=None, receptor_prepared: bool = True,
                          gnina_path: str = None, ranking_metric: str = 'CNNaffinity',
                          cnn_scoring: str = 'rescore', cnn_model: str = '', scoring: str = '',
                          use_gpu: bool = False, gpu_device: int = 0, cpu_count: int = 0,
                          seed: int = None, timeout: float = 3600.0):
    from biomolexplorer import gnina_tools
    from biomolexplorer.diagnostics import event
    from biomolexplorer.docking_accounting import reconcile
    from biomolexplorer.docking_data import (attach_receptor_context, binding_center, prepare_ligands,
                                             read_compounds, write_csv)
    from biomolexplorer.gnina_docking_config import search_space, validate_parameters
    from biomolexplorer.gnina_engine import METRICS, OPTIONAL, SORT_ORDERS, dock_pose
    from biomolexplorer.preparation_failures import CURRENT_REPORT, PreparationFailures
    from biomolexplorer.progress import report_progress
    validate_parameters({'ranking_metric': ranking_metric, 'cnn_scoring': cnn_scoring, 'cnn_model': cnn_model,
                         'scoring': scoring, 'use_gpu': use_gpu, 'gpu_device': gpu_device,
                         'cpu_count': cpu_count, 'seed': seed, 'timeout': timeout,
                         'exhaustiveness': exhaustiveness, 'num_modes': num_modes,
                         'sizeof_box': sizeof_box, 'gnina_path': gnina_path})
    logger = _logger()
    executable = gnina_tools.gnina_executable(gnina_path)
    if executable is None:
        # Refused before any directory is created: a block that cannot run must
        # not leave behind a result folder that looks like a finished campaign.
        raise ValueError('GNINA não foi encontrado nesta instalação. Informe o executável em "Instalação do GNINA", '
                         'defina BIOMOL_GNINA_PATH ou instale o motor antes de executar o docking com GNINA. '
                         'Os demais motores não dependem dele.')
    version = gnina_tools.gnina_version(executable)
    direction = METRICS[ranking_metric]['direction']
    hardware = 'gpu' if use_gpu else 'cpu'
    # What the engine was told about threads, and whether this combination pins
    # its search.  An empty thread count means the flag was left off and GNINA
    # used every core it found, which does not pin it either.
    threads = int(cpu_count) if cpu_count else ''
    repeatable = bool(seed is not None and not use_gpu and threads == 1)
    output = Path(base_output_path)
    output.mkdir(parents=True, exist_ok=True)
    base_input_path = _receptor_bundle(base_input_path, target, output, pdb_code, pH,
                                       preparation_options, receptor_prepared)
    data = Path(base_input_path)/target.replace(' ', '')
    records = _records(pdb_code, data)
    dataset = Path(base_selected_mols)/(mol_filename+'.csv')
    failures = CURRENT_REPORT.get() or PreparationFailures()
    token = CURRENT_REPORT.set(failures)
    try:
        # The same prepared conformer Vina receives: the two engines must start
        # from one molecule, or their consensus compares two preparations.
        ligands = prepare_ligands(dataset, output/'Molecules', 'pdbqt', ph=pH,
                                  preparation_options=preparation_options or {})
    finally:
        CURRENT_REPORT.reset(token)
    if not ligands:
        write_csv(output/'docking_results.csv', [],
                  ['molecule_chembl_id', 'canonical_smiles', 'receptor_id', 'engine', 'score', 'conformer_file'])
        reconcile(ENGINE, dataset, records, [], output, failures.records if failures else ())
        failures.write(output)
        return dict(skipped_reason='Nenhum composto pôde ser preparado para docking. '
                                   'Consulte a lista de falhas na preparação.')
    compounds = {row['molecule_chembl_id']: row for row in read_compounds(
        output/'Molecules'/'compounds.csv' if (output/'Molecules'/'compounds.csv').is_file() else dataset)}
    event(logger, 'gnina_docking.started',
          f'GNINA docking started for {len(ligands)} compounds and {len(records)} receptors',
          compounds=len(ligands), receptors=len(records), method=METHOD, metric=ranking_metric,
          cnn_scoring=cnn_scoring, hardware=hardware, version=version or 'unknown')
    jobs = []
    for record in records:
        receptor_id = f'{record[0]}_{record[3]}'
        receptor = data/'Prepared'/(receptor_id+'.dockprep.pdbqt')
        center, size = search_space(binding_center(data/'Prepared', record), sizeof_box)
        folder = output/target.replace(' ', '')/receptor_id/FOLDER
        folder.mkdir(parents=True, exist_ok=True)
        for ligand in ligands:
            code = Path(ligand).name.removesuffix('.lig.pdbqt')
            jobs.append({'record': record, 'receptor_id': receptor_id, 'receptor': receptor,
                         'ligand': Path(ligand), 'code': code, 'center': center, 'size': size,
                         'out': folder/(code+'.lig.sdf')})
    options = dict(exhaustiveness=int(exhaustiveness), num_modes=int(num_modes),
                   seed=seed, cnn_scoring=cnn_scoring, cnn_model=cnn_model or '', scoring=scoring or '',
                   sort_order=SORT_ORDERS[ranking_metric], use_gpu=bool(use_gpu),
                   device=int(gpu_device or 0), cpu_count=int(cpu_count or 0))
    report_progress(key='gnina.docking', completed=0, total=len(jobs))

    def run(job):
        try:
            poses = dock_pose(executable, job['receptor'], job['ligand'], job['out'],
                              center=job['center'], size=job['size'], timeout=timeout, **options)
            return job, poses, ''
        except Exception as error:                      # noqa: BLE001 - one compound must not stop the batch
            logger.warning('GNINA docking failed for %s', job['code'], exc_info=True)
            return job, [], str(error)[:400]

    rows = []; failed = []; completed = 0
    with ThreadPoolExecutor(max_workers=_pool_size(len(jobs), cpu_count, use_gpu)) as pool:
        for job, poses, failure in pool.map(run, jobs):
            completed += 1
            if completed % 5 == 0 or completed == len(jobs):
                report_progress(key='gnina.docking', completed=completed, total=len(jobs))
            ranked = [(index, pose) for index, pose in enumerate(poses, 1) if ranking_metric in pose]
            if not ranked:
                # Spelled the way the shared accounting reads an engine failure,
                # so the unprocessed-pairs table carries GNINA's own message
                # instead of reporting the pair as unaccounted for.
                failed.append({'compound_identifier': job['code'],
                               'configuration': f'{job["receptor_id"]}_{job["code"]}',
                               'error': failure or 'O GNINA não produziu uma pose com a métrica escolhida.'})
                continue
            index, best = min(ranked, key=lambda item: _oriented(item[1][ranking_metric], direction))
            compound = compounds.get(job['code'], {})
            row = {'molecule_chembl_id': job['code'],
                   'canonical_smiles': compound.get('canonical_smiles', ''),
                   'receptor_id': job['receptor_id'], 'engine': ENGINE,
                   'score': best[ranking_metric],
                   'conformer_file': job['out'].resolve().relative_to(output.resolve()).as_posix()}
            for name in tuple(METRICS)+OPTIONAL:
                if name in best:
                    row[name] = best[name]
            row.update(ranking_metric=ranking_metric, ranking_direction=direction,
                       conformer_index=index, poses_generated=len(poses), method=METHOD,
                       gnina_version=version, cnn_scoring=cnn_scoring, cnn_model=cnn_model or '',
                       empirical_scoring=scoring or '', hardware=hardware,
                       seed='' if seed is None else int(seed),
                       cpu_threads=threads, gpu_device=int(gpu_device or 0) if use_gpu else '',
                       repeatable=repeatable,
                       exhaustiveness=int(exhaustiveness), num_modes=int(num_modes),
                       box_center=' '.join(f'{value:g}' for value in job['center']),
                       box_size=' '.join(f'{value:g}' for value in job['size']),
                       # The coordinates of a docked pose are this engine's own;
                       # the rescoring block writes 'original' in the same column.
                       pose_coordinates='docked')
            rows.append(row)
    if rows:
        attach_receptor_context(rows, records, data/'Prepared', output, ENGINE)
    fields = ['molecule_chembl_id', 'canonical_smiles', 'receptor_id', 'engine', 'score', 'conformer_file']
    fields += [name for name in list(EXTRA_FIELDS)+['receptor_file', 'reference_file']
               if any(name in row for row in rows)]
    rows.sort(key=lambda row: (_oriented(row['score'], direction), row['receptor_id'], row['molecule_chembl_id']))
    write_csv(output/'docking_results.csv', rows, fields)
    reconcile(ENGINE, dataset, records, rows, output, failures.records if failures else (), failed)
    failures.write(output)
    summary = {'target': target, 'method': METHOD, 'engine': ENGINE,
               'compounds': len(ligands), 'receptors': len(records),
               'docked_poses': len(rows), 'failed': len(failed),
               'conformational_search': True, 'pose_coordinates': 'docked',
               'gnina_version': version, 'gnina_source': gnina_tools.gnina_source(gnina_path),
               'cnn_scoring': cnn_scoring, 'cnn_model': cnn_model or '', 'empirical_scoring': scoring or '',
               'ranking_metric': ranking_metric, 'ranking_direction': direction,
               'metrics': {name: {'direction': declared['direction'], 'description': declared['description']}
                           for name, declared in METRICS.items()},
               'hardware': hardware, 'gpu_device': int(gpu_device or 0) if use_gpu else None,
               'seed': None if seed is None else int(seed),
               'cpu_threads': threads if threads != '' else None, 'repeatable': repeatable,
               'exhaustiveness': int(exhaustiveness), 'num_modes': int(num_modes),
               'box_size': [float(value) for value in (sizeof_box or [24, 24, 24])]}
    (output/SUMMARY).write_text(json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True),
                                encoding='utf-8')
    event(logger, 'gnina_docking.completed',
          f'GNINA docking completed: {len(rows)} poses from {len(jobs)} runs',
          docked_poses=len(rows), failed=len(failed), ranking_metric=ranking_metric, hardware=hardware)
    report_progress(key='gnina.docking.done', completed=len(jobs), total=len(jobs))
    if not rows:
        return dict(skipped_reason='Nenhum composto produziu pose utilizável no GNINA. '
                                   'Consulte a lista de compostos não utilizados.',
                    docking_failures=len(failed))
    return dict(gnina_completed=len(rows), docking_failures=len(failed),
                gnina_failures=len(failed), gnina_attempts=len(jobs))


def _receptor_bundle(base_input_path, target, output, pdb_code, ph, options, prepared):
    """Reuse the shared receptor preparation, declaring GNINA as the consumer."""
    from wrappers.docking import prepare_docking_receptor
    return prepare_docking_receptor(base_input_path, target, output, pdb_code, ph, options, prepared,
                                    engine=ENGINE)


def _records(pdb_code, data):
    """The receptor records this run docks against, from the parameter or the bundle."""
    if pdb_code is None:
        import pandas as pd
        return pd.read_csv(data/'pdb_codes.csv')[['PDB_CODE', 'LIGAND', 'RESNUM', 'CHAIN']].values.tolist()
    if isinstance(pdb_code[0], (list, tuple)):
        return list(pdb_code)
    return [list(pdb_code)]


def _oriented(value, direction):
    """Map a metric onto a scale where smaller is better, whatever it measures."""
    from biomolexplorer.consensus_model import ASCENDING
    return float(value) if direction == ASCENDING else -float(value)


def _pool_size(jobs, cpu_count, use_gpu):
    """How many engines to run at once.

    With the GPU enabled the answer is one: the device is the scarce resource,
    and several processes sharing it finish later than the same runs in turn,
    when they do not exhaust its memory first.
    """
    if use_gpu:
        return 1
    workers = worker_count()
    if cpu_count:
        workers = max(1, workers//int(cpu_count))
    return max(1, min(workers, jobs or 1))
