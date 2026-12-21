"""Run GNINA and read its metrics, without deciding what they are worth.

GNINA reports three numbers per pose, and they do not point the same way: a CNN
score and a CNN affinity are better when larger, an empirical affinity when
smaller. The direction is declared here, once, so that no caller has to
remember which is which.

They also come from one engine and one forward pass. Treating all three as
independent evidence would let a single model speak three times in a consensus
that averages its sources; `CORRELATED` says so, and `metric_sources` refuses
to hand over more than one unless the caller says plainly that it means to.

The literal labels below were read from GNINA's own source (gninasrc/main/main.cpp
for the standard output, gninasrc/lib/result_info.cpp for the pose files), not
from its documentation, which does not describe them.
"""
import math
import re
import tempfile
from pathlib import Path

from .consensus_model import ASCENDING, DESCENDING

# The metric name, the direction that makes a better pose rank first, and the
# label GNINA writes it under in a pose file.
METRICS = {
    'CNNscore': {'direction': DESCENDING, 'tag': 'CNNscore',
                 'description': 'Qualidade da pose prevista pela rede convolucional.'},
    'CNNaffinity': {'direction': DESCENDING, 'tag': 'CNNaffinity',
                    'description': 'Afinidade de ligação prevista pela rede convolucional.'},
    'minimizedAffinity': {'direction': ASCENDING, 'tag': 'minimizedAffinity',
                          'description': 'Escore empírico de docking, em kcal/mol.'},
}

# Every metric of this engine comes from the same model evaluated once, so they
# are correlated by construction. The number is not a measured correlation: it
# is the statement that one engine is one source of evidence.
CORRELATED = tuple(METRICS)

# What GNINA prints under --score_only. The empirical affinity is spelled
# "Affinity:" on the standard output and "minimizedAffinity" in a pose file:
# the same quantity under two names, which is why the name is normalized here
# and never taken from whichever spelling happened to be read.
SCORE_LABELS = {'minimizedAffinity': 'Affinity', 'CNNscore': 'CNNscore', 'CNNaffinity': 'CNNaffinity',
                'CNNvariance': 'CNNvariance', 'intramolecular_energy': 'Intramolecular energy'}
# Printed only when it is positive, so its absence is not a malformed output.
OPTIONAL = ('CNNvariance', 'intramolecular_energy')

# GNINA's own flags, by what they are for here.
SCORE_ONLY = '--score_only'
WITHOUT_GPU = '--no_gpu'
CPU_COUNT = '--cpu'
CNN_SCORING = '--cnn_scoring'
CNN_MODEL = '--cnn'
# What --cnn_scoring accepts. 'rescore' is GNINA's default and the only value
# that scores a pose without moving it, which is what rescoring must do.
CNN_SCORING_VALUES = ('none', 'rescore', 'refinement', 'metrorescore', 'metrorefine', 'all')

# The search space and the run, for docking. GNINA takes the box the way Vina
# does, which is why a campaign can hand both engines the same centre and the
# same dimensions and mean the same region of the receptor.
CENTER = ('--center_x', '--center_y', '--center_z')
SIZE = ('--size_x', '--size_y', '--size_z')
OUT = '--out'
EXHAUSTIVENESS = '--exhaustiveness'
NUM_MODES = '--num_modes'
SEED = '--seed'
SCORING = '--scoring'
DEVICE = '--device'
POSE_SORT_ORDER = '--pose_sort_order'
# The empirical scoring functions GNINA can use underneath the CNN. 'vina' is
# its default and the one the campaign's other engine already uses.
SCORING_FUNCTIONS = ('vina', 'vinardo', 'ad4_scoring', 'dkoes_scoring', 'dkoes_fast', 'dkoes_scoring_old')
# How a metric of this module is spelled to --pose_sort_order. GNINA calls the
# empirical affinity 'Energy' there and 'minimizedAffinity' in the pose file;
# asking the engine to sort by the metric the block ranks by is what keeps the
# published pose order and the published table from disagreeing.
SORT_ORDERS = {'CNNscore': 'CNNscore', 'CNNaffinity': 'CNNaffinity', 'minimizedAffinity': 'Energy'}


def dock_command(executable, receptor, ligand, out, *, center, size, exhaustiveness=8, num_modes=9,
                 seed=None, cnn_scoring='rescore', cnn_model='', scoring='', sort_order='',
                 use_gpu=False, device=0, cpu_count=0):
    """The command that docks one ligand into a declared box.

    Everything the run depends on is passed explicitly, including the box: GNINA
    would happily derive one from a reference ligand with `--autobox_ligand`, but
    then two engines given "the same site" could search two different volumes.
    The centre comes from the same `centers.csv` the other engines read.
    """
    if cnn_scoring not in CNN_SCORING_VALUES:
        raise ValueError('GNINA: estratégia de escore desconhecida: '+str(cnn_scoring))
    if scoring and scoring not in SCORING_FUNCTIONS:
        raise ValueError('GNINA: função de escore empírico desconhecida: '+str(scoring))
    if sort_order and sort_order not in SORT_ORDERS.values():
        raise ValueError('GNINA: ordem de poses desconhecida: '+str(sort_order))
    if len(center) != 3 or len(size) != 3:
        raise ValueError('GNINA: o espaço de busca precisa de três coordenadas e três dimensões.')
    if not all(math.isfinite(float(value)) for value in tuple(center)+tuple(size)):
        raise ValueError('GNINA: espaço de busca com valores inválidos.')
    if not all(float(value) > 0 for value in size):
        raise ValueError('GNINA: as dimensões do espaço de busca precisam ser positivas.')
    command = [str(executable), '--receptor', str(receptor), '--ligand', str(ligand), OUT, str(out),
               CNN_SCORING, cnn_scoring]
    for flag, value in zip(CENTER, center):
        command += [flag, repr(float(value))]
    for flag, value in zip(SIZE, size):
        command += [flag, repr(float(value))]
    command += [EXHAUSTIVENESS, str(int(exhaustiveness)), NUM_MODES, str(int(num_modes))]
    if seed is not None:
        # A declared seed is what makes one campaign's docking repeatable; its
        # absence is GNINA's own non-deterministic default, never a zero.
        command += [SEED, str(int(seed))]
    if cnn_model:
        command += [CNN_MODEL, str(cnn_model)]
    if scoring:
        command += [SCORING, scoring]
    if sort_order:
        command += [POSE_SORT_ORDER, sort_order]
    if use_gpu:
        # GPU is opt-in: the absence of one is a valid machine, so the flag that
        # names a device is only written when the campaign asked for it.
        command += [DEVICE, str(int(device))]
    else:
        command.append(WITHOUT_GPU)
    if cpu_count:
        command += [CPU_COUNT, str(int(cpu_count))]
    return command


def dock_pose(executable, receptor, ligand, out, *, timeout=3600, cwd=None, **options):
    """Dock one ligand and return the metrics of every pose GNINA wrote.

    The poses are read from the output file rather than from the standard
    output: docking writes one record per binding mode, each with its own
    metrics, and only the file keeps them attached to their coordinates.
    """
    from pathlib import Path as _Path
    run_capturing(dock_command(executable, receptor, ligand, out, **options), cwd=cwd, timeout=timeout)
    if not _Path(out).is_file() or not _Path(out).stat().st_size:
        raise ValueError('GNINA: o docking não escreveu poses em '+str(out))
    return pose_metrics(out)


def score_command(executable, receptor, ligand, *, cnn_model='', cnn_scoring='rescore',
                  use_gpu=False, cpu_count=0):
    """The command that scores a pose exactly where it already is.

    `--score_only` evaluates the ligand as given, with no further conformational
    search, which is the whole point of rescoring: the pose belongs to the engine
    that produced it and must reach the CNN unchanged.
    """
    if cnn_scoring not in CNN_SCORING_VALUES:
        raise ValueError('GNINA: estratégia de escore desconhecida: '+str(cnn_scoring))
    command = [str(executable), '--receptor', str(receptor), '--ligand', str(ligand), SCORE_ONLY,
               CNN_SCORING, cnn_scoring]
    if cnn_model:
        command += [CNN_MODEL, str(cnn_model)]
    if not use_gpu:
        # Scoring must run where there is no GPU, so the absence of one is a
        # configuration and not a failure.
        command.append(WITHOUT_GPU)
    if cpu_count:
        command += [CPU_COUNT, str(int(cpu_count))]
    return command


#: What Vina writes around each pose of a multi-pose file, and what GNINA's
#: PDBQT parser refuses: it reads one conformation per file and stops at the
#: tag that closes a model.
MODEL_OPEN = 'MODEL'
MODEL_CLOSE = 'ENDMDL'


def model_count(text):
    """How many conformations a published pose file holds."""
    return sum(1 for line in text.splitlines() if line.strip().split(' ')[0] == MODEL_OPEN)


def extract_model(text, index=1):
    """One conformation, with the MODEL wrapper removed and the atoms untouched.

    Vina publishes every pose of a compound in one PDBQT, wrapped in
    MODEL/ENDMDL. GNINA reads one conformation per file and rejects those tags
    with "Unknown or inappropriate tag", so a published Vina pose cannot be
    handed to it as it stands -- which is what rescoring a real campaign found,
    and what no stand-in engine could find, because a stand-in never parses.

    The ATOM lines are copied verbatim: rescoring promises the pose is scored
    where it already is, so nothing here may move a coordinate. REMARK lines
    are kept, since GNINA accepts them and they carry the score Vina gave.
    """
    wanted, current, lines, seen = int(index), 0, [], False
    for line in text.splitlines():
        tag = line.strip().split(' ')[0]
        if tag == MODEL_OPEN:
            current += 1
            seen = seen or current == wanted
            continue
        if tag == MODEL_CLOSE:
            if current == wanted:
                break
            continue
        if current == wanted:
            lines.append(line)
    if not seen:
        raise ValueError('GNINA: a pose %d não existe no arquivo, que tem %d.'
                         % (wanted, model_count(text)))
    return '\n'.join(lines)+'\n'


#: What separates one molecule from the next in an SD file. GNINA's own docked
#: poses are published this way, several records to a file.
RECORD_END = '$$$$'


def record_count(text):
    """How many molecules an SD file holds."""
    return sum(1 for line in text.splitlines() if line.strip() == RECORD_END)


def extract_record(text, index=1):
    """One record of an SD file, copied verbatim.

    A multi-record SD file is not refused by GNINA the way a wrapped PDBQT is:
    the engine reads every record and prints a block of metrics for each. That
    is the quieter failure of the two, because nothing errors -- the caller
    parses the first block and reports it as the pose it asked about, with no
    column saying which of five it read. Here the file is cut down to the one
    record the caller named, so there is one answer to parse.
    """
    wanted, current, lines, taken = int(index), 1, [], False
    for line in text.splitlines():
        if current == wanted:
            lines.append(line); taken = True
        if line.strip() == RECORD_END:
            if current == wanted:
                break
            current += 1
    if not taken:
        raise ValueError('GNINA: a pose %d não existe no arquivo, que tem %d.'
                         % (wanted, record_count(text)))
    return '\n'.join(lines)+'\n'


def readable_ligand(ligand, conformer_index=1, directory=None):
    """The ligand path to hand GNINA, cut down to one pose when needed.

    GNINA answers about every pose a ligand file holds, and the two formats a
    campaign publishes hold several: Vina's PDBQT wraps them in MODEL/ENDMDL,
    which the parser refuses outright, and an SD file simply lists them, which
    the parser accepts and answers five times over. Either way the caller asked
    about one pose, so one pose is what the engine is given.

    A file that already holds a single pose is handed over by path, untouched;
    nothing here rewrites a coordinate, in any branch.
    """
    path, where = Path(ligand), None
    suffix = path.suffix.lower()
    if suffix == '.pdbqt':
        text = path.read_text()
        if model_count(text) >= 1:
            where, content = '.model%d.pdbqt', extract_model(text, conformer_index)
    elif suffix in ('.sdf', '.sd'):
        text = path.read_text()
        if record_count(text) > 1:
            where, content = '.record%d'+suffix, extract_record(text, conformer_index)
    if where is None:
        return path
    target = Path(directory or path.parent)/(path.stem+where % int(conformer_index))
    target.write_text(content)
    return target


def answered_poses(text):
    """How many poses the engine answered about, counted from its own output.

    Under ``--score_only`` GNINA prints one ``Affinity:`` line per pose it was
    given, so this counts what the engine did rather than what the caller
    believes it sent.
    """
    label = SCORE_LABELS['minimizedAffinity']+':'
    return sum(1 for line in text.splitlines() if line.strip().startswith(label))


def score_pose(executable, receptor, ligand, *, timeout=600, cwd=None, conformer_index=1, **options):
    """Score one pose and return its metrics, or raise the project's tool error.

    GNINA answers on its standard output, so the engine is run once and read,
    the way every other tool whose answer is a stream is run here. What a
    failure becomes is not improvised: a missing executable, a timeout and a
    non-zero exit raise the same `ScientificToolError` codes the shared runner
    raises, and the same diagnostics are recorded, so a GNINA failure reads in
    the log exactly like a Vina or DOCK6 one.

    `conformer_index` names which conformation of a published pose file is the
    one the row cites. Vina's tables cite the first, which is the one whose
    score they publish.
    """
    with tempfile.TemporaryDirectory() as staging:
        readable = readable_ligand(ligand, conformer_index, staging)
        answer = run_capturing(score_command(executable, receptor, readable, **options),
                               cwd=cwd, timeout=timeout)
        answered = answered_poses(answer)
        if answered > 1:
            # The answer is not ambiguous to the engine -- it is one block per
            # pose, in order -- but it is ambiguous to a caller that asked about
            # one pose and has one row to fill. Reading the first block and
            # saying nothing is how a number about another pose gets published
            # under this one's name, so this refuses instead of guessing.
            raise ValueError('GNINA: a saída descreve %d poses e esta pergunta era sobre uma. '
                             'O arquivo %s não foi reduzido a uma pose.' % (answered, Path(ligand).name))
        return score_metrics(answer)


def run_capturing(command, *, cwd=None, timeout=600):
    """Run GNINA once and return its standard output, reporting like the others."""
    import logging
    import subprocess
    import time
    from uuid import uuid4
    from .diagnostics import diagnose_exception, event, get_logger, log_context, redact
    from .paths import resolve_path
    from .processes import ScientificToolError
    arguments = [str(part) for part in command]
    logger = get_logger('scientific_tools')
    working_dir = str(resolve_path(cwd or '.'))
    with log_context(command_id=uuid4().hex[:12]):
        started = time.monotonic()
        event(logger, 'tool.started', 'Scientific command started', tool='gnina',
              executable=arguments[0], cwd=working_dir)
        try:
            result = subprocess.run(arguments, cwd=resolve_path(cwd) if cwd else None,
                                    capture_output=True, text=True, check=False, timeout=timeout)
        except (FileNotFoundError, subprocess.TimeoutExpired, OSError) as exc:
            elapsed = round((time.monotonic()-started)*1000)
            if isinstance(exc, FileNotFoundError):
                error = ScientificToolError('Ferramenta científica não encontrada: gnina. '
                                            'Configure a instalação antes de executar.',
                    'TOOL_NOT_FOUND', 'Install the executable and verify PATH in the scientific worker environment.')
            elif isinstance(exc, subprocess.TimeoutExpired):
                exc.error_code = 'TOOL_TIMEOUT'
                exc.action = 'Review the last tool output, input size and command timeout before retrying.'
                error = exc
            else:
                error = ScientificToolError(f'Não foi possível iniciar a ferramenta gnina: {exc}',
                    'TOOL_START_FAILED', 'Verify executable permissions and the working directory.')
            logger.error(str(error), extra={'event': 'tool.failed', 'tool': 'gnina',
                         'executable': arguments[0], 'cwd': working_dir, 'duration_ms': elapsed,
                         **diagnose_exception(error)})
            raise error if error is not exc else exc
        elapsed = round((time.monotonic()-started)*1000)
        for channel, output in (('stdout', result.stdout or ''), ('stderr', result.stderr or '')):
            if output.strip():
                event(logger, 'tool.output', f'gnina {channel}:\n{redact(output.rstrip())}',
                      tool='gnina', channel=channel)
        if result.returncode != 0:
            details = '\n'.join((result.stdout or '', result.stderr or '')).strip()
            error = ScientificToolError(f'Falha na ferramenta gnina (código {result.returncode}): {details[-2000:]}',
                'TOOL_EXIT_FAILED',
                'Inspect tool.output for the original cause, then verify input files and the generated configuration.')
            event(logger, 'tool.failed', str(error), level=logging.ERROR, tool='gnina',
                  executable=arguments[0], cwd=working_dir, returncode=result.returncode,
                  duration_ms=elapsed, **diagnose_exception(error))
            raise error
        event(logger, 'tool.succeeded', 'Scientific command completed', tool='gnina',
              executable=arguments[0], cwd=working_dir, returncode=result.returncode, duration_ms=elapsed)
        return result.stdout or ''


def score_metrics(text):
    """The metrics on GNINA's standard output, by their normalized names.

    An output that names no metric at all is not an empty result, it is an
    output that was not GNINA's: the caller is told so rather than handed an
    empty dictionary that reads like a molecule nothing could be said about.
    """
    found = {}
    for name, label in SCORE_LABELS.items():
        # nan and inf are matched on purpose: read as absent they would be
        # reported as a metric GNINA never wrote, when in truth it wrote one
        # that cannot be ranked. The difference matters to whoever reads it.
        match = re.search(re.escape(label)+r':\s*(-?(?:\d+(?:\.\d+)?(?:[eE][-+]?\d+)?|nan|inf(?:inity)?))',
                          text or '', re.I)
        if match is None:
            continue
        value = float(match[1])
        if not math.isfinite(value):
            raise ValueError('GNINA: valor não finito para '+name)
        found[name] = value
    missing = [name for name in METRICS if name not in found]
    if len(missing) == len(METRICS):
        raise ValueError('GNINA: a saída não contém nenhuma métrica conhecida.')
    if missing:
        raise ValueError('GNINA: a saída não contém '+', '.join(missing))
    return found


def pose_metrics(source):
    """One dictionary per pose, in file order, for an SDF or a PDBQT.

    A metric GNINA did not write is absent rather than zero: zero is a value a
    CNN score can legitimately take, and a missing number must never be read as
    a confident bad one.
    """
    text = Path(source).read_text(errors='replace') if _is_path(source) else source
    records = _sdf_records(text) if '$$$$' in text or '> <' in text else _model_records(text)
    poses = []
    for record in records:
        pose = {}
        for name, declared in METRICS.items():
            value = record.get(declared['tag'])
            if value is None:
                continue
            try:
                number = float(value)
            except ValueError:
                raise ValueError('GNINA: valor ilegível para '+name+': '+repr(value)) from None
            if not math.isfinite(number):
                raise ValueError('GNINA: valor não finito para '+name)
            pose[name] = number
        poses.append(pose)
    return poses


def _is_path(source):
    if isinstance(source, Path):
        return True
    return isinstance(source, str) and '\n' not in source and len(source) < 4096 and Path(source).is_file()


def _sdf_records(text):
    """Data fields of each SDF record: `> <TAG>` then the value on the next line."""
    records = []
    for block in text.split('$$$$'):
        if not block.strip():
            continue
        fields = {}
        lines = block.splitlines()
        for index, line in enumerate(lines):
            match = re.match(r'>\s*<([^>]+)>', line.strip())
            if match and index+1 < len(lines):
                fields[match[1].strip()] = lines[index+1].strip()
        records.append(fields)
    return records


def _model_records(text):
    """REMARK lines of each PDBQT model, between MODEL and ENDMDL."""
    records = []
    fields = None
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith('MODEL'):
            fields = {}
        elif stripped.startswith('ENDMDL'):
            if fields is not None:
                records.append(fields)
            fields = None
        elif stripped.startswith('REMARK') and fields is not None:
            parts = stripped.split()
            if len(parts) >= 3:
                fields[parts[1]] = parts[2]
    if fields:
        records.append(fields)
    return records


def metric_sources(names, *, allow_correlated=False):
    """The ranking sources these metrics may become, refusing a silent crowd.

    Asking for two metrics of one engine is a scientific choice, not a default:
    averaged as if independent they would let one model outvote the engines
    beside it. The caller may still ask, and then has said so in writing.
    """
    chosen = [name for name in METRICS if name in set(names)]
    unknown = sorted(set(names)-set(METRICS))
    if unknown:
        raise ValueError('GNINA: métrica desconhecida: '+', '.join(unknown))
    if not chosen:
        raise ValueError('GNINA: nenhuma métrica selecionada.')
    if len(chosen) > 1 and not allow_correlated:
        raise ValueError('GNINA: as métricas deste motor são correlacionadas; '
                         'escolha uma ou declare a combinação explicitamente.')
    return [{'name': 'gnina_'+name if len(chosen) > 1 else 'gnina', 'metric': name,
             'direction': METRICS[name]['direction']} for name in chosen]
