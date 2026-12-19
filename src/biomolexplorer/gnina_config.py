"""Parameter contract of the GNINA rescoring block, shared by UI, CLI and runner.

Mode A scores poses other engines produced, exactly where they already are.
Two decisions are enforced here rather than left to whoever fills the form:

The strategy may not be one that moves the pose.  GNINA will happily refine a
conformation while it scores it, and the result is still called a score; but a
refined pose is no longer the pose Vina or DOCK6 published, and the comparison
the block exists to make would be between a measured pose and an improved one.
Only the strategies that leave the coordinates alone are accepted.

The ranking metric is one, and it is named.  The run records all three metrics
because one execution produces all three, but a block publishes a single
ranking, and which number it ranks by has to be a stated choice: the empirical
affinity and the CNN affinity disagree about poses often enough that leaving
the answer implicit would make two campaigns incomparable.
"""
import math
import re

from .gnina_engine import METRICS

# What ``--cnn_scoring`` may be here. GNINA offers refinement and the Metropolis
# variants too; each of them optimizes the conformation, which Mode A must not
# do. They stay available in ``gnina_engine`` for the docking fraction, where
# moving the ligand is the point. ``none`` is left out for a different reason:
# without the network the run reports only the empirical affinity, which is the
# number Vina already published, so the block would cost an execution per pose
# to say what the campaign knew.
RESCORING_STRATEGIES = ('rescore',)
RANKING_METRICS = tuple(METRICS)
NUMERIC = {'timeout': (1.0, 86400.0)}
INTEGER = {'cpu_count': (0, 1024)}
IDENTIFIER = re.compile(r'^[A-Za-z0-9_.+:-]{1,200}$')
PAIR = re.compile(r'^[A-Za-z0-9_.+-]{1,100}:[A-Za-z0-9_.+-]{1,100}$')
MAX_SELECTED = 5000
MAX_POSE_INPUTS = 20000
LABELS = {
    'gnina_path': 'Instalação do GNINA',
    'ranking_metric': 'Métrica que ordena o ranqueamento',
    'cnn_scoring': 'Estratégia de escore da rede convolucional',
    'cnn_model': 'Modelo da rede convolucional',
    'cpu_count': 'Núcleos de CPU por pose (0 = decisão do GNINA)',
    'timeout': 'Tempo máximo por pose (s)',
}
HELP = {
    'gnina_path': 'Executável do GNINA ou a pasta que o contém. Em branco, a plataforma procura no PATH, '
                  'na variável BIOMOL_GNINA_PATH e nas pastas de compilação usuais.',
    'ranking_metric': 'Todas as métricas do GNINA ficam gravadas por linha; esta é a que ordena a tabela '
                      'publicada. CNNaffinity e minimizedAffinity discordam com frequência, então a escolha '
                      'precisa ficar registrada.',
    'cnn_scoring': 'Apenas estratégias que não alteram a conformação. Reavaliar (rescore) aplica a rede sobre '
                   'a pose como ela está, que é o que o Modo A faz; refinamento e as variantes Metropolis '
                   'otimizam a pose e pertencem ao docking com GNINA.',
    'cnn_model': 'Em branco, o conjunto padrão do GNINA. Um modelo nomeado fica registrado no relatório, '
                 'porque muda o que as métricas significam.',
    'cpu_count': 'Reavaliação roda em CPU. Zero deixa o GNINA decidir quantos núcleos usar por pose.',
    'timeout': 'Uma pose que exceder este tempo é registrada como falha e não interrompe o lote.',
}


def _identifiers(value, field):
    if value is None:
        return
    if not isinstance(value, list) or len(value) > MAX_SELECTED:
        raise ValueError('Selecione até '+str(MAX_SELECTED)+' identificadores em '+field+'.')
    for item in value:
        if not isinstance(item, str) or not IDENTIFIER.fullmatch(item):
            raise ValueError('Identificador inválido em '+field+'.')


def _pairs(value, field):
    if value is None:
        return
    if not isinstance(value, list) or len(value) > MAX_SELECTED:
        raise ValueError('Selecione até '+str(MAX_SELECTED)+' complexos em '+field+'.')
    for item in value:
        if not isinstance(item, str) or not PAIR.fullmatch(item):
            raise ValueError('Complexo inválido em '+field+'.')


def validate_parameters(parameters):
    if parameters.get('ranking_metric') is not None and parameters['ranking_metric'] not in RANKING_METRICS:
        raise ValueError('Escolha uma métrica de ranqueamento do GNINA: '+', '.join(RANKING_METRICS)+'.')
    if parameters.get('cnn_scoring') is not None and parameters['cnn_scoring'] not in RESCORING_STRATEGIES:
        # Named apart from the unknown-value error: a refinement strategy is a
        # real GNINA option, refused here for what it does, and the person who
        # chose it deserves to read why instead of "invalid value".
        raise ValueError('A reavaliação preserva as coordenadas da pose, então só aceita a estratégia '
                         +', '.join(RESCORING_STRATEGIES)+'. As demais otimizam a conformação e pertencem '
                         'ao docking com GNINA.')
    if parameters.get('cnn_model') is not None and not isinstance(parameters['cnn_model'], str):
        raise ValueError(LABELS['cnn_model']+' deve ser um texto.')
    if parameters.get('gnina_path') is not None and not isinstance(parameters['gnina_path'], str):
        raise ValueError(LABELS['gnina_path']+' deve ser um caminho.')
    for field, (low, high) in NUMERIC.items():
        if parameters.get(field) is None:
            continue
        value = parameters[field]
        if type(value) not in (int, float) or not math.isfinite(value) or not low <= value <= high:
            raise ValueError(LABELS[field]+f' deve ser um número entre {low:g} e {high:g}.')
    for field, (low, high) in INTEGER.items():
        if parameters.get(field) is None:
            continue
        if type(parameters[field]) is not int or not low <= parameters[field] <= high:
            raise ValueError(LABELS[field]+f' deve ser um inteiro entre {low} e {high}.')
    _identifiers(parameters.get('selected_receptors'), 'alvos selecionados')
    _identifiers(parameters.get('selected_ligands'), 'ligantes selecionados')
    _pairs(parameters.get('excluded_pairs'), 'complexos removidos')
    poses = parameters.get('pose_inputs')
    if poses is None or poses == 'pending-input':
        return
    if not isinstance(poses, list) or len(poses) > MAX_POSE_INPUTS:
        raise ValueError('Selecione até '+str(MAX_POSE_INPUTS)+' poses para reavaliar em um bloco.')
    for entry in poses:
        if not isinstance(entry, dict) or not isinstance(entry.get('pose'), str) or not entry['pose']:
            raise ValueError('Cada pose a reavaliar precisa de um arquivo de origem.')
        # GNINA scores a complex: without the receptor there is nothing to score
        # the pose against, and a missing one must be refused before the engine
        # is started, not discovered as a tool failure per pose.
        if not isinstance(entry.get('receptor'), str) or not entry['receptor']:
            raise ValueError('Cada pose a reavaliar precisa do receptor preparado correspondente.')
        for key in ('pose_id', 'receptor_id', 'ligand_id', 'compound_id', 'engine'):
            if entry.get(key) is not None and not isinstance(entry[key], str):
                raise ValueError('Identificador inválido na reavaliação de poses.')
