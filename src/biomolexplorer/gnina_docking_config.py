"""Parameter contract of the GNINA docking block (Mode B), shared by UI and CLI.

Mode B searches: it generates conformations inside a declared box and ranks
them with the convolutional network.  That is the opposite of the rescoring
block, and the difference is visible in what this contract accepts.

Every strategy is allowed here.  ``refinement`` and the Metropolis variants
optimize the conformation while scoring it, which is exactly what docking is
for; ``none`` turns the network off and leaves GNINA's empirical function in
charge, which is a legitimate campaign -- Vinardo docking, say -- and not a
degenerate one.  The rescoring block refuses all of them for reasons that stop
at its own door.

The search space is declared, never derived.  GNINA can infer a box from a
reference ligand, but a campaign that gives Vina a centre and a size and GNINA
an inferred box has not given the two engines the same site, and the consensus
that follows would compare searches of different volumes.  The centre comes
from the same ``centers.csv`` the other engines read.

The GPU is optional in both directions.  A machine without one runs this block
on CPU, and a machine with one only uses it when the campaign says so, because
which device ran a calculation is part of what has to be reproducible.
"""
import math

from .gnina_engine import CNN_SCORING_VALUES, METRICS, SCORING_FUNCTIONS

# Mode B accepts every strategy GNINA offers, including the ones that move the
# ligand: moving it is the point. See the module docstring.
DOCKING_STRATEGIES = tuple(CNN_SCORING_VALUES)
RANKING_METRICS = tuple(METRICS)
# What the empirical part of the score may be. Named here so that an unknown
# value is refused before the engine is started.
EMPIRICAL_SCORING = ('',)+tuple(SCORING_FUNCTIONS)
NUMERIC = {'timeout': (1.0, 604800.0)}
INTEGER = {'cpu_count': (0, 1024), 'gpu_device': (0, 64), 'seed': (-2**31, 2**31-1),
           'exhaustiveness': (1, 1024), 'num_modes': (1, 1000)}
BOOLEAN = ('use_gpu',)
LABELS = {
    'gnina_path': 'Instalação do GNINA',
    'sizeof_box': 'Dimensões do espaço de busca (Å)',
    'exhaustiveness': 'Exaustividade da busca global',
    'num_modes': 'Número máximo de poses por composto',
    'ranking_metric': 'Métrica que ordena o ranqueamento',
    'cnn_scoring': 'Estratégia de escore da rede convolucional',
    'cnn_model': 'Modelo da rede convolucional',
    'scoring': 'Função de escore empírico',
    'use_gpu': 'Usar GPU quando houver',
    'gpu_device': 'Dispositivo de GPU',
    'cpu_count': 'Núcleos de CPU por composto (0 = decisão do GNINA)',
    'seed': 'Semente aleatória (em branco = não determinística)',
    'timeout': 'Tempo máximo por composto (s)',
}
HELP = {
    'gnina_path': 'Executável do GNINA ou a pasta que o contém. Em branco, a plataforma procura no PATH, '
                  'na variável BIOMOL_GNINA_PATH e nas pastas de compilação usuais.',
    'sizeof_box': 'Mesmo significado das dimensões do Vina. O centro vem do complexo preparado, para que os '
                  'motores procurem na mesma região do receptor.',
    'exhaustiveness': 'Proporcional ao tempo de execução. O padrão do GNINA é 8; a plataforma usa 20, como no Vina.',
    'num_modes': 'Quantas poses o GNINA pode devolver por composto. Todas ficam gravadas; a tabela publicada '
                 'cita a melhor pela métrica escolhida.',
    'ranking_metric': 'Todas as métricas ficam gravadas por pose; esta é a que ordena a tabela publicada e a '
                      'que o consenso lê na coluna score. CNNaffinity e minimizedAffinity discordam com '
                      'frequência, então a escolha precisa ficar registrada.',
    'cnn_scoring': 'Onde a rede entra no docking. Reavaliar aplica a rede só no ranqueamento final (mais rápido); '
                   'refinamento e as variantes Metropolis também otimizam as poses; nenhuma desliga a rede e '
                   'deixa o escore empírico decidir.',
    'cnn_model': 'Em branco, o conjunto padrão do GNINA. Um modelo nomeado fica registrado no resultado, '
                 'porque muda o que as métricas significam.',
    'scoring': 'Função empírica usada sob a rede. Em branco, a do próprio GNINA (vina).',
    'use_gpu': 'Opcional. Sem GPU, ou com esta opção desmarcada, o docking roda em CPU e o resultado registra isso.',
    'gpu_device': 'Qual GPU usar quando houver mais de uma. Só tem efeito com a GPU habilitada.',
    'cpu_count': 'Zero deixa o GNINA decidir quantos núcleos usar por composto.',
    'seed': 'Uma semente declarada torna o docking repetível. Em branco, o GNINA sorteia a sua e o resultado '
            'registra que não houve semente.',
    'timeout': 'Um composto que exceder este tempo é registrado como falha e não interrompe o lote.',
}


def ranks_by_absent_network(cnn_scoring, ranking_metric):
    """A CNN metric chosen for a campaign that switched the network off.

    One spelling of the rule, so the editor can name the combination while
    there is still something to change and `validate_parameters` can refuse it
    later, without the two drifting into disagreeing about what is allowed.
    """
    return bool(cnn_scoring == 'none' and ranking_metric and ranking_metric != 'minimizedAffinity')


def validate_parameters(parameters):
    if parameters.get('ranking_metric') is not None and parameters['ranking_metric'] not in RANKING_METRICS:
        raise ValueError('Escolha uma métrica de ranqueamento do GNINA: '+', '.join(RANKING_METRICS)+'.')
    if parameters.get('cnn_scoring') is not None and parameters['cnn_scoring'] not in DOCKING_STRATEGIES:
        raise ValueError('Estratégia de escore do GNINA desconhecida. Use uma destas: '
                         +', '.join(DOCKING_STRATEGIES)+'.')
    if parameters.get('scoring') is not None and parameters['scoring'] not in EMPIRICAL_SCORING:
        raise ValueError('Função de escore empírico desconhecida. Use uma destas: '
                         +', '.join(name for name in EMPIRICAL_SCORING if name)+'.')
    if ranks_by_absent_network(parameters.get('cnn_scoring'), parameters.get('ranking_metric')):
        # Refused by name rather than discovered as an empty column: without the
        # network GNINA writes no CNN metric at all, so a campaign that ranks by
        # one would have nothing to rank by on any row.
        raise ValueError('Sem a rede convolucional (estratégia "none") o GNINA não produz CNNscore nem '
                         'CNNaffinity. Ranqueie por minimizedAffinity ou escolha outra estratégia.')
    for field in ('cnn_model', 'gnina_path'):
        if parameters.get(field) is not None and not isinstance(parameters[field], str):
            raise ValueError(LABELS[field]+' deve ser um texto.')
    for field in BOOLEAN:
        if parameters.get(field) is not None and type(parameters[field]) is not bool:
            raise ValueError(LABELS[field]+' deve ser verdadeiro ou falso.')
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
    box = parameters.get('sizeof_box')
    if box is not None and (not isinstance(box, list) or len(box) != 3
                            or any(type(v) not in (int, float) or not math.isfinite(v) or v <= 0 for v in box)):
        raise ValueError(LABELS['sizeof_box']+' precisa de três medidas positivas.')


def search_space(center, sizeof_box):
    """The box this run searches, refused rather than silently corrected.

    The centre is the one the preparation wrote for this complex; a campaign
    that reaches here without one has lost the site, and docking the ligand into
    whatever the origin happens to be would produce poses that look valid.
    """
    if center is None or len(center) != 3 or not all(math.isfinite(float(v)) for v in center):
        raise ValueError('Centro do sítio de docking ausente ou inválido para o GNINA.')
    size = list(sizeof_box or [24, 24, 24])
    if len(size) != 3 or any(float(v) <= 0 or not math.isfinite(float(v)) for v in size):
        raise ValueError(LABELS['sizeof_box']+' precisa de três medidas positivas.')
    return [float(v) for v in center], [float(v) for v in size]
