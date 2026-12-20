"""UI metadata derived from operation signatures without importing scientific code."""
import ast
import copy
from functools import lru_cache
from pathlib import Path
from .operations import OPERATIONS
from .paths import SOURCE_ROOT

TITLES = {
 'import_results': ('Importar meus arquivos', 'Use compostos, PDBs ou resultados preparados por você.', 'Entradas'),
 'retrieve_compounds': ('Recuperar ChEMBL', 'Busque moléculas e bioatividades na ChEMBL.', 'Recuperação'),
 'retrieve_pubchem': ('Recuperar PubChem', 'Busque similares a uma referência própria ou a compostos de outros blocos.', 'Recuperação'),
 'expand_similar_compounds': ('Expandir similares', 'Encontre novos compostos a partir de downloads ChEMBL existentes.', 'Recuperação'),
 'retrieve_structures': ('Recuperar estruturas PDB', 'Selecione estruturas de proteínas e seus ligantes.', 'Recuperação'),
 'retrieve_zinc': ('Recuperar ZINC', 'Importe a lista de tranches ZINC e baixe compostos SMI ou MOL2 para análise e docking.', 'Recuperação'),
 'prepare_structures': ('Preparar para docking', 'Prepare o receptor PDB e compostos de uma ou mais fontes para Vina, DOCK6 ou ambos.', 'Docking'),
 'admet': ('Avaliar ADMET', 'Calcule propriedades e aplique os filtros moleculares disponíveis.', 'Análise'),
 'fingerprints': ('Gerar fingerprints', 'Descreva as moléculas para comparações de similaridade.', 'Análise'),
 'similarity': ('Calcular similaridade', 'Construa relações entre moléculas usando seus fingerprints.', 'Análise'),
 'graphs': ('Filtrar por grafos', 'Explore relações e selecione o maior componente conectado.', 'Análise'),
 'redocking': ('Executar redocking', 'Avalie o protocolo de docking com ligantes de referência.', 'Docking'),
 'docking_vina': ('Docking com Vina', 'Execute a seleção de compostos contra receptores preparados.', 'Docking'),
 'docking_dock6': ('Docking com DOCK6', 'Refine conformações e obtenha scores e footprints.', 'Docking'),
 'docking_gnina': ('Docking com GNINA', 'Procure conformações na caixa escolhida e ranqueie-as com a rede convolucional do GNINA, ao lado de Vina e DOCK6.', 'Docking'),
 'consensus': ('Consenso de docking', 'Combine os motores de docking conectados: Vina, DOCK6 e GNINA, dois ou os três.', 'Docking'),
 'pose_validation': ('Validar poses', 'Verifique a plausibilidade física e geométrica das poses de Vina, DOCK6 ou Consenso.', 'Docking'),
 'gnina_rescoring': ('Reavaliar poses com GNINA', 'Pontue com a rede convolucional do GNINA as poses que Vina, DOCK6 ou Consenso já geraram, sem mover nenhuma.', 'Docking'),
 'dynamics_dock6': ('Amber Score · DOCK6','Refine poses target–ligante com o Amber Score nativo do DOCK6 6.11 em solvente implícito.','Dinâmica Molecular'),
}
LABELS = {
 'gnina_path':'Instalação do GNINA',
 'ranking_metric':'Métrica que ordena o ranqueamento',
 'cnn_scoring':'Estratégia de escore da rede convolucional',
 'cnn_model':'Modelo da rede convolucional',
 'cpu_count':'Núcleos de CPU por pose (0 = decisão do GNINA)',
 'timeout':'Tempo máximo por pose (s)',
 'scoring':'Função de escore empírico',
 'use_gpu':'Usar GPU quando houver',
 'gpu_device':'Dispositivo de GPU',
 'seed':'Semente aleatória (em branco = não determinística)',
 'dock6_mode':'Modo de operação DOCK6',
 'strict_filter':'Entregar apenas poses válidas aos próximos blocos',
 'vdw_clash_scale':'Fração mínima da soma dos raios de van der Waals',
 'delta_energy_limit':'Energia interna máxima acima do confôrmero relaxado (kcal/mol)',
 'bond_tolerance':'Desvio relativo máximo nos comprimentos de ligação',
 'angle_tolerance':'Desvio máximo nos ângulos de ligação (°)',
 'planarity_tolerance':'Desvio máximo de planaridade (Å)',
 'minimization_steps':'Iterações máximas da minimização (MMFF94 ou UFF)',
 'selected_receptors':'Alvos selecionados','selected_ligands':'Ligantes selecionados',
 'excluded_pairs':'Complexos removidos da seleção',
 'redocking_engine':'Motor de redocking',
 'preparation_options': 'Preparação do receptor e ligante',
 'redocking_engine':'Método de redocking','max_orientations':'Máximo de orientações DOCK6',
 'num_scored_conformers':'Poses salvas DOCK6','dock6_seed':'Semente aleatória DOCK6',
 'reference_source':'Origem das referências PubChem','reference_type':'Tipo da referência PubChem',
 'reference':'Referência PubChem','selection_mode':'Referências para buscar similares','compound_id':'Composto de referência',
 'search_term': 'Consulta ChEMBL (nome, identificador ou SMILES)', 'target': 'Nome do alvo / pasta das estruturas',
 'include_pubchem': 'Ampliar a seleção com PubChem', 'pubchem_threshold': 'Similaridade mínima PubChem (%)',
 'pubchem_max_records': 'Máximo de similares por referência', 'threshold': 'Limiar de similaridade (%)',
 'max_records': 'Máximo de registros', 'base_input_path': 'Dados de entrada',
 'base_selected_mols': 'Compostos selecionados', 'base_vina_path': 'Resultados Vina',
 'base_dock6_path': 'Resultados DOCK6',
 'base_gnina_path': 'Resultados GNINA',
 'pairing': 'Cobertura exigida por composto',
 'pose_order': 'Motor cuja pose representa a linha',
 'ranking_sources': 'Fontes de ranqueamento declaradas',
 'similarity_path': 'Relações de similaridade', 'dock6_app_path': 'Instalação DOCK6',
 'mcs_timeout': 'Limite da busca do fragmento (s; 0 = sem limite)',
 'mcs_ring_matches_ring_only': 'Comparar átomos de anéis somente com anéis',
 'mcs_complete_rings_only': 'Exigir anéis completos no fragmento',
 'search_mode': 'Buscar na ChEMBL por', 'max_targets': 'Máximo de alvos ChEMBL',
 'expand_chembl': 'Ampliar com similares ChEMBL', 'similarity_threshold': 'Similaridade mínima ChEMBL (%)',
 'pdb_query': 'Texto de busca PDB (proteína, gene ou descrição)',
 'pdb_ids': 'IDs PDB (separados por vírgulas)', 'uniprot_ids': 'Acessos UniProt (separados por vírgulas)',
 'ligand_ids': 'Códigos de ligantes PDB (ex.: ATP)',
 'pdb_ec': 'Número EC (opcional)', 'organism': 'Organismos', 'max_resolution': 'Resolução máxima (Å)',
 'must_have_ligand': 'Exigir ligante', 'input_file': 'Arquivo de compostos (opcional)',
 'ligand_selection': 'Triagem dos ligantes PDB',
 'excluded_pdb_ids': 'PDBs excluídos de novas recuperações',
 'mol_filename': 'Nome da tabela de compostos (sem .csv)', 'filename': 'Nome do arquivo',
 'metric': 'Métrica de similaridade', 'fingerprint': 'Tipo de fingerprint', 'radius': 'Raio',
 'morgan_n_bits': 'Número de bits Morgan', 'approximate': 'Busca aproximada (pode omitir relações)',
 'pH': 'pH de preparação', 'sizeof_box': 'Dimensões da caixa [x, y, z]', 'exhaustiveness': 'Esforço de busca',
 'num_modes': 'Número de poses', 'prepare_complex': 'Preparar complexos antes do redocking',
 'charge_type': 'Método de atribuição de cargas', 'pdb_codes': 'Complexos [PDB, ligante, resíduo, cadeia, resolução]',
 'pdb_code': 'Complexo de referência', 'conformer_search_type': 'Busca de conformações',
 'chunk_size': 'Moléculas por bloco', 'chembl_filters': 'Filtros ChEMBL por etapa',
 'repulsion_weight': 'Peso de repulsão no consenso', 'density': 'Densidade da superfície',
 'distance': 'Distância de seleção', 'plot_max_residues': 'Máximo de resíduos na figura',
 'PolymerEntityTypeID': 'Tipos de polímero', 'ExperimentalMethodID': 'Métodos experimentais',
 'files': 'Arquivos de compostos', 'morgan': 'Morgan', 'maccs': 'MACCS', 'pharmacophore': 'Farmacóforo',
 'verbose': 'Detalhar o processamento',
}
PATH_FIELDS = {'base_input_path','base_selected_mols','base_vina_path','base_dock6_path','base_gnina_path','similarity_path'}
from .retrieval import MODES

ENUMS = {
 'dock6_mode':['auto','guided','denovo','score_only','restrained','redock'],
 'ranking_metric':['CNNaffinity','CNNscore','minimizedAffinity'],
 'cnn_scoring':['rescore'],
 # Mode B may move the ligand, so every strategy GNINA offers is on the
 # list; the rescoring block keeps the single-value one above.
 'cnn_scoring_docking':['rescore','refinement','metrorescore','metrorefine','all','none'],
 'scoring':['','vina','vinardo','ad4_scoring','dkoes_scoring','dkoes_fast','dkoes_scoring_old'],
 'redocking_engine':['vina','dock6'],
 'ligand_selection':['recommended','all'],
 'docking_engines':['vina','dock6','both'],
 # Which compounds a consensus row may describe: every connected engine must
 # have seen it, or at least two of them. With two engines the two policies
 # coincide, which is why the choice only begins to matter at three.
 'pairing':['all','any-two'],
 'reference_source':['compounds','manual'],'reference_type':['smiles','cid','name'],'selection_mode':['all','single'],
 'search_mode': list(MODES),
 'metric': ['Tanimoto','Dice','Cosine','Sokal','Russel','RogotGoldberg','AllBit','Kulczynski','McConnaughey','Asymmetric','BraunBlanquet'],
 'fingerprint': ['morgan','maccs','pharmacophore'], 'charge_type': ['gas','am1'], 'conformer_search_type': ['flex','rigid'],
}
ENUM_DEFAULTS = {'metric': 'Tanimoto', 'fingerprint': 'morgan'}
CHOICE_LABELS={'ranking_metric':{'CNNaffinity':'CNNaffinity · afinidade prevista pela rede',
                  'CNNscore':'CNNscore · qualidade da pose prevista pela rede',
                  'minimizedAffinity':'minimizedAffinity · escore empírico (kcal/mol)'},
              'cnn_scoring':{'rescore':'Reavaliar a pose como ela está'},
              'cnn_scoring_docking':{'rescore':'Rede só no ranqueamento final (mais rápido)',
                  'refinement':'Rede refina as poses e ranqueia','metrorescore':'Metropolis + reavaliação',
                  'metrorefine':'Metropolis + refinamento','all':'Rede durante toda a busca (muito custoso)',
                  'none':'Sem a rede; decide o escore empírico'},
              'scoring':{'':'Padrão do GNINA (vina)','vina':'Vina','vinardo':'Vinardo','ad4_scoring':'AutoDock 4',
                  'dkoes_scoring':'dkoes_scoring','dkoes_fast':'dkoes_fast','dkoes_scoring_old':'dkoes_scoring_old'},
              'conformer_search_type':{'flex':'Flexível','rigid':'Rígida'},'redocking_engine':{'vina':'AutoDock Vina','dock6':'DOCK6 6.11'},'ligand_selection':{'recommended':'Priorizar candidatos para redocking','all':'Manter todos os ligantes'},'docking_engines':{'vina':'Vina e GNINA (mesmo PDBQT)','dock6':'DOCK6','both':'Vina, GNINA e DOCK6'},
              'pairing':{'all':'Exigir todos os motores conectados','any-two':'Exigir ao menos dois motores'},'reference_source':{'compounds':'Arquivos ou compostos de outros blocos','manual':'Informar minha referência'},
              'reference_type':{'smiles':'SMILES','cid':'CID PubChem','name':'Nome do composto'},
              'selection_mode':{'all':'Todos os compostos de entrada','single':'Um composto específico'},
              'dock6_mode':{'auto':'Automático pela origem da entrada','guided':'Refinamento local da pose',
                  'denovo':'Docking de novo','score_only':'Pontuar sem mover a referência',
                  'restrained':'Minimizar com restrição à referência','redock':'Redocking com busca independente'}}
PRESETS = {
 'ChEMBL + PubChem → ADMET': ['retrieve_compounds','retrieve_pubchem','admet'],
 'Compostos → ADMET': ['retrieve_compounds', 'admet'],
 'Seleção por grafos → ADMET': ['retrieve_compounds', 'fingerprints', 'similarity', 'graphs', 'admet'],
 'Meus compostos → ADMET': ['import_results', 'admet'],
 'Meus PDBs → preparação': ['import_results', 'prepare_structures'],
 'Redocking → Vina': ['retrieve_structures', 'redocking', 'retrieve_compounds', 'docking_vina'],
 'Exploração completa → consenso': ['retrieve_structures', 'redocking', 'retrieve_compounds', 'fingerprints', 'similarity', 'graphs', 'admet', 'docking_vina', 'docking_dock6', 'consensus'],
 'Três motores → consenso': ['retrieve_structures', 'redocking', 'retrieve_compounds', 'docking_vina', 'docking_dock6', 'docking_gnina', 'consensus'],
}


@lru_cache(maxsize=64)
def operation_fields(operation):
    spec = OPERATIONS[operation]
    tree = ast.parse((SOURCE_ROOT / Path(*spec.module.split('.')).with_suffix('.py')).read_text())
    node = next(n for n in tree.body if isinstance(n, (ast.FunctionDef,ast.ClassDef)) and n.name == spec.function)
    if isinstance(node, ast.ClassDef):
        node = next(n for n in node.body if isinstance(n, ast.FunctionDef) and n.name == '__init__')
    defaults = dict(zip([a.arg for a in node.args.args][-len(node.args.defaults):], node.args.defaults)) if node.args.defaults else {}
    fields = []
    for key in spec.required + spec.optional:
        if operation=='admet' and key=='dataset_origin':continue
        if key in ('verbose','md_cache_epoch','pose_inputs'):continue
        if operation=='docking_dock6' and key=='base_vina_path':continue
        if operation=='retrieve_compounds' and key in ('include_pubchem','pubchem_threshold','pubchem_max_records'):continue
        default = ENUM_DEFAULTS.get(key)
        if key in defaults:
            try:
                default = ast.literal_eval(defaults[key])
            except ValueError:
                default = ENUM_DEFAULTS.get(key)
        label=field_label(operation,key)
        if operation=='retrieve_pubchem' and key in ('threshold','max_records'):
            label=LABELS['pubchem_threshold' if key=='threshold' else 'pubchem_max_records']
        choices=ENUMS.get(key)
        if key=='dock6_mode':choices=['redock','score_only','restrained'] if operation=='redocking' else ['auto','guided','denovo','score_only','restrained']
        # One field name, two scientific contracts: see ENUMS['cnn_scoring_docking'].
        if key=='cnn_scoring' and operation=='docking_gnina':choices=ENUMS['cnn_scoring_docking']
        fields.append({'name': key, 'label': label, 'required': key in spec.required,
                       'default': default, 'path': key in PATH_FIELDS, 'choices': choices})
    return fields


def field_label(operation, key):
    if operation in ('pose_validation','gnina_rescoring'):
        if key=='base_input_path':return 'Targets'
        if key=='base_selected_mols':return 'Compounds'
        if key=='target':return 'Nome da coleção de saída'
    if operation=='dynamics_dock6':
        if key=='base_input_path':return 'Targets PDB para Amber Score'
        if key=='base_selected_mols':return 'Compostos para dinâmica'
    if operation=='retrieve_zinc' and key=='download_workers':return 'Downloads simultâneos'
    if operation=='retrieve_zinc' and key=='base_input_path':return 'Lista de downloads das tranches ZINC'
    if operation=='prepare_structures':
        if key=='base_input_path':return 'Receptor PDB (retrieval ou redocking)'
        if key=='docking_engines':return 'Preparar saída para'

    if operation=='docking_gnina':
        if key=='cpu_count':return 'Núcleos de CPU por composto (0 = decisão do GNINA)'
        if key=='timeout':return 'Tempo máximo por composto (s)'
        if key=='sizeof_box':return 'Dimensões do espaço de busca [x, y, z]'
    if operation in ('docking_vina','docking_dock6','docking_gnina') and key=='base_input_path':
        return 'Alvo'
    return LABELS.get(key,key)


@lru_cache(maxsize=None)
def _packaged_templates(folder):
    """Template files shipped with the installation; fixed while it runs.

    Reuse verification asks for them on every open of the results tab, so
    listing the resource directory each time was a routine directory scan.
    """
    return tuple(p.name for p in sorted((SOURCE_ROOT/'biomolexplorer/resources'/folder).glob('*.template')))


def template_names(operation):
    names = []
    if operation == 'retrieve_compounds':
        names += [f'crawlers/{name}.json' for name in ('target','bioactivity','molecules','similarmols')]
    if operation in ('prepare_structures','redocking','docking_vina','docking_dock6','docking_gnina'):
        names += [f'chimera/{name}' for name in _packaged_templates('chimera')]
    if operation in ('redocking','docking_vina'):
        names += ['vina/config.template']
    if operation=='redocking':
        names += ['dock6/'+name+'.template' for name in ('redocking','min','grid','showbox','INSPH')]
    if operation == 'docking_dock6':
        names += [f'dock6/{name}' for name in _packaged_templates('dock6')]
    return names


def new_stage(operation):
    from uuid import uuid4
    if operation == 'import_results':
        parameters = {'kind': 'compounds', 'target': 'MeuAlvo', 'asset_ids': []}
    else:
        parameters = {field['name']: copy.deepcopy(field['default']) for field in operation_fields(operation)
                      if field['default'] is not None and not field['path']}
        if operation == 'fingerprints':
            parameters.update(morgan=True, maccs=False, pharmacophore=False)
        if 'search_term' in OPERATIONS[operation].required:
            parameters['search_term'] = 'CHEMBL220'
        if 'target' in OPERATIONS[operation].required:
            parameters['target'] = 'MeuAlvo'
        if 'mol_filename' in OPERATIONS[operation].required:
            parameters['mol_filename'] = 'molecules'
    if operation in ('prepare_structures','docking_vina','docking_dock6','docking_gnina'):
        from .redocking_config import chimera_preparation
        parameters['preparation_options']=chimera_preparation(parameters.get('preparation_options'))
    stage = {'id': uuid4().hex, 'operation': operation, 'name': TITLES[operation][0],
            'enabled': True, 'parameters': parameters, 'bindings': {}, 'depends_on': [], 'templates': {}}
    if operation in ('retrieve_compounds', 'retrieve_structures', 'retrieve_zinc'):
        stage['process_all'] = False
    if operation=='retrieve_compounds':stage['parameters']['include_pubchem']=False
    if operation=='admet':stage['parameters'].update(admet_profile='exploratory',admet_mode='annotate')
    return stage
