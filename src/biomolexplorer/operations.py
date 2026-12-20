"""Lazy operation registry: add providers/analyses without coupling to Flet."""
from importlib import import_module
from pathlib import Path
import shutil
import math

from .contracts import OperationResult, OperationSpec
from .paths import resolve_path

OPERATIONS = {
    'dynamics_dock6': OperationSpec('wrappers.dynamics','perform_dynamics_dock6',
        ('base_input_path','base_selected_mols'),
        ('dock6_app_path','md_inputs','md_seed_path','selected_pairs','excluded_pairs',
         'amber_score_type','amber_score_movable_region','amber_score_minimization_rmsgrad',
         'amber_score_before_md_minimization_cycles','amber_score_md_steps','amber_score_after_md_minimization_cycles',
         'amber_score_gb_model','amber_score_nonbonded_cutoff','amber_score_temperature',
         'amber_score_movable_distance_cutoff','amber_score_receptor_movable_atom_expr','amber_score_complex_movable_atom_expr',
         'amber_score_abort_on_unprepped_ligand','use_existing_ligand_charges','residue_parameter_policy','md_cache_epoch')),
    'retrieve_pubchem': OperationSpec('biomolexplorer.pubchem_retrieval','retrieve_pubchem',(),
        ('target','reference_source','reference_type','reference','selection_mode','compound_id','threshold','max_records','base_input_path','input_file')),
    'retrieve_compounds': OperationSpec('wrappers.crawlers', 'retrieve_compounds',
        ('search_term',), ('include_pubchem', 'pubchem_threshold', 'pubchem_max_records', 'chembl_filters', 'search_mode', 'max_targets', 'max_records', 'expand_chembl', 'similarity_threshold')),
    'expand_similar_compounds': OperationSpec('wrappers.crawlers', 'expand_similar_compounds',
        ('search_term',), ('threshold', 'max_records', 'base_input_path', 'input_file')),
    'retrieve_structures': OperationSpec('wrappers.crawlers', 'load_pdb', (),
        ('target', 'pdb_query', 'pdb_ids', 'uniprot_ids', 'ligand_ids', 'max_records', 'pdb_ec', 'organism', 'PolymerEntityTypeID', 'ExperimentalMethodID', 'max_resolution', 'must_have_ligand', 'ligand_selection', 'excluded_pdb_ids'),
        {'PolymerEntityTypeID': 'crawlers.complex:PolymerEntityType',
         'ExperimentalMethodID': 'crawlers.complex:ExperimentalMethod'}),
    'retrieve_zinc': OperationSpec('wrappers.crawlers', 'load_zinc', ('base_input_path',), ('filename','verbose','download_workers')),
    'prepare_structures': OperationSpec('wrappers.redocking', 'prepare_structures', ('base_input_path', 'target'),
        ('pdb_codes', 'pH', 'charge_type', 'preparation_options', 'base_selected_mols', 'mol_filename', 'receptor_prepared', 'docking_engines')),
    'admet': OperationSpec('wrappers.admet', 'ADMETWrapper', ('base_input_path',), ('input_file', 'verbose','admet_profile','admet_mode','prediction_backend','bbb_target','hia_target','rule_set','max_rule_violations','alert_policy','alert_catalogs','property_limits','dataset_origin','barrier_model')),
    'fingerprints': OperationSpec('wrappers.molecular_analyzer', 'generate_fingerprints',
        ('base_input_path',), ('morgan_n_bits', 'radius', 'files', 'morgan', 'maccs', 'pharmacophore', 'chunk_size')),
    'similarity': OperationSpec('wrappers.molecular_analyzer', 'compute_similarity',
        ('base_input_path',), ('metric', 'fingerprint', 'filename', 'threshold', 'approximate'),
        {'metric': 'kernel.descriptors:similarityFunctions', 'fingerprint': 'kernel.descriptors:fingerprints'}),
    'graphs': OperationSpec('wrappers.molecular_analyzer', 'analyze_graphs',
        (), ('similarity_path','base_input_path',
             'mcs_timeout','mcs_ring_matches_ring_only','mcs_complete_rings_only','graph_inputs')),
    'redocking': OperationSpec('wrappers.redocking', 'perform_redocking', ('base_input_path', 'target'),
        ('pdb_codes', 'pH', 'sizeof_box', 'exhaustiveness', 'num_modes', 'prepare_complex', 'charge_type', 'preparation_pairs','preparation_options','redocking_engine','dock6_app_path','density','radius','distance','conformer_search_type','max_orientations','num_scored_conformers','dock6_seed','dock6_mode')),
    'docking_vina': OperationSpec('wrappers.docking', 'perform_docking_vina',
        ('base_input_path', 'target', 'base_selected_mols', 'mol_filename'),
        ('pdb_code', 'pH', 'sizeof_box', 'exhaustiveness', 'num_modes', 'preparation_options', 'receptor_prepared')),
    'docking_dock6': OperationSpec('wrappers.docking', 'perform_docking_dock6',
        ('base_input_path', 'target', 'base_selected_mols', 'dock6_app_path', 'charge_type', 'mol_filename'),
        ('pdb_code', 'base_vina_path','density', 'radius', 'distance', 'conformer_search_type', 'plot_max_residues', 'pH', 'preparation_options', 'receptor_prepared','dock6_mode')),
    'docking_gnina': OperationSpec('wrappers.gnina_docking', 'perform_docking_gnina',
        ('base_input_path', 'target', 'base_selected_mols', 'mol_filename'),
        ('pdb_code', 'pH', 'sizeof_box', 'exhaustiveness', 'num_modes', 'preparation_options', 'receptor_prepared',
         'gnina_path', 'ranking_metric', 'cnn_scoring', 'cnn_model', 'scoring', 'use_gpu', 'gpu_device',
         'cpu_count', 'seed', 'timeout')),
    'consensus': OperationSpec('wrappers.docking', 'generate_consensus', ('base_input_path', 'target'),
        ('repulsion_weight', 'base_vina_path', 'base_dock6_path', 'base_gnina_path', 'ranking_sources', 'pairing', 'pose_order')),
    'gnina_rescoring': OperationSpec('wrappers.gnina', 'rescore_poses', ('base_input_path', 'target'),
        ('base_selected_mols', 'pose_inputs', 'selected_receptors', 'selected_ligands', 'excluded_pairs',
         'gnina_path', 'ranking_metric', 'cnn_scoring', 'cnn_model', 'cpu_count', 'timeout')),
    'pose_validation': OperationSpec('wrappers.pose_validation', 'validate_poses', ('base_input_path', 'target'),
        ('base_selected_mols', 'pose_inputs', 'selected_receptors', 'selected_ligands', 'excluded_pairs', 'strict_filter',
         'vdw_clash_scale', 'delta_energy_limit', 'bond_tolerance', 'angle_tolerance',
         'planarity_tolerance', 'minimization_steps')),
}


def validate_operation(operation, parameters, *, defer_redocking_selection=False, defer_pubchem_selection=False):
    if operation not in OPERATIONS:
        raise ValueError(f'Unknown operation: {operation}')
    if not isinstance(parameters, dict):
        raise ValueError('Parameters must be a dictionary')
    spec = OPERATIONS[operation]
    unknown = parameters.keys() - set(spec.required + spec.optional)
    missing = set(spec.required) - parameters.keys()
    if unknown or missing:
        raise ValueError(f'Invalid parameters: unknown={sorted(unknown)}, missing={sorted(missing)}')
    for name in spec.required:
        if parameters[name] is None or parameters[name] == '':
            raise ValueError(f'{name} cannot be empty')
    if operation=='admet':
        from .admet_config import resolve_config
        resolve_config(parameters)
        if parameters.get('dataset_origin') is not None:
            from .dataset_identity import TAGS
            origin=parameters['dataset_origin']
            if not isinstance(origin,dict) or origin.keys()-{'tag','label'} or origin.get('tag') not in TAGS or not isinstance(origin.get('label',''),str):
                raise ValueError('Tag de conjunto ADMET inválida.')
    if operation=='pose_validation':
        from .pose_validation_config import validate_parameters as validate_pose_parameters
        validate_pose_parameters(parameters)
    if operation=='gnina_rescoring':
        from .gnina_config import validate_parameters as validate_gnina_parameters
        validate_gnina_parameters(parameters)
    if operation=='docking_gnina':
        from .gnina_docking_config import validate_parameters as validate_gnina_docking_parameters
        validate_gnina_docking_parameters(parameters)
    if operation=='retrieve_zinc':
        from .zinc_retrieval import validate_download_workers
        validate_download_workers(parameters.get('download_workers',4))
    for name in ('search_term', 'target'):
        if name in parameters:
            value = parameters[name]
            structural = name=='search_term' and operation=='retrieve_compounds' and parameters.get('search_mode') in ('similarity','substructure')
            if not isinstance(value, str) or not value.strip() or '\x00' in value or (not structural and (any(c in value for c in '/\\') or value.strip() in ('.', '..'))):
                raise ValueError(f'{name} deve ser um texto válido; nomes de coleção não podem conter separadores de caminho')
    for name in ('pubchem_threshold', 'threshold'):
        if name in parameters and parameters[name] is not None:
            value = parameters[name]
            minimum = 0 if operation in ('similarity','graphs') else 1
            if type(value) is not int or not minimum <= value <= 100:
                raise ValueError(f'{name} must be an integer between {minimum} and 100')
    if operation == 'fingerprints' and 'radius' in parameters and (type(parameters['radius']) is not int or parameters['radius'] < 0):
        raise ValueError('radius must be a non-negative integer')
    for name in ('density', 'distance', 'max_resolution') + (('radius',) if operation == 'docking_dock6' else ()):
        if name in parameters:
            value = parameters[name]
            if name == 'max_resolution' and value is None:
                continue
            if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
                raise ValueError(f'{name} must be a positive finite number')
    if operation == 'retrieve_compounds':
        from .retrieval import MODES, target_criteria, identifiers
        mode = parameters.get('search_mode', 'target')
        if mode not in MODES:
            raise ValueError('Escolha um modo de busca ChEMBL válido.')
        if mode.startswith('target') or mode=='uniprot':
            target_criteria(parameters['search_term'], mode)
        elif mode=='molecule_id':
            identifiers(parameters['search_term'], 'chembl')
        threshold = parameters.get('similarity_threshold', 70)
        if type(threshold) is not int or not 1 <= threshold <= 100:
            raise ValueError('similarity_threshold deve ser inteiro entre 1 e 100.')
    if operation=='retrieve_pubchem':
        source=parameters.get('reference_source','compounds')
        if source not in ('compounds','manual'):raise ValueError('Escolha uma origem válida para as referências PubChem.')
        if parameters.get('reference_type','smiles') not in ('smiles','cid','name'):raise ValueError('Escolha SMILES, CID ou nome para a referência PubChem.')
        if parameters.get('selection_mode','all') not in ('all','single'):raise ValueError('Selecione todas as referências ou um composto específico.')
        if source=='manual':
            value=parameters.get('reference','')
            if not isinstance(value,str) or not value.strip() or any(c in value for c in ('\x00','\n','\r')):
                raise ValueError('Informe um SMILES, CID ou nome para a busca PubChem.')
            if parameters.get('reference_type')=='cid' and (not value.strip().isdecimal() or int(value.strip())<1):
                raise ValueError('Informe um CID PubChem inteiro positivo.')
        elif not defer_pubchem_selection:
            if not parameters.get('base_input_path'):raise ValueError('Conecte compostos ou envie um arquivo CSV para a busca PubChem.')
            if parameters.get('selection_mode')=='single' and not parameters.get('compound_id'):
                raise ValueError('Selecione um composto de referência para a busca PubChem.')
    if operation == 'retrieve_structures':
        if parameters.get('ligand_selection','recommended') not in ('recommended','all'):
            raise ValueError('Escolha candidatos recomendados ou todos os ligantes.')
        from .retrieval import identifiers
        for key, kind in (('pdb_ids','pdb'), ('uniprot_ids','uniprot'), ('ligand_ids','ligand'), ('excluded_pdb_ids','pdb')):
            if parameters.get(key):
                identifiers(parameters[key], kind)
        if not any(parameters.get(k) for k in ('pdb_query','pdb_ids','uniprot_ids','ligand_ids','pdb_ec',
                                               'organism','PolymerEntityTypeID','ExperimentalMethodID','max_resolution')):
            if parameters.get('target', 'Estruturas') in ('Estruturas', 'MeuAlvo'):
                raise ValueError('Informe texto, identificadores ou filtros para a busca PDB.')
    if operation == 'redocking' and not (defer_redocking_selection and not parameters.get('pdb_codes')):
        from .redocking_config import validate_pairs,effective_preparation
        validate_pairs(parameters.get('pdb_codes'),effective_preparation(parameters))
    if operation=='redocking':
        from .redocking_config import validate_redocking_parameters
        validate_redocking_parameters(parameters)
    if operation=='docking_dock6':
        from .dock6_protocol import MODES
        if parameters.get('dock6_mode','auto') not in MODES:raise ValueError('Modo de operação DOCK6 inválido.')
    if operation=='prepare_structures' and parameters.get('docking_engines','both') not in ('vina','dock6','both'):
        raise ValueError('Selecione Vina, DOCK6 ou ambos para a saída de preparação.')
    if operation in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') and 'preparation_options' in parameters:
        from .redocking_config import validate_preparation_settings
        validate_preparation_settings(parameters['preparation_options'])
    if 'chembl_filters' in parameters:
        filters = parameters['chembl_filters']
        if not isinstance(filters, dict) or filters.keys() - {'target', 'bioactivity', 'molecules', 'similars'}:
            raise ValueError('chembl_filters must contain only known ChEMBL stages')
        if not all(isinstance(value, dict) for value in filters.values()):
            raise ValueError('Each ChEMBL stage filter must be a dictionary')
    if 'mcs_timeout' in parameters and (type(parameters['mcs_timeout']) is not int or parameters['mcs_timeout'] < 0):
        raise ValueError('mcs_timeout must be a non-negative integer')
    for name in ('max_targets', 'max_records', 'pubchem_max_records', 'morgan_n_bits', 'num_modes', 'exhaustiveness', 'chunk_size'):
        if name in parameters and (type(parameters[name]) is not int or parameters[name] < 1):
            raise ValueError(f'{name} must be a positive integer')
    if 'pH' in parameters:
        value = parameters['pH']
        if type(value) not in (int,float) or not math.isfinite(value) or not 0 <= value <= 14:
            raise ValueError('pH must be a finite number between 0 and 14')
    if 'repulsion_weight' in parameters:
        value=parameters['repulsion_weight']
        if type(value) not in (int,float) or not math.isfinite(value) or value<0:
            raise ValueError('repulsion_weight must be a non-negative finite number')
    if 'sizeof_box' in parameters:
        value = parameters['sizeof_box']
        if not isinstance(value,list) or len(value)!=3 or any(type(v) not in (int,float) or not math.isfinite(v) or v<=0 for v in value):
            raise ValueError('sizeof_box must contain three positive finite dimensions')
    for name in ('expand_chembl', 'include_pubchem', 'must_have_ligand', 'prepare_complex', 'morgan', 'maccs', 'pharmacophore', 'approximate',
                 'mcs_ring_matches_ring_only','mcs_complete_rings_only'):
        if name in parameters and type(parameters[name]) is not bool:
            raise ValueError(f'{name} must be boolean')
    if operation=='graphs' and 'graph_inputs' in parameters:
        entries=parameters['graph_inputs']
        if not isinstance(entries,list) or not entries or len(entries)>1000:
            raise ValueError('Selecione de 1 a 1000 entradas de grafos.')
        for entry in entries:
            if (not isinstance(entry,dict) or entry.get('kind') != 'similarity'
                    or not isinstance(entry.get('file'),str) or not isinstance(entry.get('compound_files'),list)
                    or any(not isinstance(p,str) for p in entry['compound_files'])):
                raise ValueError('Entrada de grafo inválida. Use apenas similaridade pronta: CSV com source,target,value; tabelas de compostos são opcionais.')
            if any(k in entry and not isinstance(entry[k],str) for k in ('label','metric','fingerprint')):
                raise ValueError('Nome, métrica e tipo da entrada de grafo devem ser textos.')
    return spec


def execute_operation(operation, parameters, output_path):
    from .molecule_quality import CURRENT_REPORT, QualityReport, prepare_inputs, sanitize_csv, table_kind
    from .preparation_failures import CURRENT_REPORT as PREPARATION_REPORT,PreparationFailures
    validate_operation(operation,parameters)
    output = Path(output_path).resolve();output.mkdir(parents=True,exist_ok=True)
    if operation=='admet':
        from .dataset_identity import output_stem,admet_origin
        source=parameters.get('input_file') or 'datasets'
        sources=[Path(parameters['base_input_path'])/source] if parameters.get('input_file') else list(Path(parameters['base_input_path']).glob('*.csv'))
        origin=parameters.get('dataset_origin') or admet_origin(sources)
        report=QualityReport(operation,output_stem(source,origin)+'_molecule_exclusions.json')
    else:report=QualityReport(operation)
    token = CURRENT_REPORT.set(report)
    preparation=PreparationFailures();preparation_token=PREPARATION_REPORT.set(preparation)
    try:
        clean = prepare_inputs(operation,parameters,output,report)
        result = _execute_operation(operation,clean,output)
        for artifact in result.artifacts if operation!='graphs' else []:
            if Path(artifact).suffix=='.csv' and table_kind(artifact):sanitize_csv(artifact,artifact,report=report)
        path = report.write(output)
        preparation_path=preparation.write(output)
        details = dict(result.details,excluded_records=len(report.records))
        accounting=output/'docking_accounting.json'
        if operation in ('docking_vina','docking_dock6','docking_gnina') and accounting.is_file():
            import json
            details['docking_accounting']=json.loads(accounting.read_text())
        if preparation_path:
            details['preparation_failures']=len(preparation.records)
            details['preparation_report']=str(preparation_path)
            if operation in ('docking_vina','docking_dock6','docking_gnina'):
                details['docking_failures']=(details.get('vina_failures',0)+len(preparation.records)
                    if operation=='docking_vina' else max(details.get('docking_failures',0),len(preparation.records)))
        if path:details['exclusion_report']=str(path)
        artifacts=list(result.artifacts)
        for extra in (path,preparation_path):
            if extra and str(extra) not in artifacts:artifacts.append(str(extra))
        return OperationResult(operation,artifacts,details)
    finally:
        # Also retain exclusions when a separate provider/engine error occurs.
        if report.records or report.notices:report.write(output)
        preparation.write(output)
        PREPARATION_REPORT.reset(preparation_token)
        CURRENT_REPORT.reset(token)


def _execute_operation(operation, parameters, output_path):
    spec = validate_operation(operation, parameters)
    kwargs = dict(parameters)
    kwargs.pop('verbose',None)
    output = Path(output_path).resolve()
    output.mkdir(parents=True, exist_ok=True)
    for name in ('base_input_path', 'base_selected_mols', 'dock6_app_path', 'base_vina_path', 'base_dock6_path', 'base_gnina_path', 'similarity_path','fingerprints_path'):
        if kwargs.get(name) is not None:
            kwargs[name] = str(resolve_path(kwargs[name]))
    for name, reference in spec.enums.items():
        if name not in kwargs:
            continue
        module, enum_name = reference.split(':')
        enum = getattr(import_module(module), enum_name)
        def convert(value):
            return enum[value] if value in enum.__members__ else enum(value)
        kwargs[name] = [convert(v) for v in kwargs[name]] if isinstance(kwargs[name], list) else convert(kwargs[name])
    if operation in ('redocking', 'prepare_structures'):
        # The legacy redocking routine filters/deletes structures in its input
        # directory. Work on a snapshot, preserving the user's retrieval data.
        target = kwargs['target'].replace(' ', '')
        snapshot = output / 'structures'
        from .calculation_cache import copy_artifact
        shutil.copytree(Path(kwargs['base_input_path']) / target, snapshot / target,
                        copy_function=copy_artifact,ignore=shutil.ignore_patterns('.calculation-cache'))
        kwargs['base_input_path'] = str(snapshot)
    if operation == 'fingerprints':
        # The legacy wrapper puts outputs beside its input; explicitly isolate them.
        from wrappers.molecular_analyzer import generate_fingerprints
        result = generate_fingerprints(**kwargs, base_output_path=str(output))
    else:
        kwargs['base_output_path'] = str(output)
        result = getattr(import_module(spec.module), spec.function)(**kwargs)
        if operation == 'admet':
            evaluator=result
            result = evaluator.run_pipeline()
    artifacts = [str(p) for p in sorted(output.rglob('*')) if p.is_file()
                 and 'cache' not in p.parts and '.quality-inputs' not in p.parts
                 and '.calculation-cache' not in p.parts and not p.name.startswith('.')
                 and not (operation in ('docking_vina','docking_dock6','docking_gnina') and 'Molecules' in p.relative_to(output).parts)
                 and (p.suffix in ('.csv', '.png', '.json', '.pdb', '.pdbqt', '.mol2', '.sdf', '.pdf')
                      or p.name.endswith('_footprint_scored.txt') or operation=='redocking' and p.suffix in ('.in','.out'))]
    details = {'rows': len(result)} if hasattr(result, 'columns') else result if isinstance(result,dict) else {}
    if operation=='admet':details.update(rows=evaluator.total_evaluated,hypothesis_selected=evaluator.total_hypothesis_selected)
    return OperationResult(operation, artifacts, details)
