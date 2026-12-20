"""Versioned DAG execution with project-scoped inputs, templates and permissions."""
from biomolexplorer.molecular_parsing import mol_from_smiles
import copy
import csv
import json
import os
import re
import shutil
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from uuid import uuid4

from .artifact_choices import matches_selector, selector_for
from .catalog import PATH_FIELDS, ENUMS, LABELS
from .config import AppConfig
from .jobs import JobManager, TERMINAL
from .operations import OPERATIONS, validate_operation
from .templates import validate_templates, materialize_templates
from .workspace import AccessDenied
from .diagnostics import get_logger, log_context, event, diagnose_exception
from .stage_cache import file_digest, artifact_manifest, manifest_matches, implementation_digest, input_manifests, stage_key, path_manifest, operation_digest, audited_identity
from .bindings import sources as input_sources, dependencies as stage_dependencies, asset_references
from .storage import copy_out

ACTIVE_RUNS = ('queued', 'running', 'awaiting_input')


class RunPaused(Exception):
    pass


class StageAdjustment(ValueError):
    """A block an execution refuses, carrying which one it is.

    Two blocks of the same operation share a default name, so the message
    alone cannot tell them apart on the canvas.  The identifier travels with
    the error and lets the interface open exactly the block to adjust.
    """
    def __init__(self, message, stage):
        super().__init__(message)
        self.stage_id = stage['id']
        self.stage_name = stage['name']


def execution_context(stages):
    return [dict(s['configuration'],_execution_batches=s.get('batches',[]),
                 _execution_artifact_records=s.get('artifact_records',[])) for s in stages]


def execution_modes(stages):
    """Every stage uses explicit choices, including legacy automatic pipelines."""
    return {identifier:'curated' for identifier in validate_pipeline(stages)}


def execution_stage(stage, mode):
    effective = copy.deepcopy(stage)
    effective.pop('_process_all_inputs',None)
    if effective.get('operation') in ('prepare_structures','docking_vina','docking_dock6','docking_gnina'):
        from .redocking_config import chimera_preparation
        params=effective['parameters']
        params['preparation_options']=chimera_preparation(params.get('preparation_options'))
    if effective.get('operation')=='redocking':
        from .redocking_config import pair_key
        params=effective['parameters']
        settings=params.get('preparation_pairs')
        records=params.get('pdb_codes')
        if records:
            from .redocking_config import chimera_pairs
            params['preparation_pairs']=settings=chimera_pairs(records,settings)
        if isinstance(settings,dict) and isinstance(records,(list,tuple)):
            keys={pair_key(r) for r in records if isinstance(r,(list,tuple)) and len(r)>=4}
            params['preparation_pairs']={key:value for key,value in settings.items() if key in keys}
    return effective


def configured_inputs(stage):
    """Honor filenames saved in the block as well as explicit binding selectors."""
    stage=copy.deepcopy(stage)
    params=stage['parameters'];operation=stage['operation']
    names=([params['input_file']] if params.get('input_file') else []) if operation in ('admet','retrieve_pubchem','expand_similar_compounds') else (
        list(params.get('files') or []) if operation=='fingerprints' else
        [params['filename']] if operation in ('similarity','retrieve_zinc') and params.get('filename') else [])
    group=stage.get('bindings',{}).get('base_input_path')
    if group and names:
        from .bindings import pack
        refs=[]
        for ref in input_sources(group):
            if 'stage' in ref and ref.get('selector','auto')=='auto':refs.extend(dict(ref,selector=name) for name in names)
            else:refs.append(ref)
        stage['bindings']['base_input_path']=pack(refs)
    return stage


def failed_redocking_receptor(reference, results):
    """True only when the producer explicitly reported this receptor failed.

    A partial redocking stage is successful by design.  Downstream docking may
    therefore retain a curated reference whose receptor was not published.  We
    may omit that exact receptor, but must never replace it with an older or
    similarly named artifact.
    """
    if 'stage' not in reference:return False
    name=Path(reference.get('selector','')).name
    if not name.endswith('.dockprep.pdbqt'):return False
    identity=name.removesuffix('.dockprep.pdbqt')
    for value in results.get(reference['stage'],[]):
        path=Path(value)
        if path.name!='redocking_failures.csv' or not path.is_file():continue
        try:
            with path.open(encoding='utf-8-sig',newline='') as stream:
                for row in csv.DictReader(stream):
                    if (f"{row.get('PDB_CODE','')}_{row.get('CHAIN','')}"==identity and
                            row.get('STATUS') not in ('succeeded','SUCCESS')):
                        return True
        except (OSError,csv.Error):continue
    return False


def requires_curation(stage):
    stage=configured_inputs(stage)
    if stage['operation'] in ('consensus','pose_validation','gnina_rescoring') or stage.get('provided_results'):return False
    if stage['operation']=='dynamics_dock6' and not stage['parameters'].get('selected_pairs'):return True
    if not stage_dependencies(stage):return False
    if stage['operation']=='redocking' and stage['parameters'].get('pdb_codes'):return False
    refs=[ref for group in stage.get('bindings',{}).values() for ref in input_sources(group)]
    if refs and all('asset' in ref or ref.get('selector','auto')!='auto' or ref.get('selection') for ref in refs):return False
    if not refs and any(stage['parameters'].get(k) for k in PATH_FIELDS):return False
    return True


def validate_pipeline(stages):
    if not isinstance(stages,list) or len(stages) > 100:
        raise ValueError('O pipeline deve conter até 100 etapas.')
    ids = [stage.get('id') for stage in stages if isinstance(stage,dict)]
    if len(ids) != len(stages) or any(not isinstance(i,str) or not re.fullmatch('[a-f0-9]{32}',i) for i in ids) or len(ids) != len(set(ids)):
        raise ValueError('As etapas precisam de identificadores únicos.')
    dependencies = {}
    for stage in stages:
        if stage.get('operation') not in OPERATIONS and stage.get('operation') != 'import_results':
            raise ValueError('Etapa desconhecida.')
        if not isinstance(stage.get('parameters'),dict) or not isinstance(stage.get('bindings',{}),dict):
            raise ValueError('Parâmetros e conexões devem ser objetos JSON.')
        if stage['operation']=='import_results':
            from .import_inputs import validate_types
            validate_types(stage['parameters'])
        if type(stage.get('enabled',True)) is not bool:
            raise ValueError('Estado da etapa inválido.')
        if stage.get('input_processing','merge') not in ('merge','individual','both'):
            raise ValueError('Escolha mesclar arquivos ou processar individualmente.')
        if 'follow_inputs' in stage and (type(stage['follow_inputs']) is not bool or stage['operation'] not in ('similarity','graphs')):
            raise ValueError('A opção de acompanhar entradas exige um bloco de similaridade ou grafos.')
        if 'process_all' in stage and (type(stage['process_all']) is not bool or
                stage['operation'] not in ('retrieve_compounds','retrieve_structures','retrieve_zinc')):
            raise ValueError('A opção de processar tudo deve ser marcada ou desmarcada em um bloco de recuperação.')
        if not isinstance(stage.get('name'),str) or not stage['name'].strip() or len(stage['name']) > 180:
            raise ValueError('Dê um nome válido a cada etapa.')
        validate_templates(stage.get('templates',{}))
        provided=stage.get('provided_results')
        if provided is not None:
            from .input_validation import output_kind
            if (not isinstance(provided,dict) or set(provided)-{'kind','asset_ids','target'}
                    or provided.get('kind')!=output_kind(stage['operation'])
                    or not isinstance(provided.get('asset_ids'),list) or not provided['asset_ids']
                    or any(not isinstance(i,str) or not re.fullmatch('[a-f0-9]{32}',i) for i in provided['asset_ids'])):
                raise ValueError('Selecione resultados prontos compatíveis com o tipo deste bloco.')
        depends_on = stage.get('depends_on',[])
        if not isinstance(depends_on,list) or any(not isinstance(source,str) for source in depends_on):
            raise ValueError('As dependências de uma etapa devem ser uma lista de identificadores.')
        dependency = set(depends_on)
        spec = OPERATIONS.get(stage['operation'])
        accepted_inputs = PATH_FIELDS & set(spec.required + spec.optional) if spec else set()
        for field, group in stage.get('bindings',{}).items():
            if field not in accepted_inputs or not isinstance(group,dict):
                raise ValueError('Conexão de entrada inválida.')
            if 'sources' in group and (set(group)!={'sources'} or not isinstance(group['sources'],list) or not group['sources']):
                raise ValueError('Selecione ao menos um arquivo por entrada.')
            for binding in input_sources(group):
                from .semantic_references import validate_reference as validate_semantic_reference
                try:validate_semantic_reference(binding)
                except ValueError as exc:raise ValueError(str(exc)) from None
                if 'artifact_id' in binding and (not isinstance(binding['artifact_id'],str) or not re.fullmatch('[a-f0-9]{64}',binding['artifact_id']) or 'stage' not in binding):
                    raise ValueError('Identificador de artefato inválido.')
                reference = binding.get('stage',binding.get('asset'))
                if not isinstance(reference,str) or not re.fullmatch('[a-f0-9]{32}',reference):
                    raise ValueError('Uma conexão contém um identificador inválido.')
                selector = binding.get('selector','auto')
                if (not isinstance(selector,str) or not selector or '\\' in selector or
                        any(c in selector for c in '\n\r\x00') or Path(selector).is_absolute() or '..' in Path(selector).parts):
                    raise ValueError('Escolha um nome de arquivo válido para a conexão.')
                if 'compound_id' in binding:
                    code=binding['compound_id']
                    if (stage['operation'] not in ('docking_vina','docking_dock6','docking_gnina') or field!='base_selected_mols'
                            or not isinstance(code,str) or not code.strip() or len(code)>200 or any(c in code for c in '\n\r\x00')):
                        raise ValueError('Selecione um identificador de composto válido para o docking.')
                if 'stage' in binding:
                    dependency.add(binding['stage'])
        if provided:
            dependency=set()
        if dependency - set(ids) or stage['id'] in dependency:
            raise ValueError('Uma conexão aponta para uma etapa inexistente ou para ela mesma.')
        dependencies[stage['id']] = dependency
    ordered = []
    pending = dict(dependencies)
    while pending:
        ready = [stage_id for stage_id,deps in pending.items() if deps.issubset(ordered)]
        if not ready:
            raise ValueError('Há um ciclo nas conexões do pipeline.')
        for stage_id in ready:
            ordered.append(stage_id)
            del pending[stage_id]
    # Share the visual editor's data contracts with programmatic submissions.
    # The import stays local because flow.connect() also validates the DAG.
    from .flow import compatible
    by_id = {stage['id']:stage for stage in stages}
    for stage in stages:
        if stage.get('provided_results'):
            continue
        for field,group in stage.get('bindings',{}).items():
          for binding in input_sources(group):
            if 'stage' not in binding:continue
            port = 'base_vina_path' if stage['operation'] == 'consensus' and field == 'base_input_path' else field
            source = by_id[binding['stage']]
            from .semantic_references import validate_reference as validate_semantic_reference
            validate_semantic_reference(binding,source)
            if source['operation'] == 'import_results' and not isinstance(source['parameters'].get('kind','other'),str):
                raise ValueError('Tipo de importação inválido.')
            if not compatible(source,stage,port):
                raise ValueError('Dados incompatíveis. Escolha uma saída do tipo esperado por esta entrada.')
            if binding.get('output_port'):
                from .artifact_contracts import port_types
                from .flow import input_types
                if not port_types(source['operation'],binding['output_port']) & input_types(stage,port):
                    raise ValueError('A porta selecionada não é compatível com esta entrada.')
    return ordered


def _csv_columns(path):
    try:
        with path.open(encoding='utf-8-sig', newline='') as stream:
            return set(next(csv.reader(stream),[]))
    except (OSError,UnicodeError):
        return set()


def select_input(artifacts, field, selector='auto'):
    files = [Path(p) for p in artifacts]
    if selector != 'auto':
        candidates = [p for p in files if matches_selector(p,selector)]
        if not candidates:
            raise ValueError('O arquivo escolhido não está nos resultados da etapa.')
        if len(candidates)>1:
            raise ValueError('O nome escolhido identifica mais de um resultado. Selecione um caminho de arquivo específico.')
        candidates.sort(key=lambda p:(not (p.name=='compounds.csv' and p.parent.parent.name=='compounds'),len(p.parts),p.as_posix()))
        return candidates[0].parent
    if field in ('base_selected_mols', 'base_input_path'):
        compounds = [p for p in files if p.suffix == '.csv' and {'canonical_smiles','molecule_chembl_id'}.issubset(_csv_columns(p))]
        if compounds:
            # Prefer consolidated / selected datasets, then unfiltered ADMET results.
            compounds.sort(key=lambda p: (p.name != 'compounds.csv',p.name != 'molecules.csv', bool(re.search(r'_(BBB|HIA)',p.stem)),len(p.parts)))
            return compounds[0].parent
        fingerprints = [p for p in files if p.suffix == '.csv' and {'fingerprint','molecule_chembl_id'}.issubset(_csv_columns(p))]
        if fingerprints:
            return fingerprints[0].parent
        metadata = [p for p in files if p.name == 'pdb_codes.csv']
        if metadata:
            metadata.sort(key=lambda p: (not (p.parent / 'Prepared').is_dir(),len(p.parts)))
            return metadata[0].parent.parent
        pdbs = [p for p in files if p.suffix in ('.pdb','.cif','.mmcif','.pdbqt')]
        if pdbs:
            return pdbs[0].parent.parent
    if field == 'similarity_path':
        matching = [p for p in files if p.suffix == '.csv' and {'source','target','value'}.issubset(_csv_columns(p))]
        if matching:
            return matching[0].parent
    if field == 'base_vina_path':
        matching = [p for p in files if p.suffix == '.pdbqt']
        if matching:
            matching.sort(key=lambda p: ('Vina' not in p.parts,len(p.parts),p.name))
            return matching[0].parent
    if field == 'base_dock6_path':
        matching = [p for p in files if p.name.endswith('_scored.mol2')]
        if matching:
            return matching[0].parent
        matching = [p for p in files if p.suffix == '.pdbqt']
        if matching:
            return matching[0].parent
    if field == 'base_gnina_path':
        matching = [p for p in files if p.name.endswith('.lig.sdf')]
        if matching:
            matching.sort(key=lambda p: ('Gnina' not in p.parts,len(p.parts),p.name))
            return matching[0].parent
    raise ValueError('Não foi possível identificar esta entrada. Escolha um arquivo ou uma etapa compatível.')


class PipelineService:
    def __init__(self, store, worker_python=None, max_runs=2, cpu_workers=2, job_timeout=None, dock6_path=None,
                 gnina_path=None):
        self.store = store
        config = AppConfig(workspace=store.root,worker_python=worker_python,cpu_workers=cpu_workers,job_timeout=job_timeout)
        self.worker_python = config.worker_python
        self.cpu_workers = config.cpu_workers
        self.job_timeout = config.job_timeout
        from .docking_tools import dock6_root
        self.dock6_path = dock6_root(dock6_path,self.worker_python)
        # The engine is optional, so an absent GNINA is None and not an error;
        # but which binary runs is the administrator's decision, as it is for
        # DOCK6. A project that could name its own executable would be naming
        # a program for this host to run.
        from .gnina_tools import gnina_executable, gnina_source, gnina_version
        self.gnina_path = gnina_executable(gnina_path,self.worker_python)
        # Asked once, when the host starts, and not on every form that shows
        # it: the answer is a property of the installation, and asking it per
        # form would run the engine each time a block is opened.
        self.gnina_version = gnina_version(self.gnina_path) if self.gnina_path else None
        self.gnina_source = gnina_source(gnina_path)
        self._executor = ThreadPoolExecutor(max_workers=max_runs, thread_name_prefix='biomol-pipeline')
        self._lock = threading.RLock()
        self._active = {}
        self._closed = False
        import fcntl
        self._owner = (store.root / 'pipeline.lock').open('a+')
        try:
            fcntl.flock(self._owner, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            self._owner.close()
            self._executor.shutdown(wait=False)
            raise RuntimeError('Outra aplicação já está usando este workspace.') from None
        with store.connect() as db:
            interrupted_at = time.time()
            for run in db.execute("SELECT id,stages FROM runs WHERE status IN ('queued','running')").fetchall():
                stages = json.loads(run['stages'])
                for stage in stages:
                    if stage['status'] == 'running':
                        stage.update(status='interrupted', error='A aplicação foi interrompida durante esta etapa.',
                                     finished_at=interrupted_at)
                    elif stage['status'] == 'queued':
                        stage.update(status='skipped', error='A execução foi interrompida antes de iniciar esta etapa.')
                db.execute("UPDATE runs SET status='interrupted',stages=?,error='A aplicação foi interrompida.',updated=? WHERE id=?",
                           (json.dumps(stages),interrupted_at,run['id']))

    def submit(self, token, project_id, stage_ids=None, reuse_results=True, bypass=None, forced=None):
        if type(reuse_results) is not bool:
            raise ValueError('A opção de reaproveitamento deve ser verdadeira ou falsa.')
        for value,label in ((bypass,'bypass'),(forced,'forced')):
            if value is not None and (not isinstance(value,(list,tuple,set))
                                      or any(not isinstance(item,str) for item in value)):
                raise ValueError('Os blocos sem reaproveitamento devem ser informados como uma lista de identificadores.')
        project = self.store.project(token, project_id, 'editor')
        if self.store.result_removal_plan(token,project_id,project['pipeline'])['affected']:
            raise ValueError('Confirme a invalidação dos resultados antes de salvar esta alteração.')
        user = self.store.user(token)
        stages = [execution_stage(stage,'curated') for stage in project['pipeline']]
        from .execution_order import ordered
        validate_pipeline(stages)
        order=ordered(stages,self.store.execution_order(token,project_id)['order'])
        by_id = {stage['id']:stage for stage in stages}
        if not stages:
            raise ValueError('Adicione uma etapa antes de executar.')
        if stage_ids is not None:
            if not isinstance(stage_ids,(list,tuple,set)) or not stage_ids or any(not isinstance(i,str) for i in stage_ids):
                raise ValueError('Selecione pelo menos uma etapa para executar.')
            requested = set(stage_ids)
            if not requested.issubset(by_id):
                raise ValueError('Etapa inexistente.')
            # Execute selected stages and all required ancestors.
            while True:
                expanded = set(requested)
                for stage_id in requested:
                    stage = by_id[stage_id]
                    expanded.update(stage_dependencies(stage))
                if expanded == requested:
                    break
                requested = expanded
            stages = [by_id[i] for i in order if i in requested]
        else:
            stages = [by_id[i] for i in order]
        if not any(stage.get('enabled',True) for stage in stages):
            raise ValueError('Ative pelo menos um bloco antes de executar.')
        for stage in stages:
            if not stage.get('enabled',True):
                continue
            sources = stage_dependencies(stage)
            if any(not by_id[source].get('enabled',True) for source in sources):
                raise ValueError('Uma etapa ativa depende de uma etapa desativada.')
            try:
                self._validate_parameters(project_id, stage, partial=True)
            except (ValueError,FileNotFoundError) as exc:
                raise StageAdjustment(f'O bloco “{stage["name"]}” precisa de ajustes: {exc}',stage) from None
            if stage['operation'] == 'import_results' or stage.get('provided_results'):
                names = set()
                params=stage.get('provided_results') or stage['parameters']
                paths=[];typed_paths=[]
                for asset in params.get('asset_ids',[]):
                    path = self.store.asset_path(token,project_id,asset)
                    paths.append(path)
                    typed_paths.append((asset,path))
                    if not path.is_file():
                        raise StageAdjustment(f'O bloco “{stage["name"]}” contém um arquivo indisponível. Envie-o novamente.',stage)
                    if path.name in names:
                        raise StageAdjustment(f'O bloco “{stage["name"]}” contém arquivos com o mesmo nome. Renomeie um deles antes de importar.',stage)
                    names.add(path.name)
                from .input_validation import validate_bundle
                if stage['operation']=='import_results':
                    from .import_inputs import validate_import_files
                    validate_import_files(typed_paths,params)
                else:validate_bundle(paths,params['kind'],stage['operation'])
            for group in ({} if stage.get('provided_results') else stage.get('bindings',{})).values():
              for binding in input_sources(group):
                if 'asset' in binding:
                    if not self.store.asset_path(token,project_id,binding['asset']).is_file():
                        raise StageAdjustment(f'A entrada do bloco “{stage["name"]}” está indisponível. Envie o arquivo novamente.',stage)
        run_id = uuid4().hex
        snapshot = [{'id':stage['id'],'name':stage['name'],'operation':stage['operation'],'project_stage':True,
                     'status':'queued' if stage.get('enabled',True) else 'skipped','configuration':stage,'artifacts':[],
                     'input_mode':'curated', 'reuse_results':reuse_results, 'requires_curation':
                         requires_curation(stage)}
                    for stage in stages]
        # Forcing a block forces what depends on it: its result is produced
        # again, so a descendant that reused the previous one would be stale.
        from .execution_plan import attach,descendants
        bypassed=set(bypass or ())&by_id.keys()
        requested_force=set(forced or ())&by_id.keys()
        no_reuse=bypassed|requested_force|descendants(stages,requested_force)
        # The plan is persisted with the run, so what was predicted stays
        # readable beside what the execution actually decided.
        try:
            attach(snapshot,self.execution_preview(token,project_id,stage_ids=stage_ids,
                bypass=bypassed,forced=requested_force)['plan'])
        except (ValueError,KeyError,TypeError,LookupError,OSError):
            # A preview is an explanation, never a precondition for running.
            pass
        with self._lock:
            if self._closed:
                raise RuntimeError('A aplicação está sendo encerrada.')
            if len(self._active) >= 20:
                raise ValueError('A fila de execução está cheia. Tente novamente após a conclusão de uma execução.')
            with self.store.connect() as db:
                db.execute('BEGIN IMMEDIATE')
                # Project deletion and collaboration changes can happen while
                # validating files. Recheck before registering this execution.
                self.store._require_user(user['id'],project_id,'editor')
                if db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running','awaiting_input')", (project_id,)).fetchone():
                    raise ValueError('Este projeto já tem uma execução ativa.')
                db.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,NULL)',
                           (run_id,project_id,user['id'],'queued',json.dumps(snapshot),time.time(),time.time()))
            event = threading.Event()
            self._active[run_id] = {'event': event, 'manager': None, 'job_id': None, 'reuse_results': reuse_results,
                'stages':snapshot,'pause_event':threading.Event(),'no_reuse':no_reuse}
            try:
                # Read the small accepted snapshot before the worker can replace
                # it with hundreds of MB of reused producer descriptors.
                submitted=self.store.get_run(token,run_id)
                self._executor.submit(self._run, run_id, project_id, user['id'], snapshot)
            except Exception:
                self._update(run_id,'failed',snapshot,'Não foi possível iniciar a execução.')
                self._active.pop(run_id,None)
                raise
        return submitted

    def _runtime_parameters(self, stage):
        params=dict(stage['parameters'])
        if stage['operation']=='dynamics_dock6':
            for internal in ('md_inputs','md_seed_path'):params.pop(internal,None)
            params['md_cache_epoch']=stage.get('result_cache_epoch','')
        if stage['operation'] in ('docking_dock6','dynamics_dock6') or stage['operation']=='redocking' and params.get('redocking_engine','vina')=='dock6':
            if self.dock6_path is not None:
                params['dock6_app_path']=str(self.dock6_path)
            elif not params.get('dock6_app_path'):
                raise ValueError('Instalação DOCK6 não encontrada. Configure --dock6-path ou BIOMOL_DOCK6_ROOT com a pasta que contém bin/ e parameters/.')
            if stage['operation']=='docking_dock6':
                ligand=(params.get('preparation_options') or {}).get('ligand',{})
                params['charge_type']=ligand.get('charge_type',params.get('charge_type') or 'gas')
        if stage['operation'] in ('docking_gnina','gnina_rescoring'):
            # Unlike DOCK6, an absent GNINA is not an error here: the engine is
            # optional and the wrapper already reports its absence with the
            # installation hint. What this does is make the host's own binary
            # the one that runs, whatever the stage carries.
            # `gnina_executable` already searched the PATH and the usual build
            # directories, so None here means there is no engine on this host at
            # all. A path the project carries is then left in place for the
            # validator to refuse by name, rather than dropped: silently running
            # whatever a project named is the one outcome to rule out.
            if self.gnina_path is not None:
                params['gnina_path']=str(self.gnina_path)
        return params

    def _validate_parameters(self, project_id, stage, partial=False, cache_only=False):
        if stage.get('provided_results'):
            return
        params = self._runtime_parameters(stage)
        operation = stage['operation']
        for field,value in params.items():
            if field in PATH_FIELDS | {'dock6_app_path'} and value is not None and not isinstance(value,str):
                raise ValueError(LABELS.get(field,field) + ' deve indicar uma pasta do projeto.')
        if operation == 'import_results':
            if set(params) - {'kind','asset_ids','target','asset_types'} or not params.get('asset_ids'):
                raise ValueError('Selecione arquivos para a etapa de importação.')
            if not isinstance(params['asset_ids'],list) or any(not isinstance(asset,str) or not re.fullmatch('[a-f0-9]{32}',asset) for asset in params['asset_ids']):
                raise ValueError('Selecione arquivos válidos para a etapa de importação.')
            from .import_inputs import validate_types
            validate_types(params)
        else:
            supplied = dict(params)
            for field in stage.get('bindings',{}):
                supplied[field] = 'pending-input'
            if operation == 'consensus' and not supplied.get('base_input_path') and supplied.get('base_vina_path'):
                supplied['base_input_path'] = supplied['base_vina_path']
            if partial:
                required = set(OPERATIONS[operation].required)
                if operation == 'expand_similar_compounds':
                    required.add('base_input_path')
                if operation=='retrieve_pubchem' and params.get('reference_source','compounds')=='compounds':
                    required.add('base_input_path')
                fallback = None
                if params.get('base_input_path'):
                    candidate = Path(params['base_input_path'])
                    fallback = self.store.scoped_path(project_id,candidate if candidate.is_absolute() else self.store.project_dir(project_id) / candidate)
                if operation == 'graphs' and not any(supplied.get(k) for k in ('similarity_path','graph_inputs')):
                    raise ValueError('Conecte um bloco Calcular similaridade ou forneça um CSV externo com source,target,value para gerar os grafos.')
                if operation == 'consensus':
                    # A consensus needs two ranking sources, not two particular
                    # ones: Vina with GNINA, or DOCK6 with GNINA, is a consensus
                    # too. Each engine counts when its port is connected or when
                    # its folder sits beside the campaign the block was given.
                    engines = {'base_vina_path':'Vina','base_dock6_path':'Dock6','base_gnina_path':'Gnina'}
                    available = {field for field,folder in engines.items()
                                 if supplied.get(field) or (fallback and (fallback/folder).is_dir())}
                    if len(available) < 2:
                        # Name the two the campaign has always had, so a block
                        # with nothing connected still reads as instructions.
                        required.update({'base_vina_path','base_dock6_path'}-available)
                missing = {field for field in required if not supplied.get(field)}
                if missing:
                    raise ValueError('Conecte um bloco de origem ou selecione seus arquivos em: ' +
                                     ', '.join(LABELS.get(field,field) for field in sorted(missing)))
            # Connected inputs are curated after retrieval; execution validates the selected pairs.
            validate_operation(operation,supplied,defer_redocking_selection=partial and bool(stage.get('bindings',{})),
                               defer_pubchem_selection=partial and bool(stage.get('bindings',{})))
        for field,value in params.items():
            if field == 'target' and operation == 'import_results' and (not isinstance(value,str) or not re.fullmatch('[A-Za-z0-9_-]{1,80}',value)):
                raise ValueError('O nome da pasta do alvo deve conter apenas letras, números, _ e -.')
            if field=='target' and (not isinstance(value,str) or not re.fullmatch('[A-Za-z0-9 _-]{1,80}',value)):
                raise ValueError('Use letras, números, espaço, _ ou - no nome da pasta do alvo.')
            if field in PATH_FIELDS and value:
                path = Path(value)
                path = self.store.scoped_path(project_id,path if path.is_absolute() else self.store.project_dir(project_id) / path)
                if not path.is_dir() and not (operation=='dynamics_dock6' and path.is_file()):
                    raise ValueError('A pasta de ' + LABELS.get(field,field).lower() + ' não está disponível. Escolha uma entrada do projeto.')
            if field == 'dock6_app_path' and value:
                if partial or cache_only:
                    continue
                if self.dock6_path is None or Path(value).resolve() != self.dock6_path:
                    raise AccessDenied('Use a instalação DOCK6 configurada pelo administrador.')
            if field == 'gnina_path' and value:
                if partial or cache_only:
                    continue
                if self.gnina_path is None or Path(value).resolve() != self.gnina_path:
                    raise AccessDenied('Use a instalação do GNINA configurada pelo administrador.')
            if field in ('filename','input_file','mol_filename') and value:
                if not isinstance(value,str) or Path(value).name != value or '\\' in value or any(c in value for c in '\n\r\x00'):
                    raise ValueError('O nome do arquivo deve pertencer à entrada selecionada.')
            if field == 'files' and value:
                if not isinstance(value,list) or not all(isinstance(v,str) and Path(v).name == v and '\\' not in v for v in value):
                    raise ValueError('Informe apenas nomes de arquivos da entrada selecionada.')
            if field in ENUMS and value is not None and value not in ENUMS[field]:
                raise ValueError('Valor inválido para ' + field)
            if field in ('pdb_code','pdb_codes') and value:
                if not isinstance(value,(list,tuple)):
                    raise ValueError('Informe os registros PDB como uma lista JSON.')
                records = value if isinstance(value[0],(list,tuple)) else [value]
                for record in records:
                    if len(record) < 4 or any(not re.fullmatch('[A-Za-z0-9_.+-]{1,40}',str(item)) for item in record[:4]):
                        raise ValueError('Use registros PDB com identificador, ligante, número de resíduo e cadeia.')

    def _update(self, run_id, status, stages, error=None):
        from .artifacts import index_run
        signature=tuple((item['id'],tuple(item.get('artifacts',[])),
            tuple(item.get('artifact_manifest',{}).items()),
            tuple((batch.get('cache_key'),batch.get('reused_from_run')) for batch in item.get('batches',[])),
            json.dumps(item.get('input_files',{}),sort_keys=True),
            json.dumps(item.get('input_manifest',{}),sort_keys=True)) for item in stages)
        # Everything a reader needs from the authoritative column except the
        # progress of the block that is running right now.
        state=(status,error,tuple((item['id'],item['status'],item.get('log_path'),item.get('job_id'),
            item.get('started_at'),item.get('finished_at'),item.get('error'),item.get('skip_reason'),
            item.get('pause_reason'),item.get('pause_requested')) for item in stages))
        indexed=getattr(self,'_indexed_run_signatures',{})
        changed=indexed.get(run_id)!=signature
        states=getattr(self,'_run_state_signatures',{})
        updates=getattr(self,'_run_update_times',{})
        previous=updates.get(run_id)
        if not changed and status=='running' and previous and previous[1]=='running' and time.monotonic()-previous[0]<2:
            return
        if changed:
            with self.store.connect() as db:
                prior=db.execute('SELECT project_id FROM runs WHERE id=?',(run_id,)).fetchone()
                assets=[dict(row) for row in db.execute('SELECT id,name,path FROM assets WHERE project_id=?',(prior['project_id'],))] if prior else []
            index_run(stages,run_id,assets)
        with self.store.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            prior=db.execute('SELECT id,project_id,user_id,status FROM runs WHERE id=?',(run_id,)).fetchone()
            if prior and changed:
                from .artifact_registry import register_run
                register_run(db,prior['project_id'],run_id,stages)
            # A progress tick carries a message and a counter.  SQLite rewrites
            # a whole row for any column of it, and this row holds a descriptor
            # of every file the run produced: a docking block used to rewrite
            # hundreds of megabytes every two seconds just to advance a
            # counter.  The read model's status overlay publishes the tick; the
            # row itself is rewritten whenever the results or the state of the
            # run really change.
            durable=changed or prior is None or state!=states.get(run_id) or status!=prior['status']
            if durable:
                db.execute('UPDATE runs SET status=?,stages=?,updated=?,error=? WHERE id=?',
                           (status,json.dumps(stages),time.time(),error,run_id))
            else:
                # The trigger that publishes a new read revision watches the
                # stages column; the tick announces itself instead.
                db.execute('''INSERT INTO result_read_versions VALUES (?,1)
                    ON CONFLICT(run_id) DO UPDATE SET revision=revision+1''',(run_id,))
            from .result_catalog import store_snapshot
            store_snapshot(db,run_id,stages,unchanged=not changed)
            audit=prior if prior and prior['status'] in ACTIVE_RUNS and status not in ACTIVE_RUNS else None
        if audit is not None:
            # Before the audit, so the snapshot it records describes the state
            # the results are actually in.
            if status=='succeeded':self._adopt_published(audit['project_id'],run_id)
            self._audit_execution(audit,run_id,status,stages)
        indexed[run_id]=signature
        self._indexed_run_signatures=indexed
        states[run_id]=state
        self._run_state_signatures=states
        updates[run_id]=(time.monotonic(),status)
        self._run_update_times=updates

    def _adopt_published(self, project_id, run_id):
        """Bring the results this run published under management (ADR-013).

        Adoption is by link: the published path and the object in the project's
        store become two names of one read-only inode.  A run that wrote the
        same bytes into more than one stage folder therefore pays for them
        once -- in the reference workspace's large project, 19,920 of the
        25,154 repeated contents are repeats inside a single run -- and
        ``content_objects.storage_ref`` stops being null, which it was for
        every one of its 34,762 rows.

        It runs after the state is committed and outside the transaction,
        because confirming each digest in place reads the file, and that is not
        work to hold an exclusive transaction open for.  Only a run that
        succeeded is adopted: the leftovers of one that failed or was cancelled
        are what ADR-010 classifies and removes, and freezing them read-only
        would help nobody.

        The contract is not re-checked here.  The stage validated its own
        outputs, adoption still refuses content whose digest does not confirm,
        and ``resolve(validate=True)`` checks the contract on read.

        The run's checkpoint stores are offered as donors (#40): a result the
        engine's cache already holds is adopted by borrowing that inode instead
        of becoming a second copy of it.  This is the one moment where that is
        sound -- the file is a result, and adoption makes it read-only anyway.
        """
        from .artifact_manager import ArtifactManager,checkpoint_stores
        query=('SELECT DISTINCT occurrence_id FROM artifact_instances '
               'WHERE project_id=? AND indexed_run_id=?')
        try:
            with self.store.connect() as db:
                occurrences=[row[0] for row in db.execute(query,(project_id,run_id))]
            if not occurrences:return
            donors=checkpoint_stores(self.store.project_dir(project_id)/'.biomolexplorer/cache')
            result=ArtifactManager(self.store,project_id,donors=donors).publish(occurrences,validate=False)
            if result['refused']:
                get_logger('backend').warning('Could not bring %d published results under management',
                    len(result['refused']),extra={'event':'run.adoption_refused','run_id':run_id,
                    'project_id':project_id,'refused':len(result['refused']),
                    'registered':len(result['registered'])})
        except Exception as exc:
            # The results and their state are already persisted, and the bytes
            # are where the run left them: a storage problem must not turn a
            # finished execution into a failed one.
            get_logger('backend').exception('Could not bring the published results under management: %s',exc,
                extra={'event':'run.adoption_failed','run_id':run_id,'project_id':project_id,
                       **diagnose_exception(exc)})

    def _audit_execution(self, prior, run_id, status, stages):
        """Record the finished execution in the history, after it is visible.

        The snapshot walks every file of the project, hashes the new ones and
        serializes the whole execution history.  Holding the write transaction
        of the final state open for that work kept the run reported as running
        for a minute after its last block had already finished, and blocked
        every reader of the project in the meantime.  The state is committed
        first; the audit follows in its own transaction.
        """
        from .project_state import record
        try:
            with self.store.connect() as db:
                db.execute('BEGIN IMMEDIATE')
                last=db.execute('SELECT id FROM project_history WHERE project_id=? ORDER BY created DESC LIMIT 1',(prior['project_id'],)).fetchone()
                # The state before this run finished is the previous event's
                # ``after``, and this records which one it is instead of copying
                # it.  Until #41 only runs of the heavy operations did that;
                # every other run read that same snapshot and wrote it out
                # again inline, which is the same content at a different price:
                # 456 B in six events of the reference workspace's large
                # project against 8.54 GB in sixteen.
                before={'_snapshot_reference':last['id'],'side':'after'} if last else None
                record(self.store,db,prior['project_id'],prior['user_id'],'execution',
                       f'Execução {run_id[:8]}: {status}',before)
        except Exception as exc:
            # The results and their state are already persisted: a failed audit
            # must not turn a finished execution into a failed one.
            get_logger('backend').exception('Could not record the finished execution in the history: %s',exc,
                extra={'event':'run.audit_failed','run_id':run_id,'project_id':prior['project_id'],**diagnose_exception(exc)})

    def _docking_sources(self, project_id, refs, results, engine=None):
        from .input_validation import columns
        from .docking_data import result_tables
        selected=[];available=[]
        for ref in refs:
            if 'asset' in ref:
                with self.store.connect() as db:
                    assets={row['id']:self.store.scoped_path(project_id,row['path']) for row in
                            db.execute('SELECT id,path FROM assets WHERE project_id=?',(project_id,))}
                if ref['asset'] not in assets:raise AccessDenied('Arquivo não autorizado.')
                selected.append(assets[ref['asset']]);available.extend(assets.values());continue
            files=[self.store.scoped_path(project_id,p) for p in
                   (ref.get('_resolved_paths') or results.get(ref['stage'],[]))]
            companions=[self.store.scoped_path(project_id,p) for p in
                        (ref.get('_bundle_paths') or results.get(ref['stage'],[]))]
            available.extend(companions);selector=ref.get('selector','auto')
            if ref.get('artifact_id'):
                from .artifacts import validate_reference
                matches=[Path(validate_reference(ref,files))]
            elif selector!='auto':
                matches=[p for p in files if matches_selector(p,selector)]
                if len(matches)!=1:raise ValueError('Selecione um caminho de arquivo específico para esta entrada.')
            else:
                matches=[p for p in files if p.suffix=='.csv' and
                         ({'molecule_chembl_id','score'} if engine else {'molecule_chembl_id','canonical_smiles'})<=columns(p)]
                if matches:
                    from .selection_views import carries_group,group_filter
                    if group_filter(ref.get('selection')):
                        # Only the full-graph table records each compound's
                        # component; the convenience union of MCCs does not.
                        grouped=[p for p in matches if carries_group(p,ref['selection'])]
                        if not grouped:raise ValueError('Este resultado não registra o componente de cada composto. Selecione a tabela do grafo completo.')
                        matches=grouped
                    matches.sort(key=lambda p:(p.name not in ('docking_results.csv','compounds.csv','molecules.csv'),len(p.parts),p.name))
                    summaries=[p for p in matches if p.name=='docking_results.csv']
                    canonical=[p for p in matches if p.name=='compounds.csv']
                    matches=result_tables(summaries) if summaries else canonical or matches[:1]
                else:
                    matches=[p for p in files if (p.suffix=='.pdbqt' if engine=='vina' else p.name.endswith('_scored.mol2') if engine=='dock6'
                        else p.suffix in ('.sdf','.mol2','.pdbqt') and not '.dockprep.' in p.name)]
            selected.extend(matches)
        if not selected:raise ValueError('Selecione ao menos um arquivo molecular compatível com esta entrada.')
        # Older native runs omitted footprint PDFs from their artifact manifest.
        # Recover only the attachment declared by an authorized source table,
        # inside that table's own output directory.
        if engine=='dock6':
            from .docking_data import read_compounds
            for table in selected:
                if table.suffix.lower()!='.csv':continue
                for row in read_compounds(table):
                    value=row.get('footprint_file')
                    if not value:continue
                    candidate=(Path(value) if Path(value).is_absolute() else table.parent/value).resolve()
                    if candidate.is_relative_to(table.parent.resolve()) and candidate.suffix.lower()=='.pdf' and candidate.is_file():
                        available.append(self.store.scoped_path(project_id,candidate))
        return list(dict.fromkeys(selected)),list(dict.fromkeys(available))

    def _docking_destination(self, project_id, stage, field, available, directory):
        from .project_state import digest
        import hashlib
        key=hashlib.sha256(json.dumps([(str(p),digest(p)) for p in available if p.is_file()]+
            [stage['operation'],field,stage.get('bindings',{}).get(field)],sort_keys=True).encode()).hexdigest()
        return (directory or self.store.project_dir(project_id)/'.input-cache'/key)/field

    @staticmethod
    def _filtered_sources(files, selection, view_root):
        """Reduce authorized sources to a selection, as a cached read-only view."""
        if not selection:return files
        from .selection_views import csv_view,path_matches
        chosen=[csv_view(Path(p),selection,view_root) if Path(p).suffix.lower()=='.csv' else Path(p)
                for p in files if Path(p).suffix.lower()=='.csv' or path_matches(p,selection)]
        if not chosen:raise ValueError('A seleção não corresponde a nenhuma entidade disponível na origem.')
        return chosen

    def _materialize_docking_compounds(self, project_id, stage, field, refs, results, directory):
        selected=[];available=[];selections=[]
        view_root=(directory or self.store.project_dir(project_id)/'.input-cache')/'selections'
        for ref in refs:
            files,companions=self._docking_sources(project_id,[ref],results)
            # A scientific selection — a graph component, for instance — used to
            # be dropped here, so docking received the whole upstream table.
            files=self._filtered_sources(files,ref.get('selection'),view_root)
            selections.append((ref,files,companions))
            selected.extend(files);available.extend(companions)
        # Receptor-independent normalized tables are shared by all combinations.
        # Pose-bearing inputs keep the original path-preserving materialization.
        pose_fields={'conformer_file','pose_file','vina_pose','dock6_pose','gnina_pose','prepared_pdbqt','prepared_mol2'}
        from .input_validation import columns
        plain=all(Path(p).suffix.lower()=='.csv' and not columns(p)&pose_fields for p in selected)
        if plain:
            from .calculation_cache import CalculationCache,identity,copy_artifact
            from .stage_cache import file_digest,implementation_digest
            from rdkit import rdBase
            root=self.store.project_dir(project_id)/'.input-cache'
            cache=CalculationCache('docking-compound-tables',root)
            def source_state():
                # A selection already shows up here as the path of its own cached
                # view, so the key separates two components of one table.
                return [(str(p),file_digest(p),ref.get('compound_id')) for ref,files,_ in selections for p in files]
            contents=source_state()
            key=identity(['normalized-compounds-v1',implementation_digest(),rdBase.rdkitVersion,contents])
            normalized=root/'docking-compounds'/key/'compounds.csv'
            with cache.locked(key):
                if cache.restore(key,{'table':normalized}) is None:
                    from tempfile import TemporaryDirectory
                    with TemporaryDirectory(prefix='docking-table-',dir=root) as work:
                        ready=self._write_docking_compounds(selections,Path(work))
                        if source_state()!=contents:
                            raise ValueError('Os resultados foram alterados. Revise a confirmação antes de salvar.')
                        copy_artifact(ready,normalized)
                        cache.remember(key,{'table':normalized})
                if source_state()!=contents:
                    raise ValueError('Os resultados foram alterados. Revise a confirmação antes de salvar.')
            destination=Path(directory)/field if directory is not None else normalized.parent
            if destination!=normalized.parent:copy_artifact(normalized,destination/'compounds.csv')
            return destination,'compounds',list(dict.fromkeys(selected))
        selected=list(dict.fromkeys(selected));available=list(dict.fromkeys(available))
        destination=self._docking_destination(project_id,stage,field,available,directory)
        receptors=set()
        if stage['operation']=='docking_dock6':
            from .docking_inputs import prepared_receptor
            from .artifact_naming import native_name
            for ref in input_sources(stage.get('bindings',{}).get('base_input_path',{})):
                paths=([ref['selector']] if ref.get('selector','auto')!='auto' else
                       ref.get('_resolved_paths') or results.get(ref.get('stage'),[]))
                receptors.update(native_name(p).split('.dockprep.',1)[0] for p in paths if prepared_receptor(p))
        path=self._write_docking_compounds(selections,destination,by_receptor=stage['operation']=='docking_dock6',receptors=receptors)
        return destination,path.stem,selected

    @staticmethod
    def _write_docking_compounds(selections,destination,*,by_receptor=False,receptors=()):
        from .docking_data import input_records,copy_input_records
        from .molecule_quality import sanitize_csv
        best={}
        for ref,files,companions in selections:
            records=input_records(files,companions)
            if ref.get('compound_id'):
                records=[r for r in records if r['molecule_chembl_id']==ref['compound_id']]
                if not records:raise ValueError('O composto selecionado não está no arquivo de entrada do docking.')
            for row in records:
                if receptors and row.get('receptor_id') and row['receptor_id'] not in receptors:continue
                code=row['molecule_chembl_id'];value=row.get('score')
                score=float(value) if value not in (None,'') else float('inf')
                identity=(row.get('receptor_id',''),code) if by_receptor and (row.get('conformer_file') or row.get('pose_file')) else ('',code)
                previous=best.get(identity);old=previous.get('score') if previous else None
                if previous is None or score<(float(old) if old not in (None,'') else float('inf')):best[identity]=row
        path=copy_input_records(list(best.values()),destination)
        sanitize_csv(path,path)
        return path

    def _materialize_scores(self, project_id, stage, field, refs, results, directory):
        from .docking_data import score_input_records,copy_input_records
        engine='dock6' if field=='base_dock6_path' else 'gnina' if field=='base_gnina_path' else 'vina'
        selected,available=self._docking_sources(project_id,refs,results,engine)
        rows=score_input_records(selected,available,engine)
        if stage['operation']=='consensus':
            from .consensus_io import materialize_scores
            from .calculation_cache import identity
            # A supplied run directory already isolates this materialization.
            # Unrelated producer poses must not be hashed or copied here.
            key=identity([str(p) for p in selected]+[stage['id'],field])
            destination=(directory or self.store.project_dir(project_id)/'.input-cache'/key)/field
            materialize_scores(rows,selected,destination)
            return destination,None,selected
        destination=self._docking_destination(project_id,stage,field,available,directory)
        path=copy_input_records(rows,destination);path.rename(destination/'docking_results.csv')
        return destination,None,selected

    def _input_store(self, project_id, directory):
        """The store the input views of a project reference instead of copying.

        A selected structure is copied into one input view per combination that
        uses it: #40 measured 1,995.1 MB of ``.input-cache`` holding 439.2 MB of
        distinct content.  The bytes enter a store once and each view is a hard
        link to the read-only object, so a view costs no bytes and an engine
        that writes over its own input is refused by the kernel instead of
        corrupting what another combination is reading.

        The store lives inside ``.input-cache``, not in the project's artifact
        store: the cache stays the one removable unit that ``clear_results``,
        ``lifecycle`` and ``project_archive`` already treat it as, and no object
        of the catalog's store is referenced by something the catalog does not
        know.  A supplied run directory already isolates its materialization and
        is left as it was, and with reuse refused the previous copy is made.
        """
        if directory is not None or os.environ.get('BIOMOL_REUSE_RESULTS')=='0':return None
        from .content_store import ContentStore
        from .project_state import INPUT_OBJECTS
        return ContentStore(self.store.project_dir(project_id)/'.input-cache'/INPUT_OBJECTS)

    @staticmethod
    def _materialize_view(store,source,target):
        """Put the bytes of ``source`` at ``target`` for a consumer to read."""
        if store is not None:
            try:
                store.materialize(store.put(source),target,'shared',verify=False)
                return
            except (OSError,ValueError):
                # An empty or unreadable source was copied before this existed
                # and is refused by the store; the caller's validation decides.
                pass
        copy_out(source,target)

    def _materialize_inputs(self, project_id, stage, field, refs, results, directory=None):
        from .input_validation import columns, merge_csv, validate_file
        from .docking_inputs import target_input, prepared_receptor, preferred_receptors
        from .project_state import digest
        import hashlib
        operation=stage['operation']
        receptor_only=target_input(stage,field)
        if field=='base_selected_mols' and operation in ('docking_vina','docking_dock6','docking_gnina','prepare_structures'):
            return self._materialize_docking_compounds(project_id,stage,field,refs,results,directory)
        if field in ('base_vina_path','base_dock6_path','base_gnina_path') or operation=='consensus' and field=='base_input_path':
            return self._materialize_scores(project_id,stage,field,refs,results,directory)
        kind=('similarity' if field=='similarity_path' else 'fingerprints' if operation=='similarity' else
              'vina' if field=='base_vina_path' or operation=='consensus' and field=='base_input_path' else 'dock6' if field=='base_dock6_path' else 'gnina_docking' if field=='base_gnina_path' else
              'compounds' if field=='base_selected_mols' or operation in ('admet','fingerprints','graphs','retrieve_pubchem','expand_similar_compounds') else
              'other' if operation=='retrieve_zinc' else 'prepared_structures' if operation in ('docking_vina','docking_dock6','docking_gnina') and stage['parameters'].get('receptor_prepared',True) or operation=='prepare_structures' and stage['parameters'].get('receptor_prepared',False)
              or operation=='redocking' and not stage['parameters'].get('prepare_complex',True) else 'structures')
        required={'compounds':{'canonical_smiles'},'fingerprints':{'fingerprint','molecule_chembl_id'},'similarity':{'source','target','value'}}
        selected=[]
        for ref in refs:
            start=len(selected)
            if 'asset' in ref:
                with self.store.connect() as db:
                    asset=db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,ref['asset'])).fetchone()
                if asset is None:raise AccessDenied('Arquivo não autorizado.')
                asset_path=self.store.scoped_path(project_id,asset['path'])
                if receptor_only and not prepared_receptor(asset_path):
                    raise ValueError('Selecione um receptor preparado para o alvo do docking.')
                selected.append(asset_path)
                continue
            upstream=ref.get('_resolved_paths') or results.get(ref['stage'])
            if not upstream:raise ValueError('A origem desta entrada não possui resultados disponíveis.')
            selector=ref.get('selector','auto')
            if selector!='auto':
                if receptor_only and not prepared_receptor(selector):
                    raise ValueError('Selecione um receptor preparado para o alvo do docking.')
                folder=select_input(upstream,field,selector)
                selected.append(next(Path(p) for p in upstream if Path(p).parent==folder and Path(p).name==Path(selector).name))
            elif kind in required:
                matching=[Path(p) for p in upstream if Path(p).suffix.lower()=='.csv' and required[kind].issubset(columns(p))]
                from .selection_views import carries_group,group_filter
                if group_filter(ref.get('selection')):
                    # The convenience union of MCCs has no component column, and
                    # it sorts first; a component selection needs the full graph.
                    grouped=[p for p in matching if carries_group(p,ref['selection'])]
                    if not grouped:raise ValueError('Este resultado não registra o componente de cada composto. Selecione a tabela do grafo completo.')
                    matching=grouped
                matching.sort(key=lambda p:(p.name!='compounds.csv',p.name!='molecules.csv',bool(re.search(r'_(BBB|HIA)',p.stem)),len(p.parts)))
                if not matching:raise ValueError('A origem não possui um arquivo compatível. Selecione o resultado nas configurações do bloco.')
                selected.extend(matching if stage.get('_process_all_inputs') else matching[:1])
            else:
                from .zinc_retrieval import LIST_SUFFIXES
                allowed={'structures':{'.pdb'},'prepared_structures':{'.pdb','.pdbqt','.mol2'},
                         'vina':{'.pdbqt'},'dock6':{'.mol2'},'other':LIST_SUFFIXES}[kind]
                candidates=[Path(p) for p in upstream if Path(p).suffix.lower() in allowed]
                if receptor_only:candidates=preferred_receptors(p for p in candidates if prepared_receptor(p))
                if kind=='prepared_structures' and any(p.parent.name=='Prepared' for p in candidates):
                    candidates=[p for p in candidates if p.parent.name=='Prepared']
                if kind=='structures':
                    candidates=[p for p in candidates if p.name.count('.')==1]
                selected.extend(candidates)
            selection=ref.get('selection')
            if selection:
                from .selection_views import csv_view,path_matches
                view_root=(directory or self.store.project_dir(project_id)/'.input-cache')/'selections'
                chosen=[]
                for candidate in selected[start:]:
                    if candidate.suffix.lower()=='.csv':
                        chosen.append(csv_view(candidate,selection,view_root))
                    elif path_matches(candidate,selection):chosen.append(candidate)
                selected[start:]=chosen
                if not chosen:
                    raise ValueError('A seleção não corresponde a nenhuma entidade disponível na origem.')
            if kind in ('structures','prepared_structures'):
                chosen=selected[start:]
                files=[Path(p) for p in (ref.get('_bundle_paths') or upstream)]
                folders={p.parent for p in chosen}
                if kind=='prepared_structures':folders|={p.parent.parent for p in chosen if p.parent.name=='Prepared'}
                metadata=[p for p in files if p.parent in folders and p.name in ('pdb_codes.csv','centers.csv')]
                if selection:
                    from .selection_views import csv_view
                    metadata=[csv_view(p,selection,view_root) if p.name=='pdb_codes.csv' else p for p in metadata]
                selected.extend(metadata)
                if kind=='prepared_structures':
                    receptors={p.name.split('.',1)[0] for p in chosen if '.dockprep.' in p.name}
                    ligands=set()
                    for metadata in (p for p in files if not receptor_only and p.parent in folders and p.name=='pdb_codes.csv'):
                        with metadata.open(encoding='utf-8-sig',newline='') as stream:
                            for record in csv.DictReader(stream):
                                if f"{record.get('PDB_CODE')}_{record.get('CHAIN')}" in receptors:
                                    ligands.update((f"{record['PDB_CODE']}_{record['LIGAND']}_{record['RESNUM']}{record['CHAIN']}",
                                        f"{record['PDB_CODE']}_{record['LIGAND']}_{record['RESNUM']}_{record['CHAIN']}"))
                    selected.extend(p for p in files if p.parent in folders and
                        p.suffix.lower() in ('.pdb','.pdbqt','.mol2') and
                        p.name.split('.',1)[0] in receptors|ligands)
                if not any(p.suffix.lower() in ('.pdb','.pdbqt') for p in chosen):
                    data_folders=folders|{folder/'Prepared' for folder in folders} if kind=='prepared_structures' else folders
                    selected.extend(p for p in files if p.parent in data_folders and p.suffix.lower() in ('.pdb','.pdbqt'))
        selected=list(dict.fromkeys(selected))
        if not selected:raise ValueError('Selecione ao menos um arquivo de entrada.')
        for file in selected:validate_file(file,kind,validate_rows=kind not in required)
        key=hashlib.sha256(json.dumps([(str(p),digest(p)) for p in selected]+[(operation,field,stage['parameters'].get('target'))],sort_keys=True).encode()).hexdigest()
        destination=(directory or self.store.project_dir(project_id)/'.input-cache'/key)/field
        destination.mkdir(parents=True,exist_ok=True)
        filename=None
        if kind in required:
            filename=selected[0].name if stage.get('_individual_input') and len(selected)==1 else 'selected_'+kind+'.csv'
            merged=destination/filename
            if not merged.exists():
                from .molecule_quality import QualityReport,merge_clean_csv
                quality=QualityReport(operation)
                merge_clean_csv(selected,merged,kind,quality)
                quality.write(destination)
            if len(selected)==1 and file_digest(merged)==file_digest(selected[0]):
                # A read-only handoff references the original artifact. Only a
                # merge, cleanup or normalization warrants new molecular data.
                merged.unlink()
                return selected[0].parent,selected[0].name,selected
        elif kind=='other':
            filename='selected_urls.txt'
            from .zinc_retrieval import read_download_list
            urls=list(dict.fromkeys(url for p in selected for url in read_download_list(p)))
            (destination/filename).write_text('\n'.join(urls)+'\n',encoding='utf-8')
        else:
            target=stage['parameters'].get('target','MeuAlvo').replace(' ','')
            data=destination/target if kind in ('structures','prepared_structures') else destination
            names={};metadata_sources={}
            views=self._input_store(project_id,directory)
            from .artifact_naming import native_name
            for source in selected:
                filename=native_name(source)
                file=(data/'Prepared' if kind=='prepared_structures' and filename!='pdb_codes.csv' else data)/filename
                if kind in ('structures','prepared_structures') and filename in ('pdb_codes.csv','centers.csv'):
                    metadata_sources.setdefault(file,[]).append(source)
                    continue
                if file in names and digest(source)!=digest(names[file]):raise ValueError('Arquivos de entrada com o mesmo nome possuem conteúdos diferentes. Renomeie-os antes de combinar.')
                names[file]=source;file.parent.mkdir(parents=True,exist_ok=True)
                self._materialize_view(views,source,file)
            for file,paths in metadata_sources.items():
                fields=[];records={};centers={}
                for source in paths:
                    with source.open(encoding='utf-8-sig',newline='') as stream:
                        reader=csv.DictReader(stream)
                        headers=reader.fieldnames or [];rows=list(reader)
                    fields.extend(f for f in headers if f not in fields)
                    if file.name=='centers.csv':
                        for field in headers:
                            values=[r[field] for r in rows]
                            if field in centers and centers[field]!=values:raise ValueError('Centros conflitantes para '+field+'.')
                            centers[field]=values
                    else:
                        for row in rows:
                            key=tuple(row[k] for k in ('PDB_CODE','LIGAND','RESNUM','CHAIN'))
                            old=records.setdefault(key,{})
                            if any(old.get(k) and v and old[k]!=v for k,v in row.items()):
                                raise ValueError('Metadados PDB conflitantes para '+str(key)+'.')
                            old.update({k:v for k,v in row.items() if v})
                file.parent.mkdir(parents=True,exist_ok=True)
                with file.open('w',encoding='utf-8',newline='') as stream:
                    writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
                    writer.writerows([{f:centers[f][i] for f in fields} for i in range(3)] if file.name=='centers.csv' else records.values())
            metadata=data/'pdb_codes.csv'
            if kind in ('structures','prepared_structures') and metadata.exists():
                with metadata.open(encoding='utf-8-sig',newline='') as stream:
                    reader=csv.DictReader(stream);fields=list(reader.fieldnames or []);rows=list(reader)
                filenames={p.name for p in selected}
                if kind=='structures':rows=[r for r in rows if r['PDB_CODE']+'.pdb' in filenames]
                else:rows=[r for r in rows if r.get('STATUS')!='preparation_failed' and any(f'{r["PDB_CODE"]}_{r["CHAIN"]}.dockprep.'+ext in filenames for ext in ('pdbqt','mol2'))]
                if not rows:raise ValueError('Os arquivos selecionados não possuem registros PDB compatíveis nos metadados.')
                with metadata.open('w',encoding='utf-8',newline='') as stream:
                    writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader();writer.writerows(rows)
                centers=data/'Prepared'/'centers.csv'
                if kind=='prepared_structures' and centers.exists():
                    with centers.open(encoding='utf-8-sig',newline='') as stream:
                        reader=csv.DictReader(stream)
                        keys={key for r in rows for key in (f'{r["PDB_CODE"]}_{r["LIGAND"]}_{r["RESNUM"]}{r["CHAIN"]}',
                            f'{r["PDB_CODE"]}_{r["LIGAND"]}_{r["RESNUM"]}_{r["CHAIN"]}')}
                        fields=[f for f in reader.fieldnames or [] if f in keys]
                        coordinates=list(reader)
                    if not fields:raise ValueError('Os centros selecionados não correspondem aos registros PDB.')
                    with centers.open('w',encoding='utf-8',newline='') as stream:
                        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore')
                        writer.writeheader();writer.writerows(coordinates)
        return destination,filename,selected

    def _resolve(self, project_id, user_id, stage, results, input_directory=None, item=None, cache_only=False, pipeline=None,
                 current_run_id=None):
        from .artifacts import validate_reference
        from .artifact_choices import produced_files
        results=dict(results)
        for producer in pipeline or []:
            if producer.get('operation')=='admet' and producer['id'] in results:
                results[producer['id']]=[str(p) for p in produced_files(dict(producer,artifacts=results[producer['id']]))]
        stage=copy.deepcopy(stage)
        if stage['operation'] in ('pose_validation','gnina_rescoring'):
            # Targets, compounds and poses come from the artifact registry and
            # from the published score tables, never from this run's JSON.
            from .pose_inputs import PoseInputs
            params=self._runtime_parameters(stage)
            resolved=PoseInputs(self.store,project_id,pipeline=pipeline).resolve(
                dict(stage,parameters=params),item)
            self._validate_parameters(project_id,dict(stage,parameters=resolved),cache_only=cache_only)
            return resolved
        from .artifact_registry import SemanticArtifactResolver
        if stage['operation']=='dynamics_dock6':
            from .md_semantic import semantic_context
            pipeline=semantic_context(pipeline,results,stage)
        semantic=SemanticArtifactResolver(self.store,project_id,pipeline,results,current_run_id)
        for field,group in stage.get('bindings',{}).items():
            for ref in input_sources(group):
                if 'stage' in ref:
                    files=semantic.resolve(ref);ref['_resolved_paths']=files
                    if field=='base_input_path' and stage['operation'] in (
                            'prepare_structures','redocking','docking_vina','docking_dock6','docking_gnina','dynamics_dock6'):
                        ref['_bundle_paths']=list(dict.fromkeys(results.get(ref['stage'],[])))
                    chosen=validate_reference(ref,files)
                    if not ref.get('artifact_id') and ref.get('selector','auto')!='auto' and chosen is not None and not matches_selector(chosen,ref['selector']):
                        # A legacy selector resolved by translation (triage
                        # I2) is rewritten to the file it named, so every
                        # later per-path match of this execution agrees.
                        ref['selector']=selector_for(chosen,files)
                    if ref.get('artifact_id'):
                        from .artifacts import slot_id,locator
                        ref.update(selector=selector_for(chosen,files),artifact_id=slot_id(ref['stage'],locator(ref['stage'],chosen)))
        params = self._runtime_parameters(stage)
        if stage['operation']=='dynamics_dock6':
            from .md_inputs import MDInputs
            return MDInputs(self.store,project_id,results).resolve(dict(stage,parameters=params),item)
        if stage['operation'] in ('prepare_structures','docking_vina','docking_dock6','docking_gnina'):
            from .docking_inputs import prepared_receptor
            modes=[]
            for ref in input_sources(stage.get('bindings',{}).get('base_input_path',{})):
                if 'stage' in ref:
                    files=ref.get('_resolved_paths') or results.get(ref['stage'],[])
                    selector=ref.get('selector','auto')
                    modes.append(prepared_receptor(selector) if selector!='auto' else any(prepared_receptor(p) for p in files))
                elif 'asset' in ref:
                    with self.store.connect() as db:
                        asset=db.execute('SELECT name FROM assets WHERE project_id=? AND id=?',(project_id,ref['asset'])).fetchone()
                    if asset:modes.append(prepared_receptor(asset[0]))
            if modes:
                if any(modes) and not all(modes):
                    raise ValueError('Use receptores brutos ou preparados em um mesmo bloco de preparação.')
                params['receptor_prepared']=all(modes)
                stage=dict(stage,parameters=dict(stage['parameters'],receptor_prepared=all(modes)))
        if stage.get('_process_all_inputs') and 'base_input_path' in stage.get('bindings',{}):
            if stage['operation']=='prepare_structures':params.pop('pdb_codes',None)
            elif stage['operation'] in ('docking_vina','docking_gnina'):params.pop('pdb_code',None)
        if stage['operation']=='graphs':
            from .graph_inputs import GraphInputs
            if pipeline is None:
                with self.store.connect() as db:
                    row=db.execute('SELECT pipeline FROM projects WHERE id=?',(project_id,)).fetchone()
                pipeline=json.loads(row[0])
            params=GraphInputs(self.store,project_id,pipeline,results).resolve(stage,item)
            entries=params.get('graph_inputs',[])
            if stage.get('input_processing')=='merge' and len(entries)>1:
                if len({(e.get('metric','pronta'),e.get('fingerprint','morgan')) for e in entries})>1:
                    raise ValueError('Mescle apenas similaridades com a mesma métrica e fingerprint.')
                from .stage_cache import file_digest
                import hashlib
                paths=[Path(e['file']) for e in entries]
                key=hashlib.sha256(json.dumps([(str(p),file_digest(p)) for p in paths]).encode()).hexdigest()
                folder=(input_directory or self.store.project_dir(project_id)/'.input-cache'/key)/'similarity_path'
                folder.mkdir(parents=True,exist_ok=True)
                from .input_validation import merge_csv
                merged=merge_csv(paths,folder/'selected_similarity.csv','similarity')
                params['graph_inputs']=[dict(entries[0],file=str(merged),label='Similaridades mescladas',
                    compound_files=list(dict.fromkeys(p for e in entries for p in e['compound_files'])))]
            self._validate_parameters(project_id,dict(stage,parameters=params),cache_only=cache_only)
            return params
        if stage['operation']=='similarity':
            from .fingerprint_selection import generated_kind
            if pipeline is None:
                with self.store.connect() as db:
                    row=db.execute('SELECT pipeline FROM projects WHERE id=?',(project_id,)).fetchone()
                pipeline=json.loads(row[0])
            kind,_=generated_kind(stage,pipeline,results)
            if kind:params['fingerprint']=kind
        if (stage['operation']=='docking_dock6' or stage['operation']=='redocking' and stage['parameters'].get('redocking_engine','vina')=='dock6') and self.dock6_path is not None:
            params['dock6_app_path']=str(self.dock6_path)
        bindings = dict(stage.get('bindings',{}))
        if stage['operation'] == 'consensus' and not params.get('base_input_path') and 'base_input_path' not in bindings:
            if 'base_vina_path' in bindings:
                bindings['base_input_path'] = bindings['base_vina_path']
            elif params.get('base_vina_path'):
                params['base_input_path'] = params['base_vina_path']
        consensus_alias = (stage['operation']=='consensus' and 'base_vina_path' in bindings
                           and bindings.get('base_input_path')==bindings['base_vina_path'])
        for field,group in bindings.items():
            if consensus_alias and field=='base_input_path':
                continue
            refs=input_sources(group)
            if (stage.get('_process_all_inputs') or stage['operation']=='consensus' or
                    field=='base_selected_mols' and stage['operation'] in ('docking_vina','docking_dock6','docking_gnina','prepare_structures') or
                    stage['operation'] in ('retrieve_pubchem','prepare_structures','retrieve_zinc') or
                    len(refs)>1 or any('asset' in ref for ref in refs) or
                    any(ref.get('selector','auto')!='auto' for ref in refs)):
                path,filename,selected=self._materialize_inputs(project_id,stage,field,refs,results,input_directory)
                params[field]=str(path)
                if stage.get('_individual_input') and field=='base_input_path' and stage['operation'] in ('prepare_structures','redocking','docking_vina','docking_dock6','docking_gnina'):
                    raw={p.stem for p in selected if p.suffix.lower() in ('.pdb','.cif','.mmcif') and p.name.count('.')==1}
                    receptors={p.name.split('.',1)[0] for p in selected if '.dockprep.' in p.name}
                    def matches(record):return str(record[0]) in raw or f'{record[0]}_{record[3]}' in receptors
                    metadata=path/params['target'].replace(' ','')/'pdb_codes.csv'
                    records=[]
                    if metadata.exists():
                        with metadata.open(encoding='utf-8-sig',newline='') as stream:
                            records=[[r['PDB_CODE'],r['LIGAND'],int(r['RESNUM']),r['CHAIN'],
                                      float(r.get('RESOLUTION') or 0)] for r in csv.DictReader(stream)]
                    key='pdb_codes' if stage['operation'] in ('prepare_structures','redocking') else 'pdb_code'
                    configured=params.get(key)
                    if configured:
                        configured=configured if isinstance(configured[0],(list,tuple)) else [configured]
                        chosen=[r for r in configured if matches(r)]
                        if not chosen and stage['operation']!='redocking':chosen=[r for r in records if matches(r)]
                        if not chosen:raise ValueError('Os registros PDB configurados não correspondem à estrutura selecionada.')
                        params[key]=chosen if key=='pdb_codes' else chosen[0][:4]
                        if stage['operation']=='redocking':
                            from .redocking_config import pair_key
                            keys={pair_key(r) for r in chosen}
                            params['preparation_pairs']={k:v for k,v in params.get('preparation_pairs',{}).items() if k in keys}
                if filename:
                    if stage['operation'] in ('admet','retrieve_pubchem','expand_similar_compounds'):params['input_file']=filename
                    elif stage['operation']=='retrieve_zinc':params['filename']=filename
                    elif stage['operation']=='similarity':params['filename']=filename
                    elif stage['operation']=='fingerprints':params['files']=[filename]
                    elif field=='base_selected_mols':params['mol_filename']=Path(filename).stem
                if item is not None:item.setdefault('input_files',{})[field]=[str(p) for p in selected]
                continue
            binding=refs[0]
            if 'stage' in binding:
                upstream = binding.get('_resolved_paths') or results.get(binding['stage'])
                if not upstream:
                    raise ValueError('Uma entrada depende de uma etapa desativada ou sem resultados.')
                path = select_input(upstream,field,binding.get('selector','auto'))
                if field=='base_input_path' and stage['operation']=='expand_similar_compounds':
                    original=next((Path(p) for p in upstream if 'ChEMBL' in Path(p).parts),None)
                    if original is None:
                        raise ValueError('A expansão requer uma etapa de recuperação com os downloads ChEMBL originais.')
                    path=Path(*original.parts[:original.parts.index('ChEMBL')])
                if field=='base_input_path' and stage['operation']=='admet' and binding.get('selector','auto')!='auto':
                    params['input_file'] = Path(binding['selector']).name
                if field=='base_input_path' and stage['operation']=='similarity' and binding.get('selector','auto')!='auto':
                    params['filename']=Path(binding['selector']).name
                if field=='base_input_path' and stage['operation']=='fingerprints' and binding.get('selector','auto')!='auto':
                    params['files']=[Path(binding['selector']).name]
            else:
                with self.store.connect() as db:
                    asset = db.execute('SELECT path FROM assets WHERE project_id=? AND id=?', (project_id,binding['asset'])).fetchone()
                if asset is None:
                    raise AccessDenied('Arquivo não autorizado.')
                file = self.store.scoped_path(project_id,asset['path'])
                path = file.parent
                if field == 'base_input_path' and stage['operation'] in ('admet','retrieve_zinc','similarity'):
                    params['input_file' if stage['operation'] == 'admet' else 'filename'] = file.name
                if field=='base_input_path' and stage['operation']=='fingerprints':
                    params['files']=[file.name]
            params[field] = str(self.store.scoped_path(project_id,path))
            if item is not None:
                selected=[p for p in upstream if Path(p).parent==path and (binding.get('selector','auto')=='auto' or Path(p).name==Path(binding['selector']).name)]
                item.setdefault('input_files',{})[field]=selected
            if field=='base_selected_mols' and stage['operation'] in ('docking_vina','docking_dock6','docking_gnina','prepare_structures'):
                selector=binding.get('selector','auto')
                if selector!='auto':
                    params['mol_filename']=Path(selector).stem
                elif 'asset' in binding:
                    params['mol_filename']=file.stem
                elif params.get('mol_filename')=='molecules' and not (path/'molecules.csv').exists():
                    compounds=[p for p in path.glob('*.csv') if {'canonical_smiles','molecule_chembl_id'}.issubset(_csv_columns(p))]
                    compounds.sort(key=lambda p:(p.name!='compounds.csv',bool(re.search(r'_(BBB|HIA)',p.stem)),p.name))
                    if compounds:
                        params['mol_filename']=compounds[0].stem
            if field == 'base_input_path' and stage['operation'] == 'admet' and 'input_file' not in params:
                compounds = [p for p in path.glob('*.csv') if {'canonical_smiles','molecule_chembl_id'}.issubset(_csv_columns(p))]
                compounds.sort(key=lambda p: (p.name not in ('compounds.csv','molecules.csv'),p.name))
                if compounds:
                    params['input_file'] = compounds[0].name
        for field in PATH_FIELDS:
            if params.get(field):
                path = Path(params[field])
                params[field] = str(self.store.scoped_path(project_id,path if path.is_absolute() else self.store.project_dir(project_id) / path))
        if consensus_alias:
            params['base_input_path']=params['base_vina_path']
            if item is not None:
                item.setdefault('input_files',{})['base_input_path']=list(item['input_files']['base_vina_path'])
        self._validate_parameters(project_id,dict(stage,parameters=params),cache_only=cache_only)
        if stage['operation']=='redocking' and not cache_only:
            from .redocking_config import validate_structure_pairs,effective_preparation
            params['preparation_pairs']=effective_preparation(params)
            validate_structure_pairs(Path(params['base_input_path'])/params['target'].replace(' ',''),
                params['pdb_codes'],params.get('preparation_pairs') or {},prepared=not params.get('prepare_complex',True),engine=params.get('redocking_engine','vina'))
        if stage['operation']=='retrieve_zinc':
            from .zinc_retrieval import read_download_list
            read_download_list(Path(params['base_input_path'])/params['filename'])
        return params

    def _import(self, project_id, params, output):
        output.mkdir(parents=True)
        target = params.get('target','MeuAlvo')
        if not re.fullmatch('[A-Za-z0-9_-]{1,80}',target):
            raise ValueError('O nome da pasta do alvo deve conter apenas letras, números, _ e -.')
        from .import_inputs import file_kind,validate_import_files,validate_types
        validate_types(params)
        selected=[]
        for asset_id in params['asset_ids']:
            with self.store.connect() as db:
                asset=db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,asset_id)).fetchone()
            if asset is None:raise AccessDenied('Arquivo não autorizado.')
            selected.append((asset_id,self.store.scoped_path(project_id,asset['path'])))
        validate_import_files(selected,params)
        names = set()
        references=[]
        from .artifact_naming import native_name
        for asset_id,source in selected:
            filename=native_name(source)
            kind=file_kind(params,asset_id)
            destination=output/target if kind in ('structures','prepared_structures') else output
            if kind=='prepared_structures':destination=destination/'Prepared'
            destination.mkdir(parents=True,exist_ok=True)
            if filename in names:
                raise ValueError('Há dois arquivos com o mesmo nome na importação.')
            names.add(filename)
            if kind not in ('compounds','structures','prepared_structures'):
                references.append(str(source))
                continue
            file = destination / filename
            if filename == 'pdb_codes.csv' and kind == 'prepared_structures':
                file = destination.parent / filename
            shutil.copyfile(source,file)
            if kind == 'compounds' and file.suffix.lower() == '.csv':
                self._normalize_compounds(file)
                if file_digest(file)==file_digest(source):
                    file.unlink();references.append(str(source))
        return references+[str(p) for p in output.rglob('*') if p.is_file()]

    @staticmethod
    def _normalize_compounds(path):
        from tempfile import NamedTemporaryFile
        from .input_validation import ALIASES
        aliases = ALIASES
        temporary = None
        try:
            with path.open(encoding='utf-8-sig',newline='') as stream, NamedTemporaryFile(mode='w',dir=path.parent,delete=False,newline='',encoding='utf-8') as out:
                temporary = Path(out.name)
                reader = csv.DictReader(stream)
                fields = [aliases.get(k,k) for k in reader.fieldnames or []]
                if 'canonical_smiles' not in fields:
                    raise ValueError('O CSV de compostos precisa de uma coluna smiles ou canonical_smiles.')
                if 'molecule_chembl_id' not in fields:
                    fields.insert(0,'molecule_chembl_id')
                if len(set(fields)) != len(fields):
                    raise ValueError('O CSV contém colunas duplicadas após a conversão.')
                writer = csv.DictWriter(out,fieldnames=fields)
                writer.writeheader()
                for index,row in enumerate(reader,1):
                    result = {aliases.get(k,k):v for k,v in row.items()}
                    if not result.get('molecule_chembl_id'):
                        from rdkit import Chem
                        import hashlib
                        smiles=Chem.MolToSmiles(mol_from_smiles(result['canonical_smiles']))
                        result['molecule_chembl_id']='USER_'+hashlib.sha256(smiles.encode()).hexdigest()[:12]
                    identifier=result['molecule_chembl_id']
                    if not identifier or not re.fullmatch('[A-Za-z0-9_.+-]{1,100}',identifier) or '..' in identifier:
                        raise ValueError('Use identificadores moleculares com letras, números, _, -, + e ponto, sem caminhos.')
                    writer.writerow(result)
            temporary.replace(path)
        finally:
            if temporary:
                temporary.unlink(missing_ok=True)

    def _variants(self, project_id, stage, results=None):
        count=0
        for variant,label in self._individual_variants(project_id,stage,results):
            count+=1
            yield variant,label
        if stage.get('input_processing')=='both' and count>1:
            combined=copy.deepcopy(stage)
            combined['input_processing']='merge'
            combined['_combined_input']=True
            yield combined,'ALL · Conjunto completo'

    def _individual_variants(self, project_id, stage, results=None):
        """One job per selected file; distinct input ports form combinations."""
        if stage['operation']=='consensus':
            variant=copy.deepcopy(stage);variant['input_processing']='merge'
            yield variant,stage['name']
            return
        if stage['operation']=='redocking' and results is not None:
            from .bindings import pack
            stage=copy.deepcopy(stage)
            refs=[]
            prepared=not stage['parameters'].get('prepare_complex',True)
            records=stage['parameters'].get('pdb_codes') or []
            identities={f'{r[0]}_{r[3]}.dockprep.'+ext for r in records for ext in ('pdbqt','mol2')} if prepared else {f'{r[0]}.pdb' for r in records}
            for ref in input_sources(stage.get('bindings',{}).get('base_input_path',{})):
                if 'stage' not in ref or ref.get('selector','auto')!='auto':
                    refs.append(ref);continue
                from .docking_inputs import preferred_receptors
                files=preferred_receptors(Path(p) for p in results.get(ref['stage'],[]))
                for path in files:
                    if path.name not in identities:continue
                    selector=selector_for(path,files)
                    refs.append(dict(ref,selector=selector))
            if not refs:raise ValueError('Selecione arquivos de estruturas correspondentes aos pares de redocking configurados.')
            stage['bindings']['base_input_path']=pack(refs)
        fields=[];groups=[];shared={};asset_names={}
        bindings=stage.get('bindings',{})
        for field,group in bindings.items():
            if stage['operation']=='consensus' and field=='base_input_path' and group==bindings.get('base_vina_path'):continue
            refs=input_sources(group)
            if (results is not None and field=='base_input_path' and
                    stage['operation'] in ('docking_vina','docking_dock6','docking_gnina')):
                refs=[ref for ref in refs if not failed_redocking_receptor(ref,results)]
            primary=[];metadata=[]
            for ref in refs:
                name=Path(ref.get('selector','')).name
                if 'asset' in ref:
                    with self.store.connect() as db:
                        asset=db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,ref['asset'])).fetchone()
                    if asset is None:raise AccessDenied('Arquivo não autorizado.')
                    name=Path(asset['path']).name
                    asset_names[ref['asset']]=name
                (metadata if name in ('pdb_codes.csv','centers.csv') else primary).append(ref)
            fields.append(field);groups.append(primary or metadata);shared[field]=metadata if primary else []
        from .bindings import pack
        emitted=False
        for selection in product(*groups):
            if stage['operation']=='redocking' and 'base_input_path' in fields:
                ref=dict(zip(fields,selection))['base_input_path']
                filename=asset_names.get(ref.get('asset'),Path(ref.get('selector','')).name)
                if filename not in ('','auto'):
                    records=stage['parameters'].get('pdb_codes') or []
                    identities={str(r[0]) if Path(filename).suffix.lower() in ('.pdb','.cif','.mmcif') else f'{r[0]}_{r[3]}' for r in records}
                    if filename.split('.',1)[0] not in identities:continue
            if stage['operation']=='docking_dock6' and results is not None and {'base_input_path','base_selected_mols','base_vina_path'}<=set(fields):
                from .docking_inputs import dock6_variant_matches
                if not dock6_variant_matches(stage,dict(zip(fields,selection)),results,self.store,project_id):continue
            engine_fields=[f for f in ('base_vina_path','base_dock6_path','base_gnina_path') if f in fields]
            if stage['operation']=='consensus' and len(engine_fields)>1:
                pair={field:ref for field,ref in zip(fields,selection)}
                def identity(ref):
                    filename=asset_names.get(ref.get('asset'),Path(ref.get('selector','')).name)
                    if filename in ('','auto'):return None
                    return filename.removesuffix('_scored.mol2').removesuffix('.pdbqt').removesuffix('.sdf').removesuffix('.lig')
                # Every connected engine must speak about the same receptor and
                # compound, not just the first two: a third engine paired by
                # position instead of identity would consense across complexes.
                named=[identity(pair[field]) for field in engine_fields]
                present=[name for name in named if name]
                if len(set(present))>1:continue
            variant=copy.deepcopy(stage);variant['input_processing']='merge';variant['_individual_input']=True
            labels=[]
            for field,ref in zip(fields,selection):
                variant['bindings'][field]=pack([ref]+shared[field])
                labels.append(Path(ref.get('selector','entrada') if 'stage' in ref else asset_names[ref['asset']]).stem)
            if stage['operation']=='consensus' and bindings.get('base_input_path')==bindings.get('base_vina_path') and 'base_vina_path' in bindings:
                variant['bindings']['base_input_path']=copy.deepcopy(variant['bindings']['base_vina_path'])
            emitted=True
            yield variant,' + '.join(labels) or stage['name']
        if not emitted and stage['operation']=='redocking':
            raise ValueError('Selecione arquivos de estruturas correspondentes aos pares de redocking configurados.')
        if not emitted and stage['operation']=='docking_dock6':
            raise ValueError('Selecione receptores, compostos e poses Vina correspondentes para executar DOCK6.')
        if not emitted and stage['operation']=='consensus':
            raise ValueError('Selecione resultados dos motores conectados com os mesmos identificadores de receptor e composto.')

    def _work_units(self,project_id,stage,results):
        # 'both' adds the combined batch to the individual ones; the dispatch
        # must enumerate variants for it too, as _cache_key already does.
        variants=self._variants(project_id,stage,results) if stage.get('input_processing') in ('individual','both') else [(stage,stage['name'])]
        from .result_state import FINGERPRINTS
        for variant,label in variants:
            if stage['operation']=='fingerprints':
                actions=[key for key in FINGERPRINTS if variant['parameters'].get(key,True)]
                for action in actions:
                    unit=copy.deepcopy(variant);unit['input_processing']='merge'
                    unit['parameters'].update({key:key==action for key in FINGERPRINTS})
                    yield unit,label+' · '+action
            else:yield variant,label

    def _execute_stage(self, run_id, project_id, user_id, item, stages, run_dir, results, state):
        stage=execution_stage(item['configuration'],item.get('input_mode'))
        if stage['operation']=='consensus':stage['input_processing']='merge'
        if stage.get('input_processing') not in ('individual','both') and stage['operation']!='fingerprints' or stage.get('provided_results') or stage['operation']=='import_results':
            return self._execute_single(run_id,project_id,user_id,item,stages,run_dir,results,state)
        artifacts=[];inputs={};excluded=0;redocking_failures=0;redocking_reused=0;docking_failures=0;excluded_inputs={}
        completed_batches=list(item.get('batches',[]))
        processed_batches=[]
        for index,(variant,label) in enumerate(self._work_units(project_id,stage,results),1):
            if state['event'].is_set():raise InterruptedError('Execução cancelada.')
            if state.get('pause_event') and state['pause_event'].is_set():raise RunPaused()
            slug=re.sub(r'[^A-Za-z0-9_.+-]','_',label)[:90].strip('.') or 'entrada'
            directory=run_dir/stage['id']/'individual'/f'{index:03d}_{slug}'
            item['input_files']={}
            item['current_batch']={'index':index,'label':label}
            item['progress']=None
            item.pop('skip_reason',None)
            software=implementation_digest()+':'+str(self.worker_python or os.sys.executable)
            key=self._cache_key(project_id,user_id,variant,results,software,pipeline=execution_context(stages))
            from . import reuse_decisions
            # A unit already completed in *this* run is work done, not a cache
            # hit: it is adopted even with reuse disabled or the block forced,
            # because otherwise a pause would redo it and a forced block would
            # loop on every pause.
            cached=next((dict(batch,reused_from_run=run_id) for batch in completed_batches if batch.get('cache_key')==key and batch.get('status')=='succeeded' and manifest_matches(batch.get('artifact_manifest',{}))),None)
            source='run' if cached is not None else None
            # The historical lookup is what a bypass or a force refuses
            # (REQ-CACHE-004), together with the run-wide reuse choice.
            enabled=state.get('reuse_results',True) and stage['id'] not in (state.get('no_reuse') or ())
            if cached is None:
                cached=self._cached_batch(project_id,stage['id'],key,user_id,software,variant,results) if enabled else None
            # The reason a unit was recomputed is recorded with it: F-11
            # counted 13 recomputations of an identical signature and could not
            # say why any of them happened.
            decision=reuse_decisions.classify(key,completed_batches,enabled=enabled,cached=cached,source=source)
            if cached is None and enabled:decision=reuse_decisions.historical(decision)
            started=time.monotonic()
            try:
                if cached:
                    produced=cached['artifacts']
                    if cached.get('skip_reason'):item['skip_reason']=cached['skip_reason']
                    for field in ('input_files','input_manifest','processing_runtime','artifact_context','log_path','excluded_records','redocking_failures','redocking_reused','docking_failures'):
                        item[field]=copy.deepcopy(cached.get(field,{} if field in ('input_files','input_manifest','artifact_context') else 0 if field.endswith(('records','failures','reused')) else None))
                else:produced=self._execute_single(run_id,project_id,user_id,item,stages,run_dir,results,state,variant,directory)
            except (AccessDenied,InterruptedError,RunPaused):raise
            except Exception as exc:raise RuntimeError(f'Arquivo {index} ({label}): {exc}') from exc
            batch=dict(label=label,artifacts=produced,input_files=copy.deepcopy(item.get('input_files',{})),
                       artifact_context=copy.deepcopy(item.get('artifact_context',{})),
                       log_path=item.get('log_path'),job_id=item.get('job_id'),configuration=variant,
                       status='succeeded',cache_key=key,artifact_manifest=artifact_manifest(produced),
                       input_manifest=copy.deepcopy(item.get('input_manifest',{})),
                       processing_runtime=copy.deepcopy(item.get('processing_runtime')),
                       reused=bool(cached),processing_version=cached.get('processing_version') if cached else operation_digest(stage['operation']),
                       adopted_processing_version=cached.get('adopted_processing_version') if cached else None,
                       producer_software=cached.get('producer_software') if cached else software,
                       reused_from_run=cached.get('reused_from_run') if cached else None,
                       reuse_kind=cached.get('reuse_kind') if cached else None,
                       reuse_provenance=copy.deepcopy(cached.get('reuse_provenance')) if cached else None,
                       skip_reason=item.get('skip_reason'),
                       reuse_decision=decision,
                       seconds=None if cached else round(time.monotonic()-started,3),
                       excluded_records=item.get('excluded_records',0),redocking_failures=item.get('redocking_failures',0),redocking_reused=item.get('redocking_reused',0),docking_failures=item.get('docking_failures',0))
            processed_batches.append(batch)
            processed_keys={b['cache_key'] for b in processed_batches}
            item['batches']=processed_batches+[b for b in completed_batches if b.get('cache_key') not in processed_keys]
            for field,paths in batch['input_files'].items():inputs.setdefault(field,[]).extend(paths)
            if stage['operation'] in ('fingerprints','prepare_structures'):
                from .result_state import digest
                identity=digest(batch['input_manifest'])
                excluded_inputs[identity]=max(excluded_inputs.get(identity,0),item.get('excluded_records',0))
                excluded=sum(excluded_inputs.values())
            else:excluded+=item.get('excluded_records',0)
            redocking_failures+=item.get('redocking_failures',0)
            redocking_reused+=item.get('redocking_reused',0)
            docking_failures+=item.get('docking_failures',0)
            artifacts.extend(produced)
            item['artifacts']=list(artifacts)
            self._update(run_id,'running',stages)
        item['batches']=processed_batches
        item['input_files']={f:list(dict.fromkeys(paths)) for f,paths in inputs.items()}
        item['input_manifest']={b['cache_key']:b.get('input_manifest',{}) for b in item['batches']}
        item['processing_runtime']={b['cache_key']:b.get('processing_runtime') for b in item['batches']}
        item.pop('skip_reason',None)
        if item['batches'] and all(b.get('skip_reason') for b in item['batches']):item['skip_reason']=item['batches'][0]['skip_reason']
        item['excluded_records']=excluded
        item['redocking_failures']=redocking_failures
        item['redocking_reused']=redocking_reused
        item['docking_failures']=docking_failures
        item.pop('current_batch',None)
        return artifacts

    def _stage_decision(self,project_id,stage_id,key,components,cached,*,enabled):
        """Why a stage was reused or recomputed, down to the component (ADR-004).

        A miss is compared with the last recorded signature of the same block,
        read from the catalog (``stage_signatures``) without decoding a run, and
        ``cache_signature.difference`` names the fields that changed.  A block
        never recorded before, or recorded before the components existed, is
        reported without a difference rather than with a guessed one.
        """
        from . import reuse_decisions
        from .cache_signature import describe,difference
        if cached:
            return {'outcome':'reused','reason':'reused_history','detail':reuse_decisions.REASONS['reused_history'],
                    'from_run':cached.get('reused_from_run')}
        if not enabled:
            return {'outcome':'recomputed','reason':'reuse_disabled','detail':reuse_decisions.REASONS['reuse_disabled']}
        previous=None
        if components:
            with self.store.connect() as db:
                previous=db.execute('''SELECT run_id,cache_key,components FROM stage_signatures
                    WHERE project_id=? AND stage_id=? ORDER BY recorded DESC LIMIT 1''',(project_id,stage_id)).fetchone()
        if previous is None:
            return {'outcome':'recomputed','reason':'no_candidate','detail':reuse_decisions.REASONS['no_candidate']}
        if previous['cache_key']==key:
            # Same signature and no reusable result: the lookup refused it for
            # a reason of its own (status, content), recorded by the walk.
            return {'outcome':'recomputed','reason':'no_historical_match',
                    'detail':reuse_decisions.REASONS['no_historical_match'],'from_run':previous['run_id']}
        try:
            changed=difference(json.loads(previous['components']),components)
        except (TypeError,ValueError):
            changed=[]
        decision={'outcome':'recomputed','reason':'signature_changed','detail':reuse_decisions.REASONS['signature_changed'],
                  'from_run':previous['run_id'],'difference':changed[:20]}
        if changed:decision['explanation']=describe(changed[:5])
        return decision

    def _last_successful_stages(self,project_id):
        """The stages of the most recent successful run, by block."""
        with self.store.connect() as db:
            row=db.execute("""SELECT id,stages FROM runs WHERE project_id=? AND status='succeeded'
                ORDER BY created DESC LIMIT 1""",(project_id,)).fetchone()
        if row is None:return {}
        try:
            stages=json.loads(row['stages'])
        except (TypeError,ValueError):
            return {}
        return {stage['id']:dict(stage,run_id=row['id']) for stage in stages if stage.get('id')}

    def execution_preview(self,token,project_id,*,stage_ids=None,bypass=(),forced=()):
        """What a run would do to each block, before it is submitted.

        The preview answers from the configuration of the last successful run,
        because the stage key needs the content of upstream outputs and those do
        not exist yet.  It is therefore an invalidation preview: which blocks
        changed, and what that makes of their descendants.  The signature match
        still happens during the run, and the recorded decision reports it.
        """
        from .execution_plan import attach,configuration_digest,plan,summary
        from .execution_order import ordered
        from . import reuse_decisions
        project=self.store.project(token,project_id)
        stages=[execution_stage(stage,'curated') for stage in project['pipeline']]
        if not stages:return {'plan':[],'summary':summary([])}
        order=ordered(stages,self.store.execution_order(token,project_id)['order'])
        previous=self._last_successful_stages(project_id)
        selected=set(stage_ids) if stage_ids else None
        def decide(stage):
            def refused(reason):
                return {'outcome':'recomputed','reason':reason,'detail':reuse_decisions.REASONS.get(reason,'')}
            if selected is not None and stage['id'] not in selected:return refused('no_candidate')
            prior=previous.get(stage['id'])
            if not prior or prior.get('status')!='succeeded' or not prior.get('artifacts'):
                return refused('no_candidate')
            if configuration_digest(prior)!=configuration_digest(stage):
                return refused('configuration_changed')
            if not manifest_matches(prior.get('artifact_manifest') or {}):
                return refused('content_changed')
            return {'outcome':'reused','reason':'reused_history',
                    'detail':reuse_decisions.REASONS['reused_history'],'from_run':prior.get('run_id')}
        entries=plan(stages,decide=decide,order=order,bypass=bypass,forced=forced)
        return {'plan':entries,'summary':summary(entries)}

    def resume_plan(self,token,run_id):
        """Which blocks of an interrupted run can be adopted, verified by hash.

        A block is adoptable only if it finished successfully and the content it
        published still matches the digests recorded with it.  Nothing is
        adopted on the strength of its recorded status alone.
        """
        from .execution_plan import summary
        from . import reuse_decisions
        run=self.store.get_run(token,run_id)
        if run['status']!='interrupted':
            raise ValueError('Somente uma execução interrompida pode ser continuada.')
        entries=[]
        for stage in run['stages']:
            if stage.get('status')!='succeeded':reason='not_succeeded'
            elif not stage.get('artifacts'):reason='no_candidate'
            elif not manifest_matches(stage.get('artifact_manifest') or artifact_manifest(stage['artifacts'])):
                reason='content_changed'
            else:reason='reused_history'
            entries.append({'stage':stage['id'],'operation':stage.get('operation'),'name':stage.get('name'),
                'outcome':'reuse' if reason=='reused_history' else 'recompute','reason':reason,
                'detail':reuse_decisions.REASONS.get(reason,''),
                'source':run_id if reason=='reused_history' else None})
        return {'run_id':run_id,'project_id':run['project_id'],'plan':entries,'summary':summary(entries)}

    def continue_interrupted(self,token,run_id):
        """Continue an interrupted run from its validated outputs.

        This is an explicit action and the default behaviour is unchanged: an
        interrupted run stays interrupted until someone asks for this.  It does
        not resume the run in place — it starts a run that adopts the outputs
        that still verify and recomputes the rest, which is what the stage cache
        already does, made deliberate and accounted for.  The blocks that could
        not be adopted are forced, so what depends on them is recomputed too.
        """
        decision=self.resume_plan(token,run_id)
        forced=[entry['stage'] for entry in decision['plan'] if entry['outcome']!='reuse']
        run=self.submit(token,decision['project_id'],forced=forced)
        event(get_logger('backend'),'run.continued',
              'Execução continuada a partir de {0} blocos validados.'.format(decision['summary']['reuse']),
              run_id=run['id'],interrupted_run=run_id,adopted=decision['summary']['reuse'],
              recomputed=decision['summary']['recompute'])
        return dict(run,resumed_from=run_id,resume_plan=decision['plan'])

    def _report_reuse(self,run_id,stages):
        """Publish the reuse account of a run: the two metrics and the reasons.

        A recomputation whose signature matched a completed unit is the case
        F-11 measured without an explanation, so it is logged by name.
        """
        from . import reuse_decisions
        try:
            summary=reuse_decisions.summary(stages)
        except (KeyError,TypeError,ValueError):
            return
        if not summary['units'] and not summary['checkpoints']['units']:return
        event(get_logger('backend'),'run.reuse_summary',
              'Reuso da execução: {0} de {1} unidades reaproveitadas.'.format(summary['reused'],summary['units']),
              run_id=run_id,cache_hit_rate=summary['chr'],avoided_computation_ratio=summary['acr'],
              avoided_seconds=summary['avoided_seconds'],spent_seconds=summary['spent_seconds'],
              unknown_units=summary['unknown_units'],reasons=summary['reasons'],
              checkpoint_hit_rate=summary['checkpoints']['chr'],checkpoint_avoided_ratio=summary['checkpoints']['acr'],
              checkpoint_units=summary['checkpoints']['units'])
        for operation,unit in reuse_decisions.units(stages):
            decision=unit['reuse_decision']
            if decision.get('reason')=='content_changed':
                event(get_logger('backend'),'stage.recomputed_same_signature',decision['detail'],
                      run_id=run_id,operation=operation,unit=unit.get('label'),cache_key=unit.get('cache_key'))

    def _cached_batch(self,project_id,stage_id,key,user_id=None,software=None,unit=None,results=None):
        """Completed batches survive later failures, cancellation and restarts."""
        compact=bool(unit and unit.get('operation') in ('docking_vina','docking_dock6','docking_gnina','redocking'))
        with self.store.connect() as db:
            column='NULL' if compact else 'stages'
            rows=db.execute(f"SELECT id,{column} FROM runs WHERE project_id=? AND status NOT IN ('queued','running','awaiting_input') ORDER BY created DESC",(project_id,)).fetchall()
        for row in rows:
            if compact:
                from .result_catalog import read_proofs
                snapshot=read_proofs(self.store,row[0])
                if snapshot is None:continue
            else:snapshot=json.loads(row[1])
            for item in snapshot:
                if item['id']!=stage_id or item.get('outputs_removed') and not item.get('artifacts'):continue
                batches=item.get('batches',[]) or ([item] if item.get('status')=='succeeded' else [])
                if user_id and software and item.get('status')=='succeeded' and any(not b.get('cache_key') for b in batches):
                    from .legacy_cache import compatible
                    provenance=item.get('cache_software')
                    config=execution_stage(item['configuration'],item.get('input_mode'))
                    if compatible(item['operation'],provenance,config.get('parameters',{}),software):
                        prior={s['id']:s.get('artifacts',[]) for s in snapshot if s['status']=='succeeded'}
                        context=execution_context(snapshot)
                        try:
                            if set(item.get('artifact_manifest',{}))=={str(Path(p).resolve()) for p in item.get('artifacts',[])} and manifest_matches(item.get('artifact_manifest')) and self._legacy_cache_key(project_id,user_id,config,prior,provenance,pipeline=context)==item.get('cache_key'):
                                batches=self._upgrade_legacy_batches(project_id,user_id,item,prior,software,context,row[0])
                        except (OSError,ValueError,KeyError):pass
                for batch in batches:
                    if batch.get('status')!='succeeded':continue
                    from .provenance import reusable
                    if not reusable(batch,item):continue  # ADR-012
                    if batch.get('redocking_failures'):
                        from .redocking_reuse import accounted_preparation_exclusions
                        if not accounted_preparation_exclusions(batch,self.store.project_dir(project_id)):continue
                    if item.get('operation') in ('docking_vina','docking_dock6') and batch.get('docking_failures'):
                        from .docking_reuse import accounted_preparation_exclusions
                        if not accounted_preparation_exclusions(batch,item['operation'],self.store.project_dir(project_id)):continue
                    if batch.get('cache_key')!=key:
                        if unit is not None and results is not None:
                            from .published_results import verify,adopted
                            if verify(self.store,project_id,unit,batch,snapshot,results):return adopted(batch,row[0])
                        batch=self._fingerprint_component(batch,unit,software,key)
                        if batch is None:continue
                    if not batch.get('artifacts'):
                        if batch.get('status')=='succeeded' and batch.get('skip_reason') and batch.get('artifact_manifest')=={}:
                            return dict(batch,reused_from_run=batch.get('reused_from_run') or row[0])
                        continue
                    try:
                        for path in batch['artifacts']:self.store.scoped_path(project_id,path)
                        if set(batch.get('artifact_manifest',{}))!={str(Path(p).resolve()) for p in batch['artifacts']}:continue
                        if manifest_matches(batch.get('artifact_manifest')):return dict(batch,reused_from_run=batch.get('reused_from_run') or row[0])
                    except (OSError,ValueError):continue
        return None

    @staticmethod
    def _fingerprint_component(batch,unit,software,key):
        """Reuse verified algorithms from earlier combined fingerprint jobs."""
        if unit is None or unit['operation']!='fingerprints':return None
        from .result_state import FINGERPRINTS,signature,inputs_changed
        from .stage_cache import runtime_signature
        config=batch.get('configuration',{})
        if config.get('operation')!='fingerprints' or not batch.get('input_manifest'):return None
        version=batch.get('processing_version')
        # Same reconciliation as _cached_stage: an audited alias of an earlier
        # fingerprint identity is the same algorithm (#42).
        if version!=operation_digest('fingerprints') and not audited_identity('fingerprints',version):return None
        if inputs_changed(batch):return None
        actions=[name for name in FINGERPRINTS if unit['parameters'].get(name,True)]
        if len(actions)!=1:return None
        action=actions[0]
        if not config['parameters'].get(action,True):return None
        projected=copy.deepcopy(config);projected['parameters'].update({name:name==action for name in FINGERPRINTS})
        if signature(projected)!=signature(unit):return None
        if batch.get('processing_runtime')!=runtime_signature('fingerprints',software.split(':',1)[-1],unit['parameters']):return None
        paths=batch.get('artifacts',[])
        if sum(bool(config['parameters'].get(name,True)) for name in FINGERPRINTS)>1:
            paths=[path for path in paths if Path(path).name.startswith(action+'_')]
        if not paths:return None
        return dict(batch,cache_key=key,configuration=projected,artifacts=paths,
                    artifact_manifest={path:batch.get('artifact_manifest',{}).get(path) for path in paths})

    def _upgrade_legacy_batches(self,project_id,user_id,item,prior,software,context,run_id):
        upgraded=[]
        for old in item.get('batches',[]):
            batch=copy.deepcopy(old);config=batch['configuration']
            batch.update(cache_key=self._cache_key(project_id,user_id,config,prior,software,pipeline=context),
                status='succeeded',artifact_manifest=artifact_manifest(batch['artifacts']),processing_version=None,
                adopted_processing_version=operation_digest(config['operation']),processing_runtime=None,
                producer_software=item.get('producer_software') or item.get('cache_software'),reused_from_run=run_id)
            upgraded.append(batch)
        return upgraded

    def _execute_single(self, run_id, project_id, user_id, item, stages, run_dir, results, state, stage=None, stage_dir=None):
        stage = stage or execution_stage(item['configuration'],item.get('input_mode'))
        stage_dir = stage_dir or run_dir / stage['id']
        stage_dir.mkdir(parents=True)
        if stage['operation'] == 'import_results' or stage.get('provided_results'):
            params=stage.get('provided_results') or stage['parameters']
            item['provided']=bool(stage.get('provided_results'))
            from .result_state import input_digest
            with self.store.connect() as db:
                item['source_manifest']={asset:input_digest(db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,asset)).fetchone()[0]) for asset in params['asset_ids']}
            artifacts=self._import(project_id,params,stage_dir / 'artifacts')
            with self.store.connect() as db:
                item['input_files']={'assets':[row[0] for asset_id in params.get('asset_ids',[])
                    for row in db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,asset_id))]}
            if stage['operation']=='admet':
                from .visualizations import egg_view,write_view
                import pandas as pd
                for path in list(artifacts):
                    if path.endswith('.csv'):
                        file=Path(path)
                        view=egg_view(pd.read_csv(file),title='ADMET · resultados fornecidos')
                        destination=file.with_suffix('.biomol-view.json')
                        write_view(destination,view);artifacts.append(str(destination))
            return artifacts
        params = self._resolve(project_id,user_id,stage,results,stage_dir/'inputs',item,
            pipeline=execution_context(stages),current_run_id=run_id)
        item['input_manifest']=input_manifests(stage,results,item.get('input_files'))
        from .stage_cache import runtime_signature
        item['processing_runtime']=runtime_signature(stage['operation'],str(self.worker_python or os.sys.executable),params)
        if stage['operation']=='admet':
            from .result_origins import ResultOrigins
            from .dataset_identity import admet_origin
            selected=[p for p in item.get('input_files',{}).get('base_input_path',[]) if Path(p).suffix.lower()=='.csv']
            matching=[p for p in selected if Path(p).name==params.get('input_file')]
            if matching and stage.get('input_processing')!='merge':selected=matching
            if selected:
                params['dataset_origin']=admet_origin(selected,ResultOrigins(stages,run_id))
        item['artifact_context']={key:params.get(key) for key in ('target','search_term') if params.get(key) is not None}
        if stage['operation']=='redocking':
            import sys
            from .redocking_config import validate_redocking_tools
            tool_path=str(Path(self.worker_python or sys.executable).parent)+os.pathsep+os.environ.get('PATH','')
            validate_redocking_tools(params.get('prepare_complex',True),tool_path,engine=params.get('redocking_engine','vina'),dock6_path=params.get('dock6_app_path'))
        resource = materialize_templates(stage_dir / 'resources',stage.get('templates',{}))
        if stage['operation']=='dynamics_dock6' and state.get('reuse_results',True):
            from .md_cache import seed_runs
            seeds=stage_dir/'md-inputs'
            if seed_runs(self.store,project_id,stage['id'],seeds):params['md_seed_path']=str(seeds)
        if stage['operation']=='redocking' and state.get('reuse_results',True):
            from .redocking_cache import stage_sources
            seed=stage_dir/'redocking-inputs'
            target=params['target'].replace(' ','')
            batch=item.get('current_batch')
            codes={str(r[0]) for r in params.get('pdb_codes',[])}
            requested={str(r[0]) for r in item['configuration']['parameters'].get('pdb_codes',[])}
            # Other selected receptors have their own individual batch. Retain
            # unselected historical receptors in the first batch only.
            only_codes=codes if batch and batch['index']>1 else None
            exclude_codes=requested-codes if batch and batch['index']==1 else set()
            software=implementation_digest()+':'+str(self.worker_python or os.sys.executable)
            verified=self._verified_legacy_keys(project_id,user_id,stage['id'],software)
            if stage_sources(self.store,project_id,stage['id'],seed/target,
                    source=Path(params['base_input_path'])/target,configuration=stage,
                    only_codes=only_codes,exclude_codes=exclude_codes,
                    verified_legacy_keys=verified,runtime_python=str(self.worker_python or os.sys.executable)):
                import shutil
                shutil.copytree(Path(params['base_input_path'])/target,seed/target,
                    dirs_exist_ok=True,copy_function=copy_out,ignore=shutil.ignore_patterns('cache'))
                params['base_input_path']=str(seed)
        manager = JobManager(AppConfig(workspace=stage_dir, cpu_workers=self.cpu_workers,
            worker_python=self.worker_python, job_timeout=self.job_timeout, resource_dir=resource,
            cache_dir=self.store.project_dir(project_id)/'.biomolexplorer/cache',reuse_results=state.get('reuse_results',True),
            # Declining reuse also disables verified preparation/calculation
            # checkpoints (CalculationCache, LigandCache), not only result caches.
            reuse_preparations=state.get('reuse_results',True)))
        try:
            with self._lock:
                state['manager'] = manager
                if state['event'].is_set():
                    raise InterruptedError('Execução cancelada.')
                with log_context(project_id=project_id, run_id=run_id, stage_id=stage['id']):
                    job = manager.submit(stage['operation'],params)
                state['job_id'] = job['id']
                item['log_path'] = job['log_path']
                item['job_id'] = job['id']
                self._update(run_id,'running',stages)
            consensus_progress_at=time.monotonic()
            while True:
                self.store._require_user(user_id,project_id,'editor')
                job = manager.get(job['id'])
                item['log_path'] = job['log_path']
                if job.get('progress') != item.get('progress'):
                    item['progress'] = job.get('progress')
                    if (stage['operation']!='consensus' or
                            job['status'] not in TERMINAL and time.monotonic()-consensus_progress_at>=10):
                        self._update(run_id,'running',stages)
                        consensus_progress_at=time.monotonic()
                if state['event'].is_set():
                    manager.cancel(job['id'])
                if job['status'] in TERMINAL:
                    break
                state['event'].wait(0.3)
            if job['status'] == 'cancelled':
                raise InterruptedError('Execução cancelada.')
            if job['status'] != 'succeeded':
                failure = RuntimeError(job['error'] or 'O estágio falhou. Consulte o log.')
                if (job.get('result') or {}).get('diagnostic'):
                    failure.error_code = job['result']['diagnostic']['error_code']
                    failure.action = job['result']['diagnostic']['action']
                raise failure
            from .molecule_quality import REPORT_NAME
            item['redocking_failures']=job['result'].get('details',{}).get('redocking_failures',0)
            item['redocking_reused']=job['result'].get('details',{}).get('redocking_reused',0)
            item['docking_failures']=job['result'].get('details',{}).get('docking_failures',0)
            if job['result'].get('details',{}).get('docking_accounting'):
                item['docking_accounting']=job['result']['details']['docking_accounting']
            for name in ('md_pairs','md_failures','md_reused'):
                if name in job['result'].get('details',{}):item[name]=job['result']['details'][name]
            if job['result'].get('checkpoints'):
                from .checkpoint_ledger import merge
                item['checkpoint_decisions']=merge(item.get('checkpoint_decisions'),job['result']['checkpoints'])
            if job['result'].get('details',{}).get('skipped_reason'):
                item['skip_reason']=job['result']['details']['skipped_reason']
            reports=list((stage_dir/'inputs').rglob(REPORT_NAME))
            item['excluded_records']=job['result'].get('details',{}).get('excluded_records',0)+sum(
                json.loads(path.read_text()).get('excluded_records',0) for path in reports)
            from .artifact_naming import publish
            return publish(stage,job['result']['artifacts']+[str(p) for p in reports],stage_dir,
                stages=stages,run_id=run_id,input_files=item.get('input_files'))
        finally:
            manager.close()
            if stage['operation']=='redocking':
                import shutil
                shutil.rmtree(stage_dir/'redocking-inputs',ignore_errors=True)
            if stage['operation']=='dynamics_dock6':
                import shutil
                shutil.rmtree(stage_dir/'md-inputs',ignore_errors=True)
            with self._lock:
                state['manager'] = None
                state['job_id'] = None

    def _cache_key(self,project_id,user_id,stage,results,software,pipeline=None,describe=None,processing_version=None):
        """The stage key; ``describe``, when given, receives its ADR-004 components.

        ``processing_version`` is only for reproducing the key of a result that
        recorded an earlier, audited identity of this operation (#42); it must
        reach the per-variant keys too, or an individual-mode key would mix the
        recorded identity with current ones.
        """
        def keyed(parameters,inputs):
            from .stage_cache import configuration_key,stage_components,stage_configuration
            config=stage_configuration(stage,parameters,inputs,software,processing_version=processing_version)
            if describe is not None:describe['components']=stage_components(config)
            return configuration_key(config)
        if stage.get('input_processing') in ('individual','both') and not stage.get('provided_results') and stage['operation'] not in ('import_results','dynamics_dock6'):
            keys=[self._cache_key(project_id,user_id,variant,results,software,pipeline,processing_version=processing_version)
                  for variant,_ in self._variants(project_id,stage,results)]
            return keyed({'individual_keys':keys},{})
        probe={}
        parameters=stage.get('provided_results') or (stage['parameters'] if stage['operation']=='import_results' else self._resolve(project_id,user_id,stage,results,item=probe,cache_only=True,pipeline=pipeline))
        inputs=input_manifests(stage,results,probe.get('input_files'))
        asset_ids=asset_references(stage)
        for asset_id in sorted(asset_ids):
            with self.store.connect() as db:
                asset=db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,asset_id)).fetchone()
            if asset is None:
                raise AccessDenied('Arquivo não autorizado.')
            inputs['asset:'+asset_id]=path_manifest(self.store.scoped_path(project_id,asset['path']))
        if not stage.get('provided_results') and stage['operation'] in ('redocking','prepare_structures','docking_vina','docking_dock6','docking_gnina'):
            from .stage_cache import runtime_manifest
            inputs['scientific_runtime']=runtime_manifest(stage['operation'],parameters,self.worker_python)
            inputs.update({'bound:'+field:path_manifest(parameters[field])
                for field in stage.get('bindings',{}) if parameters.get(field)})
        return keyed(parameters,inputs)

    def _legacy_cache_key(self,project_id,user_id,stage,results,software,pipeline=None):
        from .legacy_cache import legacy_stage_key
        if stage.get('input_processing')=='individual' and not stage.get('provided_results') and stage['operation']!='import_results':
            keys=[self._legacy_cache_key(project_id,user_id,v,results,software,pipeline) for v,_ in self._variants(project_id,stage,results)]
            return legacy_stage_key(stage,{'individual_keys':keys},{},software)
        parameters=stage.get('provided_results') or (stage['parameters'] if stage['operation']=='import_results' else self._resolve(project_id,user_id,stage,results,cache_only=True,pipeline=pipeline))
        inputs=input_manifests(stage,results)
        for asset_id in sorted(asset_references(stage)):
            with self.store.connect() as db:asset=db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,asset_id)).fetchone()
            if asset is None:raise AccessDenied('Arquivo não autorizado.')
            inputs['asset:'+asset_id]=path_manifest(self.store.scoped_path(project_id,asset['path']))
        return legacy_stage_key(stage,parameters,inputs,software)

    def _verified_legacy_keys(self,project_id,user_id,stage_id,software):
        from .legacy_cache import compatible
        verified=set()
        from .published_results import histories
        for _,snapshot in histories(self.store,project_id,include_active=True,compact=True):
            for item in snapshot:
                if item['id']!=stage_id or item['status']!='succeeded' or item.get('outputs_removed') or item.get('dependency_obsolete'):continue
                config=execution_stage(item['configuration'],item.get('input_mode'));provenance=item.get('cache_software')
                if not compatible(item['operation'],provenance,config.get('parameters',{}),software):continue
                try:
                    for path in item.get('artifacts',[]):self.store.scoped_path(project_id,path)
                    if set(item.get('artifact_manifest',{}))!={str(Path(p).resolve()) for p in item.get('artifacts',[])}:continue
                    if not manifest_matches(item.get('artifact_manifest')):continue
                    prior={s['id']:s.get('artifacts',[]) for s in snapshot if s['status']=='succeeded'}
                    if self._legacy_cache_key(project_id,user_id,config,prior,provenance,pipeline=execution_context(snapshot))==item.get('cache_key'):
                        verified.add(item['cache_key'])
                except (OSError,ValueError,KeyError):continue
        return verified

    def _cached_stage(self,project_id,user_id,stage,key,software,refusals=None):
        from .provenance import refusal
        compact=stage['operation'] in ('consensus','docking_vina','docking_dock6','docking_gnina','redocking')
        with self.store.connect() as db:
            if compact:
                previous=db.execute('SELECT id,NULL,status FROM runs WHERE project_id=? ORDER BY created DESC',(project_id,)).fetchall()
            else:
                previous=db.execute('SELECT id,stages,status FROM runs WHERE project_id=? ORDER BY created DESC',(project_id,)).fetchall()
        latest_redocking_seen=False
        for run_id,encoded,run_status in previous:
            # A committed succeeded stage may be shared within the active run;
            # pending/running stages are excluded by the candidate predicate.
            if compact:
                from .result_catalog import read_proofs
                snapshot=read_proofs(self.store,run_id)
                if snapshot is None:continue
            else:snapshot=json.loads(encoded)
            old=next((s for s in snapshot if (s['id']==stage['id'] or
                      run_status in ACTIVE_RUNS and
                      s.get('operation')==stage['operation'] and s.get('cache_key')==key)
                      and s['status']=='succeeded'
                      and (s.get('artifacts') or stage['operation']=='redocking')),None)
            if old is None:
                continue
            # A result whose provenance is insufficient stays visible and can
            # be chosen as an input, but is never adopted in place of a
            # computation (ADR-012).  This includes the results the branch
            # below used to upgrade from file timestamps alone.
            refused=refusal(old,run_id=run_id)
            if refused:
                if refusals is not None:refusals.append(refused)
                continue
            if stage['operation'] in ('docking_vina','docking_dock6','docking_gnina') and old.get('docking_failures'):
                from .docking_reuse import accounted_preparation_exclusions
                if not accounted_preparation_exclusions(old,stage['operation'],self.store.project_dir(project_id)):continue
            known_version=old.get('processing_version') or old.get('adopted_processing_version')
            # An audited alias makes an earlier identity of this operation the
            # same science (#42); the result keeps its own literal, so the
            # alias is read here and the recorded identity reproduces its key.
            recorded=audited_identity(stage['operation'],known_version)
            if known_version and known_version!=operation_digest(stage['operation']) and not recorded:continue
            if stage['operation']=='redocking':
                # An older exact request may lack pairs accumulated by a newer
                # run. Reconcile per pair instead of returning that stale table.
                if latest_redocking_seen:return None
                latest_redocking_seen=True
                if old.get('redocking_failures'):
                    from .redocking_reuse import accounted_preparation_exclusions
                    if not accounted_preparation_exclusions(old,self.store.project_dir(project_id)):return None
            if old.get('outputs_removed') or old.get('dependency_obsolete'):
                continue
            if not old.get('artifacts'):continue
            try:
                legacy_adopted=False
                for path in old['artifacts']:
                    self.store.scoped_path(project_id,path)
                manifest=old.get('artifact_manifest') or artifact_manifest(old['artifacts'])
                if set(manifest)!={str(Path(p).resolve()) for p in old['artifacts']}:
                    continue
                if not manifest_matches(manifest):
                    continue
                candidate_key=old.get('cache_key')
                if candidate_key and candidate_key!=key:
                    # The user's reuse choice can retain outputs across app
                    # upgrades or a different launcher. Verify the old request
                    # against its original provenance before comparing it with
                    # the current scientific request.
                    prior_results={s['id']:s['artifacts'] for s in snapshot if s['status']=='succeeded'}
                    configuration=execution_stage(old['configuration'],old.get('input_mode'))
                    context=execution_context([s for s in snapshot if s.get('configuration')])
                    provenance=old.get('cache_software')
                    if not provenance and old.get('software_version'):
                        provenance=old['software_version']+':'+software.split(':',1)[1]
                    verified=bool(provenance and self._cache_key(project_id,user_id,configuration,prior_results,provenance,pipeline=context)==candidate_key)
                    if not verified and recorded:
                        # The key of a result of an audited earlier identity
                        # baked that identity, so reproducing it needs the
                        # value the result recorded; everything else in the
                        # key still has to match (#42).
                        verified=bool(provenance and self._cache_key(project_id,user_id,configuration,prior_results,provenance,
                                                                     pipeline=context,processing_version=recorded)==candidate_key)
                    if not verified:
                        from .legacy_cache import compatible
                        verified=compatible(stage['operation'],provenance,configuration.get('parameters',{}),software) and self._legacy_cache_key(project_id,user_id,configuration,prior_results,provenance,pipeline=context)==candidate_key
                        legacy_adopted=verified
                    if not verified:continue
                    candidate_key=self._cache_key(project_id,user_id,configuration,prior_results,software,pipeline=context)
                if not candidate_key:
                    # Upgrade successful results produced before cache metadata
                    # existed, retaining their configuration and scoped inputs.
                    prior_results={s['id']:s['artifacts'] for s in snapshot if s['status']=='succeeded'}
                    # Legacy runs have no saved input hashes. Do not adopt their
                    # results if input files were edited after they completed.
                    configuration=old['configuration']
                    sources=stage_dependencies(configuration)
                    input_paths=[self.store.scoped_path(project_id,p) for source in sources for p in prior_results[source]]
                    for field in PATH_FIELDS:
                        if configuration['parameters'].get(field) and field not in configuration.get('bindings',{}):
                            path=self.store.scoped_path(project_id,configuration['parameters'][field])
                            input_paths.extend([path] if path.is_file() else [p for p in path.rglob('*') if p.is_file()])
                    for asset_id in asset_references(configuration):
                        with self.store.connect() as db:
                            asset=db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',(project_id,asset_id)).fetchone()
                        if asset is None:
                            raise ValueError('Arquivo indisponível.')
                        input_paths.append(self.store.scoped_path(project_id,asset['path']))
                    if input_paths and (not old.get('finished_at') or any(p.stat().st_mtime>old['finished_at'] for p in input_paths)):
                        continue
                    candidate_key=self._cache_key(project_id,user_id,execution_stage(old['configuration'],old.get('input_mode')),prior_results,software,
                        pipeline=execution_context([s for s in snapshot if s.get('configuration')]))
                if candidate_key==key:
                    if compact:
                        from .published_results import _hydrate
                        old=_hydrate(self.store,run_id,old)
                    result=dict(old,artifact_manifest=manifest,reused_from_run=run_id)
                    if legacy_adopted:
                        result['adopted_processing_version']=operation_digest(stage['operation'])
                        result['batches']=self._upgrade_legacy_batches(project_id,user_id,old,prior_results,software,context,run_id)
                    return result
            except (OSError,ValueError,KeyError):
                continue
        return None

    def existing_results(self, token, project_id):
        """Report intact results persisted in this project's execution history."""
        project=self.store.project(token,project_id,'editor')
        found=set()
        root=self.store.project_dir(project_id).resolve()
        if any(stage.get('operation') in ('consensus','docking_vina','docking_dock6','docking_gnina','redocking') for stage in project['pipeline']):
            from .result_catalog import read_proofs
            from .result_visibility import project_run
            with self.store.connect() as db:
                ids=db.execute('SELECT id,status FROM runs WHERE project_id=? ORDER BY created DESC LIMIT 100',(project_id,)).fetchall()
            runs=(project_run(dict(id=rid,status=status,stages=read_proofs(self.store,rid) or []),project['pipeline'],fresh=True) for rid,status in ids)
        else:runs=self.store.list_runs(token,project_id)
        for run in runs:
            for item in run['stages']:
                if item['id'] in found or item['status']!='succeeded' or not item.get('artifacts') or item.get('outputs_removed'):
                    continue
                try:
                    for path in item['artifacts']:self.store.scoped_path(project_id,path,root=root)
                    if manifest_matches(item.get('artifact_manifest') or artifact_manifest(item['artifacts'])):
                        found.add(item['id'])
                except (OSError,ValueError):continue
        return len(found)

    @staticmethod
    def _reuse_configuration(stage, previous):
        """Restore confirmed file choices only while the scientific setup matches."""
        parameters=dict(stage.get('parameters',{}));old_parameters=dict(previous.get('parameters',{}))
        if stage['operation']=='docking_dock6':
            parameters.pop('dock6_app_path',None);old_parameters.pop('dock6_app_path',None)
        if parameters!=old_parameters or any(stage.get(k,{})!=previous.get(k,{}) for k in ('templates','provided_results')):
            return None
        if stage['operation']!=previous['operation'] or stage_dependencies(stage)!=stage_dependencies(previous):return None
        bindings=stage.get('bindings',{});old_bindings=previous.get('bindings',{})
        if set(bindings)!=set(old_bindings):return None
        if stage.get('input_processing') and stage['input_processing']!=previous.get('input_processing','merge') and bindings:return None
        configuration=copy.deepcopy(stage)
        for field,group in bindings.items():
            refs=input_sources(group);old_refs=input_sources(old_bindings[field])
            identities=lambda values:{(r.get('stage'),r.get('asset')) for r in values}
            if identities(refs)!=identities(old_refs):return None
            if all('stage' in r and r.get('selector','auto')=='auto' for r in refs):
                # Docking's automatic input means the current source selection,
                # including newly produced compounds/PDBs. Restoring yesterday's
                # explicit file list here can conceal those additions entirely.
                if stage['operation'] not in ('redocking','docking_vina','docking_dock6','prepare_structures'):
                    configuration['bindings'][field]=copy.deepcopy(old_bindings[field])
            elif refs!=old_refs:return None
        if 'input_processing' not in configuration and 'input_processing' in previous:
            configuration['input_processing']=previous['input_processing']
        return configuration

    def _reuse_stage(self, project_id, user_id, stage, results, software, stages,history=None):
        if history is None:
            from .published_results import histories
            history=histories(self.store,project_id,compact=stage['operation'] in ('consensus','docking_vina','docking_dock6','redocking'))
        from .published_results import retained_configuration,compatible_configuration,adopted,ReviewHistory,_hydrate
        from .result_state import digest
        from .provenance import reusable
        for run_id,snapshot in history:
            for old in snapshot:
                if old['id']!=stage['id']:continue
                if not reusable(old):continue  # ADR-012: never adopted automatically.
                configuration=retained_configuration(self.store,project_id,stage,old,snapshot,results)
                if configuration is not None:
                    if isinstance(history,ReviewHistory):old=_hydrate(self.store,run_id,old)
                    cached=adopted(old,run_id)
                    key=digest(dict(policy='published_result_v1',request=cached['reuse_provenance']['request_signature'],
                        artifacts=cached['artifact_manifest'],source_run_id=cached['reused_from_run']))
                    return configuration,key,cached
        for run_id,snapshot in history:
            for old in snapshot:
                if old['id']!=stage['id'] or old['status']!='succeeded' or not old.get('artifacts'):continue
                configuration=compatible_configuration(stage,old,snapshot,results)
                if configuration is None:continue
                try:
                    key=self._cache_key(project_id,user_id,execution_stage(configuration,'curated'),results,software,pipeline=execution_context(stages))
                    cached=self._cached_stage(project_id,user_id,configuration,key,software)
                except (OSError,ValueError,KeyError):continue
                if cached:return configuration,key,cached
        return None

    def _save_expanded_inputs(self,project_id,user_id,previous,expanded):
        """Audit inferred growth without overwriting a collaborator's newer choice."""
        from .project_state import snapshot,record
        from .analysis_selection import FIELDS
        field=FIELDS[expanded['operation']][0]
        with self.store.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            self.store._require_user(user_id,project_id,'editor')
            pipeline=json.loads(db.execute('SELECT pipeline FROM projects WHERE id=?',(project_id,)).fetchone()[0])
            current=next((s for s in pipeline if s['id']==previous['id']),None)
            if not current or current['operation']!=previous['operation'] or current.get('follow_inputs') is False:return
            if current.get('bindings',{}).get(field)!=previous.get('bindings',{}).get(field):return
            before=snapshot(self.store,db,project_id)
            current['bindings'][field]=copy.deepcopy(expanded['bindings'][field])
            if 'follow_inputs' in expanded:current['follow_inputs']=expanded['follow_inputs']
            db.execute('UPDATE projects SET pipeline=?,revision=revision+1,updated=? WHERE id=?',
                (json.dumps(pipeline),time.time(),project_id))
            record(self.store,db,project_id,user_id,'follow_analysis_inputs','Novos conjuntos incluídos: '+current['name'],before)

    def _run(self, run_id, project_id, user_id, stages):
        state = self._active[run_id]
        state['stages']=stages
        results = {s['id']:s['artifacts'] for s in stages if s['status']=='succeeded'}
        try:
            from .stage_cache import runtime_packages
            operation_digest.cache_clear();runtime_packages.cache_clear()
            software=implementation_digest() + ':' + str(self.worker_python or os.sys.executable)
            state['cache_software']=software
            from .published_results import histories
            published_history=histories(self.store,project_id,compact=any(
                item['operation'] in ('consensus','docking_vina','docking_dock6','redocking') for item in stages)) if state.get('reuse_results',True) else []
            run_dir = self.store.project_dir(project_id) / 'runs' / run_id
            run_dir.mkdir(parents=True,exist_ok=True)
            self._update(run_id,'running',stages)
            by_id = {item['id']:item for item in stages}
            for item in stages:
                if state['event'].is_set():
                    raise InterruptedError('Execução cancelada.')
                self.store._require_user(user_id,project_id,'editor')
                if item['status'] in ('skipped','succeeded','failed'):
                    continue
                if state.get('pause_event') and state['pause_event'].is_set():raise RunPaused()
                stage = configured_inputs(item['configuration'])
                item['configuration']=stage
                dependencies = stage_dependencies(stage)
                item['input_mode']='curated'
                item['requires_curation']=requires_curation(stage)
                unavailable = [by_id[source]['name'] for source in dependencies if by_id[source]['status'] != 'succeeded']
                if unavailable:
                    item.update(status='skipped', error='Esta etapa depende de blocos que não concluíram: ' + ', '.join(sorted(unavailable)))
                    self._update(run_id,'running',stages)
                    continue
                if stage['operation'] in ('similarity','graphs'):
                    from .analysis_selection import expand_selection
                    if 'analysis_history' not in state:
                        with self.store.connect() as db:
                            state['analysis_history']=[json.loads(row[0]) for row in db.execute(
                                "SELECT stages FROM runs WHERE project_id=? AND status='succeeded' ORDER BY created DESC",(project_id,))]
                    expanded,changes=expand_selection(stage,[s for s in stages if s['status']=='succeeded'],state['analysis_history'])
                    if changes:
                        self._save_expanded_inputs(project_id,user_id,stage,expanded)
                        stage=expanded;item.update(configuration=stage,input_expansions=changes,
                            requires_curation=requires_curation(stage))
                # A saved filename may disappear after regenerating MOL/SIM
                # instead of an old FULL export. Ask for a new explicit choice
                # without discarding or rerunning the completed producers.
                from .artifacts import validate_reference
                missing_selection=False
                for group in stage.get('bindings',{}).values():
                    for ref in input_sources(group):
                        if 'stage' not in ref or ref.get('selector','auto')=='auto':continue
                        try:validate_reference(ref,results.get(ref['stage'],[]))
                        except (ValueError,FileNotFoundError):missing_selection=True
                if missing_selection:
                    item.update(requires_curation=True,curation_confirmed=False,
                        selection_notice='Os arquivos selecionados anteriormente não estão disponíveis. Revise as entradas usando os conjuntos atuais.')
                else:item.pop('selection_notice',None)
                if stage['operation']=='consensus':
                    item.update(status='running',started_at=time.time(),progress={
                        'message_key':'consensus.checking','message_args':{},
                        'message':'Verificando os resultados disponíveis para o consenso…'})
                    self._update(run_id,'running',stages)
                reusable=self._reuse_stage(project_id,user_id,stage,results,software,stages,published_history) if state.get('reuse_results',True) and not missing_selection else None
                if reusable:
                    stage,key,cached=reusable
                    item.update(configuration=stage,curation_confirmed=True)
                if item.get('requires_curation') and not item.get('curation_confirmed') and not stage.get('provided_results'):
                    item.update(status='awaiting_input',error=None)
                    message=f'Configure o bloco “{item["name"]}” e escolha os arquivos de entrada para continuar o pipeline.'
                    with self._lock:
                        if state['event'].is_set():raise InterruptedError('Execução cancelada.')
                        if state.get('pause_event') and state['pause_event'].is_set():raise RunPaused()
                        self._update(run_id,'awaiting_input',stages,message)
                        self._active.pop(run_id,None)
                    return
                stage = execution_stage(stage,item.get('input_mode'))
                item['status'] = 'running'
                if stage['operation']!='consensus' or not item.get('started_at'):
                    item['started_at'] = time.time()
                self._update(run_id,'running',stages)
                try:
                    if not reusable:
                        request={}
                        key=self._cache_key(project_id,user_id,stage,results,software,pipeline=execution_context(stages),describe=request)
                        if request.get('components'):item['cache_components']=request['components']
                        refusals=[]
                        enabled=state.get('reuse_results',True)
                        cached=self._cached_stage(project_id,user_id,stage,key,software,refusals) if enabled else None
                        item['reuse_decision']=(refusals[0] if not cached and refusals else
                            self._stage_decision(project_id,stage['id'],key,request.get('components'),cached,enabled=enabled))
                    else:
                        item['reuse_decision']=self._stage_decision(project_id,stage['id'],key,None,cached,enabled=True)
                    if cached:
                        if cached.get('reuse_kind')=='published_result':
                            event(get_logger('backend'),'stage.results_preserved','Resultados concluídos preservados sem reprocessamento.',
                                project_id=project_id,run_id=run_id,stage_id=stage['id'],configuration=cached.get('reuse_provenance'))
                        artifacts=cached['artifacts']
                        item.update(reused=True,reused_from_run=cached['reused_from_run'],
                                    artifact_manifest=cached['artifact_manifest'])
                        if cached.get('log_path'):
                            item['log_path']=cached['log_path']
                    else:
                        artifacts = self._execute_stage(run_id,project_id,user_id,item,stages,run_dir,results,state)
                        item['artifact_manifest']=artifact_manifest(artifacts)
                    item['cache_key']=key
                    item['processing_version']=cached.get('processing_version') if cached else operation_digest(stage['operation'])
                    item['producer_software']=(cached.get('producer_software') or cached.get('cache_software')) if cached else software
                    if cached and cached.get('adopted_processing_version'):item['adopted_processing_version']=cached['adopted_processing_version']
                    item['cache_software']=software
                    item['software_version']=software.split(':',1)[0]
                    if cached and cached.get('artifact_records'):item['artifact_records']=copy.deepcopy(cached['artifact_records'])
                    if cached:
                        for group in ('_review_input_groups','_review_naming_groups'):
                            if group in cached:item[group]=copy.deepcopy(cached[group])
                    if cached and cached.get('input_files'):item['input_files']=cached['input_files']
                    if cached and cached.get('input_manifest'):item['input_manifest']=cached['input_manifest']
                    if cached and cached.get('source_manifest'):item['source_manifest']=cached['source_manifest']
                    if cached:item['processing_runtime']=cached.get('processing_runtime')
                    if cached and cached.get('provided'):item['provided']=True
                    if cached and cached.get('excluded_records'):item['excluded_records']=cached['excluded_records']
                    if cached and cached.get('redocking_failures'):item['redocking_failures']=cached['redocking_failures']
                    if cached and cached.get('redocking_reused'):item['redocking_reused']=cached['redocking_reused']
                    if cached:
                        for name in ('docking_failures','docking_accounting'):
                            if name in cached:item[name]=copy.deepcopy(cached[name])
                    if cached:
                        for name in ('md_pairs','md_failures','md_reused'):
                            if name in cached:item[name]=cached[name]
                    if cached and cached.get('batches'):item['batches']=cached['batches']
                    if cached and cached.get('pdb_reviews'):item['pdb_reviews']=copy.deepcopy(cached['pdb_reviews'])
                    if cached:
                        for name in ('reuse_kind','reuse_provenance','publication_run_id'):
                            if name in cached:item[name]=copy.deepcopy(cached[name])
                    if state['event'].is_set():
                        raise InterruptedError('Execução cancelada.')
                    self.store._require_user(user_id,project_id,'editor')
                except (AccessDenied,InterruptedError,RunPaused):
                    raise
                except Exception as exc:
                    get_logger('backend').exception('Pipeline stage failed: %s', exc, extra={'event': 'stage.failed',
                        'run_id': run_id, 'project_id': project_id, 'stage_id': stage['id'], 'operation': stage['operation'], **diagnose_exception(exc)})
                    item.update(status='failed',error=str(exc),finished_at=time.time())
                    self._update(run_id,'running',stages)
                    continue
                item.update(status='skipped' if item.get('skip_reason') else 'succeeded',
                            artifacts=artifacts,finished_at=time.time())
                if item.get('skip_reason'):item['error']=item['skip_reason']
                else:results[stage['id']] = artifacts
                self._update(run_id,'running',stages)
            for entry in stages:entry.pop('pause_requested',None)
            self._report_reuse(run_id,stages)
            failed = [item for item in stages if item['status'] == 'failed']
            if failed:
                error = '\n'.join(f'{item["name"]}: {item["error"]}' for item in failed)
                self._update(run_id,'failed',stages,error)
            else:
                self._update(run_id,'succeeded',stages)
        except RunPaused:
            pending=next((s for s in stages if s['status'] in ('running','queued','awaiting_input')),None)
            for entry in stages:entry.pop('pause_requested',None)
            if pending:
                pending.update(status='awaiting_input',pause_reason='user',error=None)
                self._update(run_id,'awaiting_input',stages,'Execução pausada. Analise os resultados e continue quando desejar.')
            else:self._update(run_id,'succeeded',stages)
        except Exception as exc:
            get_logger('backend').exception('Pipeline failed: %s', exc, extra={'event': 'pipeline.failed', 'run_id': run_id, 'project_id': project_id, **diagnose_exception(exc)})
            cancelled = state['event'].is_set() or isinstance(exc,InterruptedError)
            for item in stages:
                if item['status'] in ('running','awaiting_input'):
                    item['status'] = 'cancelled' if cancelled else 'failed'
                    item['error'] = str(exc)
                    item['finished_at'] = time.time()
                elif item['status'] == 'queued':
                    item.update(status='skipped',error='A execução foi cancelada antes desta etapa.' if cancelled else
                                'A execução foi interrompida antes desta etapa: ' + str(exc))
            self._update(run_id,'cancelled' if cancelled else 'failed',stages,str(exc))
        finally:
            with self._lock:
                if self._active.get(run_id) is state:self._active.pop(run_id,None)

    def _validate_analysis_selection(self, project_id, stage, results, pipeline):
        """Check selections without hashing, cleaning or copying large tables.

        Molecular preparation belongs to the worker, after the run is queued.
        Keeping it out of resume also keeps the service lock available.
        """
        from .artifacts import validate_reference
        from .input_validation import validate_file
        stage = copy.deepcopy(stage)
        for field, group in stage.get('bindings', {}).items():
            kind = ('similarity' if field == 'similarity_path' else
                    'fingerprints' if stage['operation'] == 'similarity' else 'compounds')
            for ref in input_sources(group):
                if 'stage' in ref:
                    files = results.get(ref['stage'], [])
                    path = validate_reference(ref, files)
                    if ref.get('artifact_id') or (path is not None and ref.get('selector','auto')!='auto'
                                                  and not matches_selector(path,ref['selector'])):
                        ref['selector'] = selector_for(path, files)
                else:
                    with self.store.connect() as db:
                        asset = db.execute('SELECT path FROM assets WHERE project_id=? AND id=?',
                                           (project_id, ref['asset'])).fetchone()
                    if asset is None:raise AccessDenied('Arquivo não autorizado.')
                    path = asset['path']
                validate_file(self.store.scoped_path(project_id, path), kind, validate_rows=False)
        if stage['operation'] == 'similarity':
            from .fingerprint_selection import generated_kind
            if stage.get('input_processing') in ('individual','both'):
                for variant, _ in self._variants(project_id, stage, results):
                    generated_kind(variant, pipeline, results)
            else:generated_kind(stage, pipeline, results)
        elif stage['operation'] == 'graphs':
            from .graph_inputs import GraphInputs
            entries = GraphInputs(self.store, project_id, pipeline, results).resolve(stage)['graph_inputs']
            if stage.get('input_processing') in ('merge','both') and len({
                    (entry.get('metric', 'pronta'), entry.get('fingerprint', 'morgan')) for entry in entries}) > 1:
                raise ValueError('Mescle apenas similaridades com a mesma métrica e fingerprint.')

    def resume(self, token, run_id, configuration):
        """Confirm one pending stage without rerunning completed retrievals."""
        configuration=execution_stage(configuration,'curated')
        if configuration.get('operation')=='redocking' and not configuration.get('provided_results'):
            from .redocking_config import validate_pairs,effective_preparation
            validate_pairs(configuration['parameters'].get('pdb_codes'),effective_preparation(configuration['parameters']))
        run = self.store.get_run(token,run_id)
        self.store.project(token,run['project_id'],'editor')
        user = self.store.user(token)
        if run['status']!='awaiting_input':raise ValueError('Esta execução não está aguardando seleção de arquivos.')
        stages=run['stages'];pending=next(s for s in stages if s['status']=='awaiting_input')
        if configuration.get('id')!=pending['id'] or configuration.get('operation')!=pending['operation']:
            raise ValueError('Configure o bloco indicado pela execução.')
        if not stage_dependencies(configuration).issubset({s['id'] for s in stages if s['status']=='succeeded'}):
            raise ValueError('Escolha arquivos de blocos já concluídos nesta execução.')
        if not configuration.get('enabled',True) or configuration.get('provided_results'):
            raise ValueError('Mantenha este bloco ativo e selecione suas entradas para executá-lo.')
        candidate=[configuration if s is pending else s['configuration'] for s in stages]
        validate_pipeline(candidate)
        # Native/chemical input validation can be expensive. It must not prevent
        # cancel, pause or monitoring of this or another run.
        validated_snapshot=json.dumps(stages,sort_keys=True)
        context=[dict(c,_execution_batches=s.get('batches',[]),
                      _execution_artifact_records=s.get('artifact_records',[]))
                 for c,s in zip(candidate,stages)]
        for group in configuration.get('bindings',{}).values():
            if any('stage' in ref and ref.get('selector','auto')=='auto' for ref in input_sources(group)):
                raise ValueError('Escolha explicitamente os arquivos de entrada deste bloco antes de continuar.')
        self._validate_parameters(run['project_id'],configuration,partial=True)
        results={s['id']:s['artifacts'] for s in stages if s['status']=='succeeded'}
        if configuration['operation'] in ('fingerprints', 'similarity', 'graphs'):
            self._validate_analysis_selection(run['project_id'],configuration,results,context)
        elif configuration.get('input_processing') in ('individual','both'):
            for variant,_ in self._variants(run['project_id'],configuration,results):
                with self.store.connect() as db:
                    current=db.execute('SELECT status FROM runs WHERE id=?',(run_id,)).fetchone()
                if current is None or current[0]!='awaiting_input':
                    raise ValueError('Esta execução não está aguardando seleção de arquivos.')
                self._resolve(run['project_id'],user['id'],variant,results,cache_only=True,pipeline=context)
        else:self._resolve(run['project_id'],user['id'],configuration,results,cache_only=True,pipeline=context)
        with self._lock:
            if self._closed:raise RuntimeError('A aplicação está sendo encerrada.')
            run = self.store.get_run(token,run_id)
            if run['status']!='awaiting_input':raise ValueError('Esta execução não está aguardando seleção de arquivos.')
            if json.dumps(run['stages'],sort_keys=True)!=validated_snapshot:
                raise ValueError('Os resultados foram alterados. Revise a confirmação antes de salvar.')
            stages = run['stages']
            pending = next(s for s in stages if s['status']=='awaiting_input')
            if configuration.get('id')!=pending['id'] or configuration.get('operation')!=pending['operation']:
                raise ValueError('Configure o bloco indicado pela execução.')
            if not configuration.get('enabled',True) or configuration.get('provided_results'):
                raise ValueError('Mantenha este bloco ativo e selecione suas entradas para executá-lo.')
            completed={s['id'] for s in stages if s['status']=='succeeded'}
            if not stage_dependencies(configuration).issubset(completed):
                raise ValueError('Escolha arquivos de blocos já concluídos nesta execução.')
            candidate=[configuration if s is pending else s['configuration'] for s in stages]
            validate_pipeline(candidate)
            project=self.store.project(token,run['project_id']);saved=project['pipeline']
            proposed=[configuration if s['id']==configuration['id'] else s for s in saved]
            if self.store.result_removal_plan(token,run['project_id'],proposed)['affected']:
                raise ValueError('Confirme a invalidação dos resultados antes de salvar esta alteração.')
            # Curated input choices are durable project configuration, rather
            # than a run-only override that would look like a later edit.
            if proposed!=saved:
                self.store.save_pipeline(token,run['project_id'],proposed,project['revision'])
            pending.pop('pause_reason',None)
            pending.pop('pause_requested',None)
            pending.update(configuration=copy.deepcopy(configuration),name=configuration['name'],input_mode='curated',
                           status='queued',curation_confirmed=True,error=None)
            state={'event':threading.Event(),'manager':None,'job_id':None,'reuse_results':pending.get('reuse_results',True),'stages':stages,'pause_event':threading.Event()}
            self._active[run_id]=state
            try:
                self._update(run_id,'queued',stages)
                self._executor.submit(self._run,run_id,run['project_id'],user['id'],stages)
            except Exception:
                self._active.pop(run_id,None)
                pending.update(status='awaiting_input',curation_confirmed=False)
                self._update(run_id,'awaiting_input',stages,'Não foi possível continuar. Tente novamente.')
                raise
        return self.store.get_run(token,run_id)

    def pause(self,token,run_id):
        run=self.store.get_run(token,run_id)
        self.store.project(token,run['project_id'],'editor')
        with self._lock:
            state=self._active.get(run_id)
            if state is not None:
                state.setdefault('pause_event',threading.Event()).set()
                current=next((s for s in state.get('stages',[]) if s['status'] in ('running','queued')),None)
                if current:current['pause_requested']=True
                # Never resurrect a run that completed concurrently, or replace
                # scientific checkpoints with the callback's older snapshot.
                with self.store.connect() as db:
                    db.execute('BEGIN IMMEDIATE')
                    row=db.execute('SELECT status,stages FROM runs WHERE id=?',(run_id,)).fetchone()
                    if row and row['status'] in ('queued','running'):
                        saved=json.loads(row['stages'])
                        pending=next((s for s in saved if s['status'] in ('running','queued')),None)
                        if pending:
                            pending['pause_requested']=True
                            db.execute('UPDATE runs SET stages=?,error=?,updated=? WHERE id=?',
                                (json.dumps(saved),'Pausa solicitada. A operação atual será concluída antes da pausa.',time.time(),run_id))
        return self.store.get_run(token,run_id)

    def continue_run(self,token,run_id):
        run=self.store.get_run(token,run_id);self.store.project(token,run['project_id'],'editor');user=self.store.user(token)
        with self._lock:
            if self._closed:raise RuntimeError('A aplicação está sendo encerrada.')
            run=self.store.get_run(token,run_id)
            if run['status']!='awaiting_input' or run_id in self._active:raise ValueError('A execução não está pausada para análise.')
            stages=run['stages'];pending=next((s for s in stages if s.get('pause_reason')=='user'),None)
            if pending is None:raise ValueError('Configure as entradas do próximo bloco antes de continuar.')
            pending.pop('pause_reason',None);pending.update(status='queued',error=None)
            state=dict(event=threading.Event(),manager=None,job_id=None,reuse_results=pending.get('reuse_results',True),stages=stages,pause_event=threading.Event())
            self._active[run_id]=state
            try:
                self._update(run_id,'queued',stages)
                self._executor.submit(self._run,run_id,run['project_id'],user['id'],stages)
            except BaseException:
                self._active.pop(run_id,None);pending.update(status='awaiting_input',pause_reason='user')
                self._update(run_id,'awaiting_input',stages);raise
        return self.store.get_run(token,run_id)

    def cancel(self, token, run_id):
        run = self.store.get_run(token,run_id)
        self.store.project(token,run['project_id'],'editor')
        with self._lock:
            state = self._active.get(run_id)
            if state:
                state['event'].set()
                if state['manager'] and state['job_id']:
                    state['manager'].cancel(state['job_id'])
            else:
                run=self.store.get_run(token,run_id)
                if run['status']=='awaiting_input':
                    for item in run['stages']:
                        if item['status']=='awaiting_input':item.update(status='cancelled',error='Execução cancelada.',finished_at=time.time())
                        elif item['status']=='queued':item.update(status='skipped',error='A execução foi cancelada antes desta etapa.')
                    self._update(run_id,'cancelled',run['stages'],'Execução cancelada.')

    def close(self):
        with self._lock:
            self._closed = True
            for state in self._active.values():
                state['event'].set()
        self._executor.shutdown(wait=True)
        self._owner.close()
