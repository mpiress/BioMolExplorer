"""Content-based reuse of project stage results, independent of canvas positions."""
import sys
import shutil
import hashlib
import json
import os
from pathlib import Path
from functools import lru_cache

from .catalog import PATH_FIELDS, template_names
from .paths import SOURCE_ROOT
from .templates import RESOURCE_ROOT
from .bindings import dependencies


# ``validate_file`` is a dispatcher: one branch per artifact kind, each branch
# importing the reader of that kind locally. ``operation_digest`` seeds it into
# every operation and walks it syntactically -- ``ast`` over the whole file,
# not the branch that runs -- so without a rule every identity carries the
# reader of every kind. A comment in the ZINC reader then moved the identity of
# ``admet``, which can only ever be given a compound table, and each such move
# costs a hand-written audit of the compatibility map (#154).
#
# What decides a branch is the contract, not the name of an operation:
# ``INPUT_PORTS`` says which kinds an operation may be given and
# ``output_kind`` says which it produces, and ``kind_readers`` turns a set of
# kinds into the operations that may read one. Two maps say what serves which
# kind.
#
# ``KIND_MODULES`` is module-level: these files exist only to serve their own
# kinds, so they stay out of a non-reader's closure whatever door leads to
# them. The MD family was already excluded this way, but by the name
# ``dynamics_dock6``, which covered less than it runs: ``gnina_rescoring`` and
# ``pose_validation`` accept ``receptor_pdb`` and ``molecular_poses``, and both
# kinds reach ``md_inputs.validate_structure``, so hardening that validation
# did not invalidate a rescoring made under the loose rule. Keyed by kind,
# ``md_inputs`` now belongs to those two closures as well. ``gnina_engine`` is
# the case #149 decided, reached by a second door in ``docking_data.score``:
# for a bare pose folder, ``consensus_io.read_scores`` falls through to
# ``read_results(folder,'gnina')`` and the number that enters the ECR ranking
# is produced by ``pose_metrics``, so the consensus depends on the engine
# scientifically and not by passing through.
#
# ``DISPATCH_READERS`` is door-level: these files serve other purposes too, and
# other operations import them for those purposes, so only the dispatcher's
# branch is gated. Blocking them by module would hide a dependency that is
# real at another door, which is the failure that serves old results as new.
# ``visualizations`` is reached by ``wrappers/admet.py``, by
# ``caad/complex_network.py`` and by ``docking_preparation``, and keeps moving
# the identity of everything that draws a picture.
#
# Gating a door is only sound where the branch cannot run at all. Two branches
# are reachable from outside the operation's own ports, and were checked:
# ``md_inputs.validate_structure`` passes ``structures`` back into the
# dispatcher, but refuses anything but ``.pdb`` before it, and
# ``read_selected`` is imported only for ``.cif``/``.mmcif``; and
# ``molecule_quality.sanitize_csv`` infers the kind from the table's own
# columns, which reaches only the CSV branches, where nothing is imported.
# ``UNGATED`` holds the branch where no set of kinds describes who may run it.
#
# An import added to the dispatcher and declared in none of the three maps
# stays in every closure: the default errs towards invalidating too much, and
# ``tests/test_stage_cache.py`` (``DispatcherClosureTests``) fails until
# somebody declares the kind it serves, or why it cannot be gated, on purpose.
DISPATCHER='biomolexplorer.input_validation'
KIND_MODULES={
    'biomolexplorer.md_inputs':frozenset({'receptor_pdb','molecular_poses'}),
    'biomolexplorer.md_analysis':frozenset({'dynamics'}),
    'biomolexplorer.md_cache':frozenset({'dynamics'}),
    'biomolexplorer.md_cofactor_support':frozenset({'dynamics'}),
    'biomolexplorer.md_config':frozenset({'dynamics'}),
    'biomolexplorer.md_consensus':frozenset({'dynamics'}),
    'biomolexplorer.md_engine':frozenset({'dynamics'}),
    'biomolexplorer.md_residue_support':frozenset({'dynamics'}),
    'biomolexplorer.md_results':frozenset({'dynamics'}),
    'biomolexplorer.md_semantic':frozenset({'dynamics'}),
    'biomolexplorer.md_torsion_support':frozenset({'dynamics'}),
    'biomolexplorer.gnina_engine':frozenset({'gnina','gnina_docking'}),
}
DISPATCH_READERS={
    'biomolexplorer.structure_selection':frozenset({'structures'}),
    'biomolexplorer.zinc_retrieval':frozenset({'zinc_urls'}),
}
# Declared and deliberately not gated: the kind is reachable from outside the
# operation's own ports, so no set of kinds describes who may run the branch.
UNGATED={
    'biomolexplorer.visualizations':
        'validate_bundle sends any image or exported view inside a bundle of '
        'any kind to the visualization branch, so every operation that takes a '
        'bundle can run load_view, whatever its ports declare.',
}


@lru_cache(maxsize=None)
def kind_readers(kinds):
    """Operations the contract lets be given one of these kinds, or produce one."""
    from .artifact_contracts import INPUT_PORTS
    from .input_validation import output_kind
    from .operations import OPERATIONS
    readers=set()
    for operation in OPERATIONS:
        accepted=set()
        for port in INPUT_PORTS.get(operation,{}).values():accepted|=set(port)
        if accepted&kinds or output_kind(operation) in kinds:readers.add(operation)
    return frozenset(readers)


def file_digest(path):
    with Path(path).open('rb') as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
        return digest.hexdigest()


def artifact_manifest(artifacts):
    return {str(Path(path).resolve()): file_digest(path) for path in artifacts}


def manifest_matches(manifest):
    if not manifest:
        return False
    try:
        return all(file_digest(path) == digest for path, digest in manifest.items())
    except OSError:
        return False


@lru_cache(maxsize=256)
def _runtime_digest(path, signature):
    return file_digest(path)


def runtime_manifest(operation, parameters, worker_python=None):
    """Native software changes also invalidate whole-stage hits."""
    if operation not in ('redocking','prepare_structures','docking_vina','docking_dock6','docking_gnina'):
        return {}
    binary=Path(worker_python or sys.executable).resolve()
    search=str(binary.parent)+os.pathsep+os.environ.get('PATH','')
    # Docking and redocking prepare exclusively with Chimera, including saved
    # auto/python options. Hash the tools actually executed, not external AmberTools.
    names=['obabel','chimera']
    if operation=='docking_vina' or operation=='redocking' and parameters.get('redocking_engine','vina')=='vina':
        names.append('vina')
    files={name:shutil.which(name,path=search) for name in names}
    if operation=='docking_gnina':
        # The engine is found the way the block will find it, not on the PATH
        # alone: a locally built GNINA is the usual case, and the build that
        # produced a result is part of what the result means.
        from .gnina_tools import gnina_executable
        found=gnina_executable(parameters.get('gnina_path'))
        files['gnina']=str(found) if found else None
    if (operation=='docking_dock6' or operation=='redocking' and parameters.get('redocking_engine','vina')=='dock6') and parameters.get('dock6_app_path'):
        root=Path(parameters['dock6_app_path'])
        for folder in ('bin','parameters'):
            for path in sorted((root/folder).glob('*')):
                if path.is_file():files[str(path.relative_to(root))]=str(path)
    # Conda records identify the worker's Python extension builds without
    # importing scientific libraries on the UI/scheduler thread.
    for path in sorted((binary.parent.parent/'conda-meta').glob('*.json')):
        if path.name.startswith(('vina-','rdkit-','openbabel-','numpy-','pymol-open-source-')):
            files['package:'+path.name]=str(path)
    result={}
    for name,path in files.items():
        if path is None:result[name]=None;continue
        stat=Path(path).stat()
        result[name]=_runtime_digest(path,(stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns))
    return result


def implementation_digest():
    digest = hashlib.sha256()
    for name in ('artifact_naming.py','artifacts.py'):
        digest.update((SOURCE_ROOT/'biomolexplorer'/name).read_bytes())
    for name in ('structure_selection.py','amber_preparation.py','native_preparation.py'):
        digest.update((SOURCE_ROOT/'biomolexplorer'/name).read_bytes())
    digest.update((SOURCE_ROOT/'biomolexplorer/preparation_failures.py').read_bytes())
    for name in ('docking_preparation.py','docking_data.py','dock6_validation.py','ligand_mol2.py','chimera_preparation.py','structure_sanitation.py','admet_outputs.py','molecular_surface.py','pdb_ligands.py','redocking_preparation.py','redocking_cache.py','redocking_dock6.py','redocking_config.py'):
        digest.update((SOURCE_ROOT/'biomolexplorer'/name).read_bytes())
    for folder in ('caad', 'crawlers', 'kernel', 'wrappers'):
        for path in sorted((SOURCE_ROOT / folder).rglob('*.py')):
            digest.update(str(path.relative_to(SOURCE_ROOT)).encode())
            digest.update(path.read_bytes())
    for name in ('operations.py','pipeline.py','input_validation.py','molecule_quality.py','fingerprint_selection.py','graph_inputs.py','docking_inputs.py','visualizations.py','admet_config.py','admet_predictors.py','admet_ai_runner.py','egg_plot.py','vina_session.py','vina_batch.py','calculation_cache.py'):
        digest.update((SOURCE_ROOT / 'biomolexplorer' / name).read_bytes())
    return compatible_processing_digest(digest.hexdigest())


@lru_cache(maxsize=32)
def operation_digest(operation):
    """Version only the scientific implementation and its local import closure."""
    import ast
    from .operations import OPERATIONS
    spec=OPERATIONS.get(operation)
    # This module also contains RMSD/docking and graph code. Hashing its entire
    # import closure would invalidate fingerprints after an unrelated Vina fix.
    focused={
        'fingerprints':{'wrappers/molecular_analyzer.py':['generate_fingerprints'],
                        'kernel/descriptors.py':['Descriptors.__init__','Descriptors.get_fingerprints','Descriptors.compute_morgan_fingerprints',
                            'Descriptors.morgan_worker','Descriptors.compute_maccs_fingerprints','Descriptors.maccs_worker',
                            'Descriptors.compute_pharmacophore_fingerprints','Descriptors.pharmacophore_worker']},
        'similarity':{'wrappers/molecular_analyzer.py':['compute_similarity','read_filters'],
                      'kernel/descriptors.py':['MolSimilarity','similarityFunctions','fingerprints']}}
    if operation in focused and spec and spec.module=='wrappers.molecular_analyzer':
        digest=hashlib.sha256(b'focused-science-v1')
        for filename,names in focused[operation].items():
            tree=ast.parse((SOURCE_ROOT/filename).read_bytes())
            selected_nodes=[]
            for name in names:
                nodes=tree.body
                for part in name.split('.'):
                    selected=next(n for n in nodes if getattr(n,'name',None)==part)
                    nodes=getattr(selected,'body',[])
                digest.update(name.encode());digest.update(ast.dump(selected,include_attributes=False).encode())
                selected_nodes.append(selected)
            referenced={n.id for selected in selected_nodes for n in ast.walk(selected) if isinstance(n,ast.Name)}
            for node in tree.body:
                if isinstance(node,(ast.Import,ast.ImportFrom)) or isinstance(node,(ast.Assign,ast.AnnAssign)) and any(
                        isinstance(child,ast.Name) and child.id in referenced for child in ast.walk(node)):
                    digest.update(ast.dump(node,include_attributes=False).encode())
        helpers=['molecular_parsing.py','molecule_quality.py','input_validation.py','storage.py']
        if operation=='fingerprints':helpers+=['molecular_cache.py']
        for name in helpers:digest.update((SOURCE_ROOT/'biomolexplorer'/name).read_bytes())
        # The focused path is still this operation's identity, so it asks the
        # map the same question the general path asks, naming the operation.
        return compatible_processing_digest(digest.hexdigest(),operation)
    pending=[spec.module] if spec else []
    pending+=['biomolexplorer.input_validation','biomolexplorer.molecule_quality']
    infrastructure={'workspace','pipeline','jobs','stage_cache','result_sync','clear_results','preparation_resources',
                    'project_state','project_folders','project_archive','project_merge','config','contracts','catalog','operations',
                    'bindings','paths','diagnostics','logging','progress','storage','artifacts','artifact_choices','artifact_naming',
                    'result_origins','result_files'}
    visited=set();digest=hashlib.sha256(b'operation-contract-v2')
    while pending:
        module=pending.pop()
        # See KIND_MODULES: a file that exists only to serve certain kinds is
        # not a dependency of an operation that can never be given one.
        served=KIND_MODULES.get(module)
        if served is not None and operation not in kind_readers(served):continue
        if module.startswith('biomolexplorer.ui.') or module.startswith('biomolexplorer.') and module.split('.')[1] in infrastructure:continue
        if module in visited:continue
        visited.add(module);path=SOURCE_ROOT.joinpath(*module.split('.')).with_suffix('.py')
        if not path.is_file():path=SOURCE_ROOT.joinpath(*module.split('.'),'__init__.py')
        if not path.is_file():continue
        data=path.read_bytes();digest.update(module.encode());digest.update(data)
        tree=ast.parse(data)
        for node in ast.walk(tree):
            names=[]
            if isinstance(node,ast.Import):names=[a.name for a in node.names]
            elif isinstance(node,ast.ImportFrom):
                base=node.module or ''
                if node.level:base='.'.join(module.split('.')[:-node.level])+('.'+base if base else '')
                # See DISPATCH_READERS: the dispatcher holds one branch per
                # kind, and the branch for a kind this operation can never be
                # given is not a dependency of it.
                served=DISPATCH_READERS.get(base) if module==DISPATCHER else None
                if served is not None and operation not in kind_readers(served):continue
                names=[base]+[base+'.'+a.name for a in node.names]
            pending.extend(sorted(n for n in names if n.split('.')[0] in ('biomolexplorer','wrappers','kernel','caad','crawlers')))
    if operation=='consensus':
        # The shared docking wrapper must not let an audited compatibility alias
        # for unchanged Vina/DOCK6 science revive a previous consensus model.
        digest.update(b'compound-consensus-target-balanced-ecr-v1')
    version=digest.hexdigest()
    return compatible_processing_digest(version,operation)


def compatible_processing_digest(version,operation=None):
    """Only exact, audited routing-only changes retain a scientific contract.

    The flat ``aliases`` map is indexed by the digest alone, and one digest can
    be the identity of several operations at once: at 2026-11-07 a single value
    was what ``retrieve_structures``, ``retrieve_compounds``, ``retrieve_zinc``
    and ``expand_similar_compounds`` all computed, because their closures were
    the same files.  Such a value cannot be aliased in the flat map -- it would
    have to name four canonicals -- so 214 of the 356 recoverable units of #78,
    and twelve of the thirteen superseded targets #42 left unrepaired, had no
    expressible repair at all.

    ``operation_aliases`` is the map for those: indexed by operation and then
    by digest, consulted first, and falling back to the flat map, which keeps
    meaning what it always meant -- this value, for any operation that computed
    it.  Nothing in the flat map is rewritten, because its order is the history
    of the file.
    """
    compatibility=RESOURCE_ROOT/'processing_compatibility.json'
    if not compatibility.is_file():return version
    document=json.loads(compatibility.read_text())
    if operation:
        qualified=document.get('operation_aliases',{}).get(operation,{})
        if version in qualified:return qualified[version]
    return document.get('aliases',{}).get(version,version)


def audited_identity(operation,recorded):
    """The earlier identity a result recorded, when an audit says it is today's.

    A result stores the identity of the code that produced it, and that literal
    is what a later release compares against.  An alias states that an edit
    changed no science, but it only maps the *computed* digest: a result that
    stored one of the superseded values reached nothing, so three phases of
    audited-compatible results stayed unreusable (#42).  This reconciles the
    two sides, and returns ``None`` when there is nothing to reconcile (the
    result already carries the current identity) or when no audited alias
    covers it -- which is the statement that the method may have changed, and
    the stage must be recomputed.
    """
    if not recorded:return None
    current=operation_digest(operation)
    if recorded==current:return None
    # The operation is passed on, so an audit can speak about a digest that
    # several operations once shared and say which one it belongs to (#78).
    return recorded if compatible_processing_digest(recorded,operation)==current else None


@lru_cache(maxsize=16)
def runtime_packages(python,include_models=False):
    """Read the scientific worker's versions, not the UI interpreter's packages."""
    import subprocess
    if not Path(python).is_file():return {'interpreter':python}
    code="import sys,json,importlib.metadata as m\nversions={}\nfor name in ['rdkit','numpy','pandas','scipy','networkx','biopython','torch','autogluon.tabular','admet-ai','chemprop','datasketch']:\n try: versions[name]=m.version(name)\n except m.PackageNotFoundError: pass\nmodels={}\n"
    if include_models:
        code+="import hashlib\nfrom pathlib import Path\ntry:\n distribution=m.distribution('admet-ai')\n for relative in distribution.files or []:\n  if Path(relative).suffix not in ('.pt','.ckpt','.pkl','.json','.py'):continue\n  path=distribution.locate_file(relative)\n  if not path.is_file():continue\n  digest=hashlib.sha256()\n  with path.open('rb') as stream:\n   for chunk in iter(lambda:stream.read(1048576),b''):digest.update(chunk)\n  models[str(relative)]=digest.hexdigest()\nexcept m.PackageNotFoundError:pass\n"
    code+="print(json.dumps(dict(python=sys.version,packages=versions,models=models)))"
    result=subprocess.run([python,'-c',code],capture_output=True,text=True,timeout=30,check=True)
    return json.loads(result.stdout)


def runtime_signature(operation,python,parameters):
    import os
    import shutil
    info=runtime_packages(python)
    groups={'fingerprints':('rdkit','numpy','pandas'),'similarity':('rdkit','numpy','pandas','scipy','datasketch'),
            'graphs':('rdkit','numpy','pandas','scipy','networkx'),
            'admet':('rdkit','numpy','pandas','scipy','torch','autogluon.tabular')}
    selected=groups.get(operation,('rdkit','numpy','pandas','biopython'))
    if operation=='admet' and parameters.get('prediction_backend','rdkit')!='admet_ai':selected=('rdkit','numpy','pandas','scipy')
    value=dict(python=info.get('python',python),packages={n:info.get('packages',{}).get(n) for n in selected},tools={})
    if operation=='admet' and parameters.get('prediction_backend')=='admet_ai':
        from .admet_predictors import isolated_python
        predictor=isolated_python()
        value['predictor']=runtime_packages(str(predictor or python),include_models=True)
    tools=[]
    if operation in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') or operation=='redocking' and parameters.get('prepare_complex',True):
        from .preparation_cache import tool_manifest
        value['tools'].update(tool_manifest(str(Path(python).parent)+os.pathsep+os.environ.get('PATH','')))
    if operation=='docking_vina' or operation=='redocking' and parameters.get('redocking_engine','vina')=='vina':tools+=['vina']
    if operation=='docking_dock6' or operation=='redocking' and parameters.get('redocking_engine')=='dock6':tools+=['dock6','grid','sphgen']
    if operation in ('gnina_rescoring','docking_gnina'):
        # The engine's own build, found the way the block will find it. A GNINA
        # rebuilt with other weights reports other numbers for the same pose, so
        # it must not be mistaken for a hit of the previous one.
        from .gnina_tools import gnina_executable
        found=gnina_executable(parameters.get('gnina_path'))
        value['tools']['gnina']=file_digest(str(found)) if found else None
    search=str(Path(python).parent)+os.pathsep+os.environ.get('PATH','')
    for name in tools:
        configured=Path(parameters.get('dock6_app_path') or '')/'bin'/name
        path=str(configured) if name in ('dock6','grid','sphgen') and configured.is_file() else shutil.which(name,path=search)
        if path:value['tools'][name]=file_digest(path)
    return value


def path_manifest(path):
    path = Path(path)
    if path.is_file():
        return {path.name: file_digest(path)}
    ignored = {'.biomolexplorer', '.calculation-cache', '.curation', '__pycache__', 'cache', 'logs', '.history', '.exports', '.input-cache', 'project.json', '.artifact-publication.json'}
    return {p.relative_to(path).as_posix(): file_digest(p) for p in sorted(path.rglob('*'))
            if p.is_file() and not (set(p.relative_to(path).parts) & ignored)}


def request_bindings(bindings):
    """Drop derived reference metadata, keeping the requested data identity.

    ``output_port`` is a typed label computed from the producer operation and
    the consumer input contract (``artifact_contracts.output_port``); it is
    never chosen by the user. Reopening a project created before typed
    references adds it to every legacy binding
    (``semantic_references.migrate_pipeline_references``), which otherwise
    changed every key and recomputed a whole pipeline that had not changed.
    The data itself stays pinned by ``stage``/``asset``, by the selector and by
    the resolved input manifest. A user-selectable port would have to be kept.
    """
    def scrub(value):
        if isinstance(value,list):return [scrub(item) for item in value]
        if not isinstance(value,dict):return value
        if 'sources' in value:return {k:(scrub(v) if k=='sources' else v) for k,v in value.items()}
        return {k:v for k,v in value.items() if k!='output_port'}
    return {field:scrub(group) for field,group in (bindings or {}).items()}


def stage_key(stage, parameters, inputs, software, *, processing_version=None):
    """The cache key of a stage: the SHA-256 of :func:`stage_configuration`."""
    return configuration_key(stage_configuration(stage, parameters, inputs, software,
                                                 processing_version=processing_version))


def configuration_key(config):
    encoded = json.dumps(config, sort_keys=True, ensure_ascii=False, allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


def stage_configuration(stage, parameters, inputs, software, *, processing_version=None):
    """Everything the stage key covers, before it becomes a hash.

    ``processing_version`` reproduces the key of a result that recorded an
    earlier identity of the same operation.  It is only ever the identity that
    result itself recorded, and the caller must have established through
    :func:`compatible_processing_digest` that an audited alias maps it to the
    current one -- that alias is the statement that the method did not change
    (#42).  Left out, the key carries the identity of the installed code, which
    is what computing a stage does.
    """
    config = {'version': 2, 'operation': stage['operation'], 'parameters': dict(parameters),
              'bindings': request_bindings(stage.get('bindings',{})), 'provided_results':stage.get('provided_results'),
              'inputs': dict(inputs), 'processing_version':processing_version or operation_digest(stage['operation']),
              'runtime':runtime_signature(stage['operation'],software.split(':',1)[-1],parameters), 'templates': {},
              'input_processing':stage.get('input_processing','merge')}
    if stage['operation']=='redocking':config['selection_scope']='requested_pairs_v1'
    if stage['operation'] in ('redocking','prepare_structures','docking_vina','docking_dock6'):
        # Effective, materialized inputs carry exact selections. Auto versus
        # the equivalent confirmed selector must not force a redundant worker.
        from .bindings import sources
        config['bindings']={field:sorted({(ref.get('stage') or '',ref.get('asset') or '') for ref in sources(group)})
                            for field,group in stage.get('bindings',{}).items()}
    if stage.get('provided_results'):
        config['bindings']={}
    elif stage['operation']=='admet':
        # Schema 3 omitted independently selected rules/alerts. These outputs
        # must be regenerated once, never adopted as a complete schema 4 run.
        from .admet_outputs import SCHEMA_VERSION
        config['admet_output_schema']=SCHEMA_VERSION
    elif stage['operation']=='redocking':
        from .ligand_mol2 import PREPARATION_SCHEMA_VERSION
        config['redocking_preparation_schema']=PREPARATION_SCHEMA_VERSION
        if parameters.get('redocking_engine','vina')=='vina':
            unused=('dock6_app_path','density','radius','distance','conformer_search_type','max_orientations','num_scored_conformers','dock6_seed')
        else:unused=('sizeof_box','exhaustiveness','num_modes','dock6_app_path')
        for field in unused:config['parameters'].pop(field,None)
    if stage['operation']=='graphs' and parameters.get('graph_inputs'):
        # Source run paths must not change an otherwise identical experiment.
        config['parameters']['graph_inputs']=[dict({k:v for k,v in entry.items() if k!='label'},
            file={'name':Path(entry['file']).name,'sha256':file_digest(entry['file'])},
            compound_files=[{'name':Path(p).name,'sha256':file_digest(p)} for p in entry['compound_files']])
            for entry in parameters['graph_inputs']]
    if stage['operation'] in ('pose_validation','gnina_rescoring'):
        config['parameters']['pose_inputs']=[{
            'ids':[entry.get(key) for key in ('receptor_id','ligand_id','compound_id','pose_id')],
            'engine':entry.get('engine'),'model':entry.get('model'),
            'pose':{'name':Path(entry['pose']).name,'sha256':file_digest(entry['pose'])} if entry.get('pose') else None,
            'receptor':{'name':Path(entry['receptor']).name,'sha256':file_digest(entry['receptor'])} if entry.get('receptor') else None}
            for entry in parameters.get('pose_inputs') or []]
    if stage['operation']=='dynamics_dock6':
        from .md_inputs import molecular_identity
        config['parameters']['md_inputs']=[dict(id=p['id'],**{role:dict(identity=p[role]['identity'],sha256=molecular_identity(p[role]))
            for role in ('receptor','ligand')}) for p in parameters.get('md_inputs',[])]
        config['parameters'].pop('md_seed_path',None)
    # The installation directory is a machine setting. Scientific options and
    # immutable input/output hashes still determine whether an experiment fits.
    if stage['operation'] in ('docking_dock6','dynamics_dock6'):
        config['parameters'].pop('dock6_app_path',None)
    if stage['operation'] in ('gnina_rescoring','docking_gnina'):
        # Where the engine is installed is this machine's business; which engine
        # it is travels in the runtime signature, as its digest.
        config['parameters'].pop('gnina_path',None)
    # Bound paths change with run IDs; input contents, selectors and inferred
    # filenames determine the scientific request instead of those output paths.
    for field in stage.get('bindings', {}):
        config['parameters'].pop(field, None)
    for field in PATH_FIELDS:
        if parameters.get(field) and field not in stage.get('bindings', {}):
            config['inputs']['path:' + field] = path_manifest(parameters[field])
            config['parameters'].pop(field,None)
    names=template_names(stage['operation'])
    if stage['operation']=='redocking':
        ignored='vina/' if parameters.get('redocking_engine','vina')=='dock6' else 'dock6/'
        names=[name for name in names if not name.startswith(ignored)]
    for name in names:
        config['templates'][name] = stage.get('templates', {}).get(name, (RESOURCE_ROOT / name).read_text())
    # Extra valid overlays can influence preparation protocols indirectly.
    config['templates'].update({name:value for name,value in stage.get('templates',{}).items()
                                if stage['operation']!='redocking' or not name.startswith(ignored)})
    return config


# A value longer than this is recorded by its digest: the components are kept
# with every stage, and a template or a list of thousands of inputs would make
# them larger than the result.  A digest still says *that* it changed.
_INLINE=160


def _compact(value):
    from .cache_signature import canonical
    text=canonical(value)
    return value if len(text)<=_INLINE else 'sha256:'+hashlib.sha256(text.encode()).hexdigest()


def stage_components(config):
    """The stage key in the components of ADR-004, compact enough to keep.

    The mapping is the one ADR-004 declares for ``stage_key``: parameters
    (including bindings and the input mode, which the key covers), input
    content digests, the runtime as tools, the implementation digest and the
    templates as implementation, and the version as the schema.  Every field is
    kept by value when short and by digest otherwise, so
    ``cache_signature.difference`` can name the field that changed.
    """
    from .cache_signature import components
    parameters={key:_compact(value) for key,value in (config.get('parameters') or {}).items()}
    for key in ('bindings','provided_results','input_processing','selection_scope'):
        if config.get(key) is not None:parameters['@'+key]=_compact(config[key])
    implementation={'processing_version':config.get('processing_version')}
    implementation.update({'template:'+name:_compact(value) for name,value in (config.get('templates') or {}).items()})
    schema={'version':config.get('version')}
    schema.update({key:config[key] for key in config if key.endswith('_schema')})
    runtime=config.get('runtime')
    tools={}
    if isinstance(runtime,dict):
        for key,value in runtime.items():
            if key in ('packages','tools') and isinstance(value,dict):
                tools.update({key.rstrip('s')+':'+name:_compact(entry) for name,entry in value.items()})
            else:tools[key]=_compact(value)
    elif runtime is not None:tools['runtime']=_compact(runtime)
    return components(operation=config.get('operation'),
        parameters=parameters,
        inputs={key:_compact(value) for key,value in (config.get('inputs') or {}).items()},
        tools=tools,
        implementation=implementation,schema_version=schema)


def selected_identity(path):
    """The stable name a materialized input keeps across runs."""
    parts=Path(path).parts
    if 'artifacts' in parts:return '/'.join(parts[len(parts)-list(reversed(parts)).index('artifacts'):])
    return '/'.join(parts[-2:])


def input_manifests(stage, results, selected=None):
    inputs = {}
    if selected:
        return {'selected:'+field:sorted((selected_identity(p),file_digest(p)) for p in paths)
                for field,paths in selected.items()}
    for identifier in sorted(dependencies(stage)):
        files = []
        for path in results[identifier]:
            parts = Path(path).parts
            # Keep the output's internal path while discarding its source run ID.
            start = len(parts) - 1 - list(reversed(parts)).index('artifacts') if 'artifacts' in parts else len(parts) - 2
            files.append(('/'.join(parts[start + 1:]), file_digest(path)))
        inputs['stage:' + identifier] = sorted(files)
    return inputs
