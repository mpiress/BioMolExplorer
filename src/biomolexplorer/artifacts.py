"""Artifact identities and lineage, independent of scientific formats and UI.

A slot identifies a producer and a qualified logical output; an occurrence also
identifies its producing run. Paths locate bytes and are never the identity.
Legacy runs are indexed lazily, without rewriting their scientific files.
"""
import hashlib
import json
from pathlib import Path
from .artifact_choices import selector_for, matches_selector, logical_path
from collections import Counter
from functools import lru_cache
from dataclasses import dataclass,field,asdict
from .bindings import sources


@dataclass
class ArtifactDescriptor:
    artifact_id: str
    block_id: str
    operation: str
    output: str
    physical_file: str
    source: dict=field(default_factory=dict)
    parent_artifact_ids: list=field(default_factory=list)
    lineage: list=field(default_factory=list)
    parameters: dict=field(default_factory=dict)
    record_count: int | None=None
    provenance: dict=field(default_factory=dict)

    def to_dict(self):return asdict(self)


def slot_id(stage_id, selector):
    return hashlib.sha256(json.dumps([stage_id, selector], separators=(',', ':')).encode()).hexdigest()


def locator(stage_id, path):
    """Canonical producer-relative path, independent of run/worker directories."""
    # Pure in (stage, path); reuse verification asks it for every artifact of
    # every retained stage each time the results tab opens.
    return _locator(stage_id,str(path))


@lru_cache(maxsize=131072)
def _locator(stage_id, path):
    parts=Path(logical_path(path)).parts
    if stage_id in parts:
        parts=parts[len(parts)-1-list(reversed(parts)).index(stage_id)+1:]
        # A calculation-cache hit is materialized below ``cache/redocking-N``
        # and repeats part of the producer-relative path.  That implementation
        # detail must not change the identity selected by downstream docking.
        cache=next((i for i,value in enumerate(parts[:-1])
                    if value=='cache' and parts[i+1].startswith('redocking-')),None)
        if cache is not None:
            prefix=parts[:cache];tail=parts[cache+2:];overlap=0
            for size in range(1,min(len(prefix),len(tail))+1):
                if prefix[-size:]==tail[:size]:overlap=size
            parts=prefix+tail[overlap:]
        return '/'.join(parts)
    if 'artifacts' in parts:
        return '/'.join(parts[len(parts)-1-list(reversed(parts)).index('artifacts')+1:])
    # Legacy files outside a producer directory have no known relative root.
    # Preserve their qualified location rather than inventing an ambiguous ID.
    return logical_path(path)


def records(item, run_id=None, *, decorate=True):
    files=list(dict.fromkeys(str(p) for p in item.get('artifacts', [])))
    previous={r['path']:r for r in item.get('artifact_records', [])}
    config=item.get('configuration', item)
    batches={str(path):batch for batch in item.get('batches',[]) for path in batch.get('artifacts',[])}
    runtime_ids={}
    parts={path:Path(logical_path(path)).parts for path in files}
    suffixes={path:['/'.join(value[-n:]) for n in range(1,len(value)+1)] for path,value in parts.items()}
    counts=Counter(suffix for options in suffixes.values() for suffix in options)
    result=[]
    for path in files:
        selector=next((suffix for suffix in suffixes[path] if counts[suffix]==1),None)
        if selector is None:raise ValueError('Os resultados contêm caminhos de arquivo duplicados.')
        from .artifact_naming import publication_metadata
        publication=publication_metadata(path)
        prior=previous.get(path, {})
        prior_naming=prior.get('naming') or publication.get('naming',{})
        if prior.get('_review_naming_group') is not None:
            prior_naming=dict(prior_naming,source_artifact_ids=item.get('_review_naming_groups',{}).get(prior['_review_naming_group'],[]))
        identity=prior.get('artifact_id') or publication.get('artifact_id') or slot_id(item['id'],locator(item['id'],path))
        batch=batches.get(path,{})
        origin=prior.get('run_id') or batch.get('reused_from_run') or item.get('reused_from_run') or run_id
        runtime=batch.get('processing_runtime') if batch else item.get('processing_runtime')
        runtime_key=id(batch) if batch else id(item)
        if runtime_key not in runtime_ids:
            runtime_ids[runtime_key]=hashlib.sha256(json.dumps(runtime,sort_keys=True).encode()).hexdigest() if runtime else None
        result.append(dict(artifact_id=identity,
            block_id=prior.get('block_id') or config.get('block_id') or item.get('block_id'),
            output=prior.get('output') or publication.get('output'),
            original_name=prior.get('original_name') or publication.get('legacy_name') or Path(path).name,
            provenance=dict(prior.get('provenance',{}),legacy_name=publication.get('legacy_name',Path(path).name)),
            record_count=prior.get('record_count',publication.get('record_count')),
            naming=prior_naming,
            occurrence_id=prior.get('occurrence_id') or publication.get('naming',{}).get('identifier') or hashlib.sha256(json.dumps([identity, origin]).encode()).hexdigest(),
            stage_id=item['id'], stage_name=item.get('name', item['id']),
            operation=item.get('operation', config.get('operation', 'unknown')),
            content_sha256=item.get('artifact_manifest',{}).get(str(Path(path).resolve())),
            processing_version=batch.get('processing_version') if batch else item.get('processing_version'),
            producer_software=batch.get('producer_software') if batch else item.get('producer_software'),
            runtime_id=runtime_ids[runtime_key],
            dependency_manifest=(batch or item).get('input_manifest',{}),
            run_id=origin, name=Path(path).name, selector=selector, locator=locator(item['id'],path), path=path,
            processing_scope='all' if batch.get('configuration',{}).get('_combined_input') else 'individual',
            batch_label=batch.get('label'),
            context=prior.get('context', {'target':config.get('parameters', {}).get('target'),
                     'search_term':config.get('parameters', {}).get('search_term')}),
            inputs=prior.get('inputs') or item.get('_review_input_groups',{}).get(prior.get('_review_input_group'),{})))
    if decorate:
        from .artifact_naming import name_records
        name_records([(r,item) for r in result])
    from .artifact_contracts import infer_output_port,port_types
    for record in result:
        from .docking_inputs import prepared_receptor
        if record.get('operation') in ('prepare_structures','redocking','docking_vina','docking_dock6','docking_gnina') and prepared_receptor(record['path']):
            record['output']='receptor'
        port=record.get('output_port') or infer_output_port(record.get('operation'),record.get('output'))
        if port:record['output_port']=port
        kinds=port_types(record.get('operation'),port) if port else set()
        aliases={'structure':'structures','receptor':'receptor_pdb','ligand':'molecular_poses',
                 'pose':'molecular_poses','scores':'scores','ranking':'scores'}
        semantic_role=aliases.get(record.get('output'),record.get('output'))
        record['artifact_type']=record.get('artifact_type') or (next(iter(kinds)) if len(kinds)==1 else semantic_role if semantic_role in kinds else 'other')
    return result


def reference(record):
    result={'stage':record['stage_id'], 'selector':record['selector'],
            'artifact_id':record['artifact_id']}
    if record.get('output_port'):result['output_port']=record['output_port']
    return result


def validate_reference(ref, files):
    """Verify identity and availability before any consumer materializes inputs."""
    if 'stage' not in ref or ref.get('selector', 'auto') == 'auto':
        if not ref.get('artifact_id'):return
    if ref.get('artifact_id'):
        from .artifact_naming import publication_metadata
        matching=[p for p in files if publication_metadata(p).get('artifact_id',slot_id(ref['stage'],locator(ref['stage'],p)))==ref['artifact_id']]
        if len(matching)!=1:
            from .admet_outputs import legacy_reference
            migrated=legacy_reference(ref,files)
            if migrated is not None:return migrated
            raise ValueError('A identidade do arquivo selecionado mudou. Revise a seleção da origem.')
    else:
        matching=[p for p in files if matches_selector(p, ref['selector'])]
        if not matching:
            from .artifact_choices import legacy_batch_selector
            migrated=legacy_batch_selector(ref['selector'],files)
            if migrated is not None:return migrated
            from .admet_outputs import legacy_reference
            migrated=legacy_reference(ref,files)
            if migrated is not None:return migrated
    if len(matching)!=1 or not Path(matching[0]).is_file():
        raise ValueError('O arquivo escolhido não está nos resultados da etapa (ausente ou ambíguo). Revise a seleção da origem.')
    return matching[0]


def index_run(stages, run_id, assets=()):
    """Record exact file inputs, including per-batch lineage for individual mode."""
    assets_by_path={str(a['path']):a for a in assets}
    by_path={}
    for item in stages:
        item['artifact_records']=records(item, run_id,decorate=False)
        for record in item['artifact_records']:by_path.setdefault(record['path'], []).append(record)
    for item in stages:
        batches={path:batch for batch in item.get('batches',[]) for path in batch.get('artifacts',[])}
        # Every file a batch produces shares that batch's lineage.  A docking
        # block publishing fifteen thousand poses used to build - and store -
        # fifteen thousand copies of the same forty kilobytes.  The lineage is
        # computed once per batch and shared, so the run keeps one copy of it.
        shared={};derived={}
        for record in item['artifact_records']:
            batch=batches.get(record['path'])
            if not item.get('reused') and (batch or item).get('artifact_context'):
                record['context']=dict((batch or item)['artifact_context'])
            if id(batch or item) not in shared:
                config=(batch or {}).get('configuration', item.get('configuration', {}))
                inputs=(batch or item).get('input_files', {})
                lineage={}
                for field, paths in inputs.items():
                    refs=sources(config.get('bindings', {}).get(field, {}))
                    origins={r['stage'] for r in refs if 'stage' in r}
                    lineage[field]=[]
                    for path in paths:
                        matches=[r for r in by_path.get(str(path), []) if r['stage_id'] in origins]
                        if matches:
                            lineage[field].extend({k:r[k] for k in ('artifact_id','occurrence_id','stage_id','stage_name','run_id','name','selector','path')} for r in matches)
                        else:
                            asset=assets_by_path.get(str(path),{})
                            lineage[field].append({'path':str(path), 'name':asset.get('name',Path(path).name),
                                'asset_id':asset.get('id'), 'asset_ids':[asset['id']] if asset else []})
                shared[id(batch or item)]=lineage
            lineage=shared[id(batch or item)]
            # Cached records retain the execution that originally produced them.
            if lineage and not item.get('reused'):record['inputs']=lineage
            inputs=record.get('inputs') or {}
            # The memo keeps the lineage it was keyed on, so the identity it
            # answers for cannot be reused by another object.
            cached=derived.get(id(inputs))
            if cached is None or cached[0] is not inputs:
                parents=[r for rows in inputs.values() for r in rows]
                cached=derived[id(inputs)]=(inputs,
                    list(dict.fromkeys(r['artifact_id'] for r in parents if r.get('artifact_id'))),
                    {field:[dict(r) for r in rows] for field,rows in inputs.items()})
            record['parent_artifact_ids']=cached[1]
            record['lineage']=record['parent_artifact_ids']
            record['source']=cached[2] or {name:value for name,value in record['context'].items() if value is not None}

    from .artifact_naming import name_records
    name_records([(r,s) for s in stages for r in s['artifact_records']])
    from .artifact_contracts import OUTPUT_PORTS,infer_output_port,port_types
    for stage in stages:
        ports=OUTPUT_PORTS.get(stage.get('operation'),{})
        for record in stage.get('artifact_records',[]):
            role=record.get('output')
            if not role and stage.get('operation') in ('redocking','docking_vina','docking_dock6','docking_gnina','dynamics_dock6'):
                from .artifact_naming import output_role
                role=output_role(stage['operation'],record['path'],
                    stage.get('configuration',stage).get('parameters',{}))
                record['output']=role
            # Publication assigns a semantic role.  New manifests map that
            # role to a port without inspecting a storage path; filename
            # heuristics are reserved for explicit legacy migration.
            port=infer_output_port(stage.get('operation'),role)
            if port:record['output_port']=port
            kinds=port_types(stage.get('operation'),port) if port else set()
            aliases={'structure':'structures','receptor':'receptor_pdb','ligand':'molecular_poses',
                     'pose':'molecular_poses','scores':'scores','ranking':'scores'}
            semantic_role=aliases.get(role,role)
            record['artifact_type']=next(iter(kinds)) if len(kinds)==1 else semantic_role if semantic_role in kinds else 'other'


def annotate_files(item, files, run_id=None):
    """Attach provenance to display records without replacing original filenames."""
    requested={file['path'] for file in files}
    subset=dict(item,artifacts=[path for path in item.get('artifacts',[]) if path in requested],
        artifact_records=[record for record in item.get('artifact_records',[]) if record['path'] in requested])
    catalog={r['path']:r for r in records(subset,run_id)}
    for file in files:
        record=catalog.get(file['path'])
        if not record:continue
        inputs=sorted({r.get('stage_name',r.get('name',''))
            for rows in record['inputs'].values() for r in rows})
        context=record['context'].get('target') or record['context'].get('search_term')
        from .artifact_naming import human_name
        parts=[human_name(record),record.get('block_id') or record['stage_name']]
        if context:parts.append(str(context))
        if inputs:parts.append(' + '.join(inputs))
        file.update(artifact_id=record['artifact_id'],occurrence_id=record['occurrence_id'],
                    origin_run_id=record['run_id'],label=record['public_name'],public_name=record['public_name'],
                    display_name=record['public_name'],naming=record['naming'])
    return files
