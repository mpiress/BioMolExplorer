"""Shared input references for validation, execution, caching and the canvas."""

def sources(binding):
    return binding.get('sources',[]) if 'sources' in binding else [binding]


def dependencies(stage):
    if stage.get('provided_results'):
        return set()
    return set(stage.get('depends_on',[])) | {source['stage']
        for binding in stage.get('bindings',{}).values() for source in sources(binding) if 'stage' in source}


def asset_references(stage):
    if stage.get('provided_results'):
        return set(stage['provided_results'].get('asset_ids',[]))
    return set(stage['parameters'].get('asset_ids',[])) | {source['asset']
        for binding in stage.get('bindings',{}).values() for source in sources(binding) if 'asset' in source}


def _automatic(reference):
    return ('stage' in reference and reference.get('selector','auto')=='auto'
            and not reference.get('artifact_id') and not reference.get('selection') and not reference.get('compound_id'))


def _redundant(reference,references):
    """An automatic reference already covered by another one from that stage.

    A curated choice (selector, artifact, entity selection or compound) of the
    same producer port supersedes ``auto``; a port-qualified ``auto``
    supersedes a legacy unqualified one.
    """
    if not _automatic(reference):return False
    port=reference.get('output_port')
    for other in references:
        if other is reference or other.get('stage')!=reference['stage'] or other.get('mode','current')!=reference.get('mode','current'):continue
        if not _automatic(other) and (port is None or other.get('output_port') in (None,port)):return True
        if _automatic(other) and port is None and other.get('output_port'):return True
    return False


def pack(references,collapse=False):
    """Deduplicate references; ``collapse`` also drops semantically redundant ones."""
    unique=[]
    for reference in references:
        if reference not in unique:
            unique.append(reference)
    if collapse:
        unique=[reference for reference in unique if not _redundant(reference,unique)]
    return unique[0] if len(unique)==1 else {'sources':unique} if unique else None


def input_label_parts(stage,assets=None,automatic=None,producers=None):
    """Each label in parts, so a change of language reaches ours and no other.

    A label mixes what the reader wrote with what we wrote: the name of a file
    and the identifier of a block are theirs, the mark of a file of their own
    or of an automatic selection is ours, and a block's name is ours until
    they rename it.
    """
    from .i18n import Data,Name
    names={a['id']:a['name'] for a in assets or []}
    origins={s['id']:s['name'] for s in producers or []}
    if stage.get('provided_results'):
        return [[Data(names[identifier])] if identifier in names else ['Resultado fornecido']
                for identifier in stage['provided_results']['asset_ids']]
    labels=[];seen=[]
    for binding in stage.get('bindings',{}).values():
        for source in sources(binding):
            if source in seen:continue
            seen.append(source)
            if 'asset' in source:
                labels.append([Data(names[source['asset']])] if source['asset'] in names else ['Arquivo próprio'])
                continue
            origin=origins.get(source['stage'])
            prefix=[Name(origin),Data(' · '+source['stage'][:8]+' → ')] if origin else []
            if source.get('selector','auto')!='auto':
                labels.append(prefix+[Data(source['selector'])])
            elif source['stage'] in (automatic or {}):
                labels.append(prefix+[Data(automatic[source['stage']])])
            else:
                labels.append(prefix+['Seleção automática'])
    return labels


def input_labels(stage,assets=None,automatic=None,producers=None):
    return [''.join(parts) for parts in input_label_parts(stage,assets,automatic,producers)]
