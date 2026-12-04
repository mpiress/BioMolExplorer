"""Provenance levels of published results, and what each level permits (ADR-012).

REQ-PROV-001 lists what an artifact must record: the operation and its
effective parameters, its inputs, the software that produced it and the run.
A result published by an earlier release may lack some of them.  This module
says which, as a level the planner can act on:

``full``
    Configuration, output hashes, input hashes (or no inputs at all) and the
    identity of the producing software are all recorded.
``partial``
    The software and the outputs are known, but the inputs were recorded only
    as paths.  Reuse stays possible through a verification that re-establishes
    them: recomputing the cache key under the recorded software, proving the
    inputs against the producer's own manifests, or an audited policy
    (``legacy_cache``).
``none``
    The configuration, the output hashes or the producing software is
    missing.  Nothing binds such a result to the software that would compute
    it today.  It stays visible and can be chosen explicitly as an input, but
    the planner never adopts it in place of a computation (REQ-PROV-002).

The level is derived from the run JSON, which is the authority on what a run
did (ADR-012); the catalog stores it as a derived, rebuildable column.
"""
FULL='full'
PARTIAL='partial'
NONE='none'
ORDER={NONE:0,PARTIAL:1,FULL:2}

REASONS={
    'missing_configuration':'A configuração usada na execução não foi registrada.',
    'missing_output_hashes':'Os hashes dos arquivos publicados não foram registrados.',
    'missing_software_identity':'A versão do software que produziu o resultado não foi registrada.',
    'missing_input_hashes':'As entradas foram registradas só por caminho, sem hash.',
}

_SOFTWARE=('processing_version','adopted_processing_version','producer_software','cache_software')


def _software(entry,parent):
    return any(entry.get(key) for key in _SOFTWARE) or bool(parent and any(parent.get(key) for key in _SOFTWARE))


def _has_inputs(configuration):
    from .catalog import PATH_FIELDS
    if configuration.get('bindings'):return True
    parameters=configuration.get('parameters') or {}
    return any(parameters.get(field) for field in PATH_FIELDS)


def _outputs(entry):
    paths=entry.get('artifacts') or []
    manifest=entry.get('artifact_manifest') or {}
    if not paths:
        # A unit that published nothing on purpose (a recorded skip) has
        # nothing to hash; what it skipped is in its manifest, which is empty.
        return bool(entry.get('skip_reason')) and manifest=={}
    return bool(manifest) and all(sha for sha in manifest.values())


def assess(entry,parent=None):
    """``{'level':…, 'reasons':[…]}`` for one stage or batch of a run.

    ``parent`` is the stage a batch belongs to: the software identity of an
    individual-mode run was recorded on the stage, not on every batch.
    A stage with batches is as weak as its weakest batch.
    """
    reasons=[]
    configuration=entry.get('configuration') or (parent or {}).get('configuration') or {}
    if not configuration:reasons.append('missing_configuration')
    if not _outputs(entry):reasons.append('missing_output_hashes')
    if not _software(entry,parent):reasons.append('missing_software_identity')
    if configuration and _has_inputs(configuration) and not entry.get('input_manifest'):
        reasons.append('missing_input_hashes')
    level=NONE if {'missing_configuration','missing_output_hashes','missing_software_identity'}&set(reasons) else (
        PARTIAL if reasons else FULL)
    # Batches of the version-1 cache recorded no status: the stage's own
    # manifest and software are their record, and are assessed above.
    batches=[batch for batch in entry.get('batches') or () if batch.get('status')=='succeeded']
    for batch in batches:
        nested=assess(batch,entry)
        if ORDER[nested['level']]<ORDER[level]:level=nested['level']
        reasons.extend(reason for reason in nested['reasons'] if reason not in reasons)
    return {'level':level,'reasons':reasons}


def reusable(entry,parent=None):
    """Whether the planner may adopt this result without the user choosing it."""
    return assess(entry,parent)['level']!=NONE


def refusal(entry,parent=None,run_id=None):
    """The recorded reason a candidate was not adopted, or ``None``."""
    found=assess(entry,parent)
    if found['level']!=NONE:return None
    from .reuse_decisions import REASONS as DECISIONS
    return {'outcome':'recomputed','reason':'insufficient_provenance','detail':DECISIONS['insufficient_provenance'],
            'from_run':run_id,'provenance':found}
