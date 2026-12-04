"""Why a cacheable result was reused, refused or recomputed.

The PHASE-00 assessment measured 13 recomputations of units whose cache key was
**the same** as a completed one, costing 0.92 h, and recorded as finding F-11
that the reason for refusing the reuse is not written down anywhere.  A cache
that only reports a miss leaves the user with no way to tell a deliberate
recomputation from a defect, which is what REQ-REUSE-003 forbids.

This module names the outcomes and the reasons, classifies a decision from the
candidates that were actually examined, and summarizes a run as the two metrics
PHASE-03 has to report: the cache hit rate and the avoided computation ratio.

It deliberately does not invent a reason it did not establish.  The historical
lookup refuses for several reasons of its own, inside the walk over past runs;
when that is what happened, the decision says so rather than picking one.
"""
REASONS={
    'reused_same_run':'Reaproveitado de um lote concluído desta execução.',
    'reused_history':'Reaproveitado de uma execução anterior.',
    'reuse_disabled':'O reuso foi desligado para esta execução.',
    'no_candidate':'Nenhum resultado concluído tem a assinatura desta solicitação.',
    'not_succeeded':'Existe um resultado com esta assinatura, mas ele não foi concluído com sucesso.',
    'content_changed':'Existe um resultado concluído com esta assinatura, mas o conteúdo publicado dele mudou desde então.',
    'no_historical_match':'Nenhuma execução anterior ofereceu um resultado reaproveitável para esta assinatura.',
    'incompatible':'O resultado disponível não é compatível com a solicitação.',
    'configuration_changed':'A configuração deste bloco mudou desde a última execução concluída.',
    'signature_changed':'A assinatura mudou desde a última execução deste bloco; a diferença indica quais componentes.',
    'insufficient_provenance':'Um resultado anterior corresponde à solicitação, mas a sua proveniência é insuficiente para reaproveitá-lo automaticamente.',
}


def classify(key,candidates,*,enabled,cached,source=None):
    """The decision taken for one unit, with the reason that produced it.

    ``candidates`` are the completed units of the current run that were
    examined.  ``cached`` is what the lookup returned, or ``None``.
    """
    if cached is not None:
        reason='reused_same_run' if source=='run' else 'reused_history'
        return {'outcome':'reused','reason':reason,'detail':REASONS[reason],
                'from_run':cached.get('reused_from_run')}
    matching=[unit for unit in candidates or () if unit.get('cache_key')==key]
    if not enabled:
        reason='reuse_disabled'
    elif not matching:
        reason='no_candidate'
    elif not any(unit.get('status')=='succeeded' for unit in matching):
        reason='not_succeeded'
    else:
        # A unit with this signature finished successfully, so what refused it
        # was the verification of its published content.  This is the case
        # F-11 counted and could not explain.
        reason='content_changed'
    return {'outcome':'recomputed','reason':reason,'detail':REASONS[reason]}


def historical(decision):
    """Mark a refusal that the walk over past runs did not resolve."""
    if decision.get('outcome')=='recomputed' and decision.get('reason')=='no_candidate':
        return {'outcome':'recomputed','reason':'no_historical_match',
                'detail':REASONS['no_historical_match']}
    return decision


def units(stages):
    """Every unit of a run that recorded a decision."""
    found=[]
    for stage in stages or ():
        for batch in stage.get('batches') or ():
            if batch.get('reuse_decision'):
                found.append((stage.get('operation'),batch))
        if not stage.get('batches') and stage.get('reuse_decision'):
            found.append((stage.get('operation'),stage))
    return found


def summary(stages):
    """Cache hit rate and avoided computation ratio for one run.

    ``CHR`` counts units: how many of the decisions were hits.  ``ACR`` is in
    seconds, and the seconds a hit avoided are not known — they were not spent.
    They are estimated from the median duration of the units of the *same
    operation* that did execute in this run.  An operation whose every unit was
    reused has no such measurement, and its avoided time is reported as unknown
    instead of guessed.
    """
    recorded=units(stages)
    if not recorded:
        return {'units':0,'reused':0,'recomputed':0,'chr':None,'acr':None,
                'avoided_seconds':0.0,'spent_seconds':0.0,'unknown_units':0,'reasons':{},'checkpoints':checkpoints(stages)}
    spent={}
    for operation,unit in recorded:
        if unit['reuse_decision'].get('outcome')!='reused' and unit.get('seconds') is not None:
            spent.setdefault(operation,[]).append(float(unit['seconds']))
    def median(values):
        values=sorted(values);size=len(values)
        if not size:return None
        return values[size//2] if size%2 else (values[size//2-1]+values[size//2])/2
    typical={operation:median(values) for operation,values in spent.items()}
    reused=[unit for _,unit in recorded if unit['reuse_decision'].get('outcome')=='reused']
    avoided=0.0;unknown=0
    for operation,unit in recorded:
        if unit['reuse_decision'].get('outcome')!='reused':continue
        estimate=typical.get(operation)
        if estimate is None:unknown+=1
        else:avoided+=estimate
    total_spent=sum(float(unit['seconds']) for _,unit in recorded
                    if unit['reuse_decision'].get('outcome')!='reused' and unit.get('seconds') is not None)
    reasons={}
    for _,unit in recorded:
        reason=unit['reuse_decision'].get('reason')
        reasons[reason]=reasons.get(reason,0)+1
    return {'units':len(recorded),'reused':len(reused),'recomputed':len(recorded)-len(reused),
            'chr':round(len(reused)/len(recorded),4),
            'acr':round(avoided/(avoided+total_spent),4) if avoided+total_spent else None,
            'avoided_seconds':round(avoided,3),'spent_seconds':round(total_spent,3),
            'unknown_units':unknown,'reasons':reasons,'checkpoints':checkpoints(stages)}


def checkpoints(stages):
    """The same two metrics over the module checkpoints inside the stages.

    Kept apart from the stage metrics: a stage that ran and reused every
    fingerprint it needed is one recomputed stage and thousands of reused
    units, and adding the two counts would describe neither.
    """
    modules={}
    for stage in stages or ():
        for namespace,value in (stage.get('checkpoint_decisions') or {}).items():
            current=modules.setdefault(namespace,{'units':0,'reused':0,'spent_seconds':0.0,'avoided_seconds':0.0,'unknown_units':0,'reasons':{}})
            for key in ('units','reused','unknown_units'):current[key]+=value.get(key,0)
            current['spent_seconds']+=value.get('spent_seconds') or 0
            current['avoided_seconds']+=value.get('avoided_seconds') or 0
            for reason,count in (value.get('reasons') or {}).items():current['reasons'][reason]=current['reasons'].get(reason,0)+count
    for value in modules.values():
        value['chr']=round(value['reused']/value['units'],4) if value['units'] else None
        total=value['avoided_seconds']+value['spent_seconds']
        value['acr']=round(value['avoided_seconds']/total,4) if total else None
        value['spent_seconds']=round(value['spent_seconds'],3);value['avoided_seconds']=round(value['avoided_seconds'],3)
    units=sum(value['units'] for value in modules.values());reused=sum(value['reused'] for value in modules.values())
    avoided=sum(value['avoided_seconds'] for value in modules.values());spent=sum(value['spent_seconds'] for value in modules.values())
    return {'units':units,'reused':reused,'chr':round(reused/units,4) if units else None,
            'acr':round(avoided/(avoided+spent),4) if avoided+spent else None,'modules':modules}
