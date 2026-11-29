"""A deterministic plan: what each operation will do in a run, and why.

`execution_order.ordered` says in which order the blocks run.  This module says
what each one will *do*: reuse a published result, recompute it, be bypassed, or
be blocked because something it depends on cannot produce its input.  The plan
is computed before the run, shown in the reuse prompt and persisted with the
run, so a user can see what a localized change is about to cost before paying
for it.

The plan is a **prediction**, and it is deliberately conservative where it
cannot know.  A block whose upstream is going to be recomputed is planned as
``recompute``, because its inputs are not known yet — the signature covers the
*content* of its inputs, so if the upstream happens to produce byte-identical
output the execution will still find a hit.  The plan never promises a reuse it
cannot guarantee; the recorded decision (`reuse_decisions`) says what actually
happened, and a hit where the plan said recompute is a better outcome, not a
contradiction.

Forcing is different from recomputing.  A user who forces a block is saying the
result must be produced again, so every block that depends on it is forced too:
REQ-CACHE-004.
"""
from .bindings import dependencies
from .execution_order import ordered

OUTCOMES=('reuse','recompute','bypassed','blocked')

REASONS={
    'forced':'Recomputação pedida para este bloco.',
    'cache_bypassed':'O cache deste bloco foi ignorado nesta execução.',
    'upstream_recomputed':'Um bloco do qual este depende será recomputado, então as entradas dele ainda não são conhecidas.',
    'missing_dependency':'Um bloco do qual este depende não está no pipeline.',
    'blocked_dependency':'Um bloco do qual este depende está bloqueado.',
}


def configuration_digest(stage):
    """What a user changed about a block, with the cosmetic parts excluded.

    The preview has to answer "did this block change" before the run exists, so
    it cannot use the stage key, which needs the content of upstream outputs.
    It compares the scientific request instead: operation, effective parameters
    and bindings, without position, title or the fields that only describe where
    a result was written.
    """
    from .cache_signature import canonical
    import hashlib
    configuration=stage.get('configuration',stage) or {}
    value={'operation':configuration.get('operation') or stage.get('operation'),
           'parameters':configuration.get('parameters') or {},
           'bindings':configuration.get('bindings') or {},
           'input_processing':configuration.get('input_processing','merge'),
           'provided_results':bool(configuration.get('provided_results')),
           'enabled':bool(stage.get('enabled',True))}
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def consumers(stages):
    """Which stages depend on each stage."""
    graph={stage['id']:set() for stage in stages}
    for stage in stages:
        for parent in dependencies(stage):
            if parent in graph:graph[parent].add(stage['id'])
    return graph


def descendants(stages,roots):
    """Every stage that depends on one of ``roots``, transitively."""
    graph=consumers(stages)
    found=set();frontier=[root for root in roots if root in graph]
    while frontier:
        for child in graph.get(frontier.pop(),()):
            if child not in found:
                found.add(child);frontier.append(child)
    return found


def plan(stages,*,decide,order=None,bypass=(),forced=()):
    """One entry per stage, in execution order.

    ``decide(stage)`` reports what the caches currently offer for one stage, in
    the shape of ``reuse_decisions.classify``.  Keeping it a parameter is what
    makes the plan testable without a workspace and deterministic for a given
    state.
    """
    by_id={stage['id']:stage for stage in stages}
    sequence=[identifier for identifier in (order or ordered(stages)) if identifier in by_id]
    bypass=set(bypass)&set(by_id)
    # ``forced`` stays what the user asked for.  The cascade to the descendants
    # happens through ``recomputing`` below, in topological order, so each
    # descendant's reason names the real cause instead of claiming the user
    # forced a block they never mentioned.
    forced=set(forced)&set(by_id)
    entries=[];blocked=set();recomputing=set()
    for identifier in sequence:
        stage=by_id[identifier];parents=dependencies(stage)
        entry={'stage':identifier,'operation':stage.get('operation'),'name':stage.get('name')}
        missing=sorted(parent for parent in parents if parent not in by_id)
        if missing:
            blocked.add(identifier)
            entries.append(dict(entry,outcome='blocked',reason='missing_dependency',
                detail=REASONS['missing_dependency'],depends_on=missing));continue
        if parents&blocked:
            blocked.add(identifier)
            entries.append(dict(entry,outcome='blocked',reason='blocked_dependency',
                detail=REASONS['blocked_dependency'],depends_on=sorted(parents&blocked)));continue
        if identifier in bypass:
            recomputing.add(identifier)
            entries.append(dict(entry,outcome='bypassed',reason='cache_bypassed',
                detail=REASONS['cache_bypassed']));continue
        if identifier in forced:
            recomputing.add(identifier)
            entries.append(dict(entry,outcome='recompute',reason='forced',
                detail=REASONS['forced']));continue
        if parents&recomputing:
            recomputing.add(identifier)
            entries.append(dict(entry,outcome='recompute',reason='upstream_recomputed',
                detail=REASONS['upstream_recomputed'],depends_on=sorted(parents&recomputing)));continue
        decision=decide(stage) or {}
        if decision.get('outcome')=='reused':
            entries.append(dict(entry,outcome='reuse',reason=decision.get('reason'),
                detail=decision.get('detail'),source=decision.get('from_run')))
        else:
            recomputing.add(identifier)
            entries.append(dict(entry,outcome='recompute',reason=decision.get('reason'),
                detail=decision.get('detail')))
    return entries


def summary(entries):
    """Counts per outcome, for the prompt and the log."""
    counts={outcome:0 for outcome in OUTCOMES}
    for entry in entries:counts[entry['outcome']]=counts.get(entry['outcome'],0)+1
    return {'stages':len(entries),**counts}


def attach(stages,entries):
    """Persist the plan with the run, one entry on its own stage."""
    by_id={entry['stage']:entry for entry in entries}
    for stage in stages:
        entry=by_id.get(stage['id'])
        if entry is not None:
            stage['execution_plan']={key:value for key,value in entry.items()
                                     if key in ('outcome','reason','detail','source','depends_on')}
    return stages
