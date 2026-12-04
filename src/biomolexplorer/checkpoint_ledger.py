"""What the module checkpoints of one job reused and recomputed, and why.

A stage decision (``reuse_decisions``) covers a stage or a batch.  Inside a
stage, the scientific modules keep their own checkpoints: one fingerprint per
molecule, one pose per Vina calculation, one DOCK6 job per compound, one
simulation per MD pair.  Those hits are the larger part of the work a run
avoids, and until now none of them reached the run: the cache hit rate and the
avoided computation ratio of REQ-REUSE-004 counted stages and batches only.

A module records each unit here, from inside the worker.  The job supervisor
summarizes the file when the job ends and the pipeline keeps the summary with
the stage, so the run reports units at every level with the same reasons.

The ledger is a JSON-lines file named by ``BIOMOL_CHECKPOINT_LEDGER``; without
it (a module called outside a job, a test) recording does nothing.  Each line
is one ``write`` in append mode and is kept well below the size Linux writes
atomically to a regular file opened that way, so parallel workers of one job
do not interleave lines.
"""
import json
import os
from pathlib import Path

ENV='BIOMOL_CHECKPOINT_LEDGER'
OUTCOMES=('reused','recomputed')
REASONS={
    'reused':'Reaproveitado de um checkpoint verificado.',
    'no_candidate':'Nenhum checkpoint tem a assinatura desta unidade.',
    'signature_changed':'Existe um checkpoint desta unidade com outra assinatura; a diferença indica quais componentes.',
    'content_changed':'Existe um checkpoint com esta assinatura, mas o seu conteúdo não confere com o hash registrado.',
    'reuse_disabled':'O reuso foi desligado para esta execução.',
}
# Differences are reported for a few units per module, not for every one.
EXAMPLES=5
_LINE=3500


def _line(namespace,key,outcome,reason=None,seconds=None,difference=None,subject=None):
    if outcome not in OUTCOMES:raise ValueError('Resultado de checkpoint desconhecido: '+str(outcome))
    entry=dict(namespace=namespace,key=key,outcome=outcome,reason=reason or ('reused' if outcome=='reused' else 'no_candidate'),
               seconds=None if seconds is None else round(float(seconds),4),subject=subject,difference=difference or None)
    line=json.dumps(entry,sort_keys=True,default=str,ensure_ascii=False)
    if len(line.encode())>_LINE:
        entry['difference']=(difference or [])[:2];line=json.dumps(entry,sort_keys=True,default=str,ensure_ascii=False)
        if len(line.encode())>_LINE:
            entry.update(difference=None,subject=str(subject)[:200]);line=json.dumps(entry,sort_keys=True,default=str,ensure_ascii=False)
    return line+'\n'


def record(namespace,key,outcome,*,reason=None,seconds=None,difference=None,subject=None):
    """Append one unit's decision to the job's ledger, if there is one."""
    record_many(namespace,[dict(key=key,outcome=outcome,reason=reason,seconds=seconds,difference=difference,subject=subject)])


def record_many(namespace,entries):
    """Append several decisions; each line is its own ``write``, so it stays whole."""
    path=os.environ.get(ENV)
    if not path or not entries:return
    lines=[_line(namespace,**entry) for entry in entries]
    # Unbuffered: one ``write`` per line keeps each line contiguous in the
    # file even when parallel workers of the job append at the same time.
    with open(path,'ab',buffering=0) as stream:
        for line in lines:stream.write(line.encode('utf-8'))


def _median(values):
    values=sorted(values);size=len(values)
    if not size:return None
    return values[size//2] if size%2 else (values[size//2-1]+values[size//2])/2


def summarize(path):
    """``{namespace: counts}`` for one ledger file, or ``{}`` when there is none.

    The seconds a hit avoided were not spent, so they are estimated as the
    median of the units of the same module that did compute in this job; a
    module whose every unit was reused reports them as unknown.
    """
    path=Path(path)
    if not path.is_file():return {}
    groups={}
    for line in path.read_text(encoding='utf-8').splitlines():
        try:
            entry=json.loads(line)
        except ValueError:
            continue  # A line cut by a killed worker is not a decision.
        groups.setdefault(entry.get('namespace') or 'unknown',[]).append(entry)
    summary={}
    for namespace,entries in sorted(groups.items()):
        reused=[entry for entry in entries if entry.get('outcome')=='reused']
        spent=[entry['seconds'] for entry in entries if entry.get('outcome')!='reused' and entry.get('seconds') is not None]
        typical=_median(spent)
        reasons={}
        for entry in entries:reasons[entry.get('reason')]=reasons.get(entry.get('reason'),0)+1
        summary[namespace]=dict(units=len(entries),reused=len(reused),recomputed=len(entries)-len(reused),
            reasons=reasons,spent_seconds=round(sum(spent),3),
            avoided_seconds=None if typical is None else round(typical*len(reused),3),
            unknown_units=len(reused) if typical is None else 0,
            examples=[dict(subject=entry.get('subject'),reason=entry.get('reason'),difference=entry['difference'])
                      for entry in entries if entry.get('difference')][:EXAMPLES])
    return summary


def merge(first,second):
    """The summary of two jobs of one stage (batches run one job each)."""
    merged={name:dict(value) for name,value in (first or {}).items()}
    for name,value in (second or {}).items():
        if name not in merged:merged[name]=dict(value);continue
        current=merged[name]
        for key in ('units','reused','recomputed','unknown_units'):current[key]=current.get(key,0)+value.get(key,0)
        current['spent_seconds']=round(current.get('spent_seconds',0)+value.get('spent_seconds',0),3)
        avoided=[part for part in (current.get('avoided_seconds'),value.get('avoided_seconds')) if part is not None]
        current['avoided_seconds']=round(sum(avoided),3) if avoided else None
        reasons=dict(current.get('reasons') or {})
        for reason,count in (value.get('reasons') or {}).items():reasons[reason]=reasons.get(reason,0)+count
        current['reasons']=reasons
        current['examples']=((current.get('examples') or [])+(value.get('examples') or []))[:EXAMPLES]
    return merged


class SubjectIndex:
    """The components a file-based cache last recorded for each subject.

    ``CalculationCache.explain`` answers why a unit missed from its own
    tables.  The preparation caches keep their entries as directories keyed
    by a hash, which cannot say whether the same compound or receptor was
    prepared under other settings.  This index keeps, per subject, the
    components of its latest entry in ``<root>/.subjects``, so a miss names
    the component that changed.  It is derived and disposable: losing it only
    turns ``signature_changed`` into ``no_candidate``.
    """

    def __init__(self,root):
        self.root=Path(root)/'.subjects'

    def _path(self,subject):
        import hashlib
        return self.root/(hashlib.sha256(str(subject).encode()).hexdigest()+'.json')

    def components(self,subject):
        try:
            stored=json.loads(self._path(subject).read_text(encoding='utf-8'))['components']
        except (OSError,ValueError,KeyError,TypeError):
            return None
        return stored if isinstance(stored,dict) else None

    def remember(self,subject,components):
        from .cache_signature import canonical
        stored=self.components(subject)
        if stored is not None and canonical(stored)==canonical(components):return
        from .storage import write_json
        try:
            write_json(dict(subject=str(subject),components=components),self._path(subject))
        except OSError:
            pass  # The index explains misses; it never decides a reuse.

    def explain(self,components,subject,*,exists=False,detail=True):
        """``(reason, difference)`` for a unit whose entry could not be used."""
        if exists:return 'content_changed',None
        from .cache_signature import canonical,difference
        stored=self.components(subject)
        if stored is None or canonical(stored)==canonical(components):return 'no_candidate',None
        return 'signature_changed',(difference(stored,components) if detail else None)
