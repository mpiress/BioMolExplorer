"""Per-molecule ADMET descriptors, checkpointed in the signature model of ADR-004.

The descriptors of a molecule (physicochemical properties, structural alerts,
BBB/HIA/P-gp classes) do not depend on the subset, the merge or the selection
thresholds, which are applied outside this cache and always reflect the current
configuration.  They are kept in the project's calculation cache, one entry per
molecule, keyed by:

* parameters: the alert catalogs and whether the legacy profile is on;
* input: the SHA-256 of the SMILES;
* tool: RDKit;
* implementation: the digest of the evaluator's file and of
  :func:`calculate`, so an unrelated edit to the wrapper no longer discards
  every entry, which the previous recipe (the digest of the whole wrapper
  file) did.

Entries of the previous recipe stay readable.  Their key is recomputed for the
wrapper of each release that wrote them (``LEGACY_WRAPPERS``), with the current
evaluator and RDKit, so only entries computed by the same evaluator match; a
match is carried over under the signature.
"""
import ast
import copy
import hashlib
import inspect
import textwrap
import time

NAMESPACE='admet-descriptors-v1'
LEDGER='admet_descriptors'
SCHEMA_VERSION=1
# SHA-256 of ``src/wrappers/admet.py`` in each release whose recipe this cache
# used (commits 58b8707, ef48725 and a87b39f).
LEGACY_WRAPPERS=(
    '595cc38a09a70b903a4260768327236d01c3cdb8bdb594605193cc9a18229747',
    '5de268cade582e75e1ec4639e9308c6a5c8f5ddbf95192998ff0d42ad35f8b95',
    '034b594b828e99bb1785841b97c6de5321468a4395bbbd58814fcadb6bdf3a4b',
)
# ``(evaluator file digest, calculate AST digest)`` of each earlier release
# whose local-heuristic descriptors are still valid. #111 added a second
# barrier model to both files, which moved both digests without changing what
# the local path computes - verified molecule by molecule against a recorded
# baseline in ``tests/test_boiled_egg.py``.
SUPERSEDED_IMPLEMENTATIONS=(
    ('8de6fae7588bcaa1a08a1f8305ae244032d720cc7c96988b03c90970485ead70',
     'b6ebfef2ddaf2621a8cbe8d3b9b40ada1e1cdbfa8d41458bc425094db1531711'),
)


def calculate(evaluator,alerts,legacy,smiles,barrier='local'):
    """The descriptors of one molecule, or ``None`` when it cannot be parsed.

    ``barrier`` selects the barrier model. ``'local'`` is the historical
    heuristic and produces exactly the dictionary this function always
    produced, key for key and value for value; ``'boiled_egg'`` replaces the
    two classes with the published contours and adds the descriptors and
    margins that decided them. Nothing is recomputed for a stored result: the
    model is part of the cache key, so the two never share an entry.
    """
    props=evaluator.calculate_properties(smiles)
    if props is None:return None
    result={k:v for k,v in props.items() if k!='Mol'}
    result.update(evaluator.screening_properties(props,alerts))
    result.update(BBB=evaluator.classify_bbb(props['TPSA'],props['WLOGP'],props['MW'],props['HBD'],props['RB']),
        HIA=evaluator.classify_hia(props['TPSA'],props['WLOGP']),
        PGP=evaluator.predict_pgp(props['MW'],props['TPSA'],props['WLOGP'],props['HBD']) if legacy else 'not_evaluated',
        _legacy_toxic=bool(evaluator.is_toxic(props['Mol'])) if legacy else False)
    if barrier=='boiled_egg':result.update(evaluator.classify_barriers_published(props['Mol']))
    return result


# The implementation digest is taken from the function as defined here, even
# if a caller replaces the module attribute.
_DEFINED=calculate


def _function_digest(function):
    source=textwrap.dedent(inspect.getsource(function))
    return hashlib.sha256(ast.dump(ast.parse(source),include_attributes=False).encode()).hexdigest()


def _valid(metadata):
    return isinstance(metadata,dict) and isinstance(metadata.get('properties'),dict)


class DescriptorCache:
    def __init__(self,destination,evaluator,alerts,legacy,barrier='local'):
        from rdkit import rdBase
        from caad.admet import MoleculeEvaluator
        from .cache_signature import components
        from .calculation_cache import CalculationCache
        from .stage_cache import file_digest
        self.cache=CalculationCache(NAMESPACE,destination)
        self.evaluator,self.alerts,self.legacy,self.barrier=evaluator,alerts,legacy,barrier
        evaluator_digest=file_digest(inspect.getfile(MoleculeEvaluator))
        # The barrier model joins the key only when it is not the historical
        # one, so a molecule already computed under the local heuristic keeps
        # the key it was stored under. Adding it unconditionally would have
        # discarded every entry in the project to record a choice that had not
        # changed.
        chosen={} if barrier=='local' else dict(barrier=barrier)
        self.components=components(operation='admet_descriptors',
            parameters=dict(alerts=alerts,legacy=bool(legacy),**chosen),tools={'rdkit':rdBase.rdkitVersion},
            implementation=dict(evaluator=evaluator_digest,calculation=_function_digest(_DEFINED)),
            schema_version=SCHEMA_VERSION)
        self.legacy_recipes=[dict(rdkit=rdBase.rdkitVersion,evaluator=evaluator_digest,wrapper=wrapper,
                                  alerts=alerts,legacy=bool(legacy)) for wrapper in LEGACY_WRAPPERS]
        # Entries written by the evaluator and the ``calculate`` of #111's
        # predecessor. The local path computes the same dictionary as before -
        # the published classifier only ever runs under its own key - so those
        # entries stay valid and are carried over instead of recomputed.
        self.superseded=[components(operation='admet_descriptors',
            parameters=dict(alerts=alerts,legacy=bool(legacy)),tools={'rdkit':rdBase.rdkitVersion},
            implementation=dict(evaluator=evaluator,calculation=calculation),
            schema_version=SCHEMA_VERSION)
            for evaluator,calculation in (SUPERSEDED_IMPLEMENTATIONS if barrier=='local' else ())]
        self.memory={};self.decisions=[];self.explained=0

    def get(self,smiles):
        from .cache_signature import signature
        from .calculation_cache import identity
        from .checkpoint_ledger import EXAMPLES
        subject=hashlib.sha256(str(smiles).encode()).hexdigest()
        key=signature(dict(self.components,inputs={'molecule':subject}))
        if key in self.memory:return copy.deepcopy(self.memory[key])
        metadata=self.cache.metadata(key)
        if not _valid(metadata):
            for earlier in self.superseded:
                old=self.cache.metadata(signature(dict(earlier,inputs={'molecule':subject})))
                if _valid(old):
                    metadata=dict(properties=old['properties'],components=self.components,subject=subject,
                                  carried_over=True)
                    self.cache.remember(key,{},metadata)
                    break
        if not _valid(metadata):
            for recipe in self.legacy_recipes:
                old=self.cache.metadata(identity(dict(recipe,smiles=smiles)))
                if _valid(old):
                    metadata=dict(properties=old['properties'],components=self.components,subject=subject,
                                  carried_over=True)
                    self.cache.remember(key,{},metadata)
                    break
        if _valid(metadata):
            self.decisions.append(dict(key=key,outcome='reused',subject=smiles))
            self.memory[key]=metadata['properties']
            return copy.deepcopy(metadata['properties'])
        reason,changes=self.cache.explain(key,self.components,subject,detail=self.explained<EXAMPLES) if self.cache.reuse else ('reuse_disabled',None)
        if changes:self.explained+=1
        started=time.monotonic()
        result=calculate(self.evaluator,self.alerts,self.legacy,smiles,self.barrier)
        self.decisions.append(dict(key=key,outcome='recomputed',reason=reason,seconds=time.monotonic()-started,
                                   subject=smiles,difference=changes))
        if result is None:return None
        self.cache.remember(key,{},dict(properties=result,components=self.components,subject=subject))
        self.memory[key]=result
        if len(self.decisions)>=500:self.flush()
        return copy.deepcopy(result)

    def flush(self):
        from .checkpoint_ledger import record_many
        record_many(LEDGER,self.decisions);self.decisions=[]
