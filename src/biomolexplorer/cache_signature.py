"""One deterministic signature model for every cacheable operation (ADR-004).

The platform already had five signatures, each correct for its own scope:
``stage_cache.stage_key``, ``preparation_cache.receptor_key``,
``ligand_cache.preparation_identity``, the per-calculation identity of
``vina_batch`` and the site/compound keys of ``dock6_cache``.  They agreed in
substance — canonical JSON over parameters, input content digests, tool digests
and an implementation digest — and differed in shape, so nothing could compare
two of them or say *why* two requests were not the same.

This module declares the shape.  Its value is not a new hash: it is
``difference``, which answers which component of a signature diverged.  A cache
that can only say "miss" forces a recomputation; one that can say "the charge
model differs" can refuse with a reason, which is what REQ-REUSE-002 and
REQ-REUSE-003 require.

The five existing keys are **mapped** onto this model in ADR-004, not replaced
by it: their hashes are the identity of scientific results the user has already
computed, and rewriting them would invalidate every one.  New signatures are
built here.
"""
import hashlib
import json

SIGNATURE_VERSION=2

# The declared components, in the order ADR-004 lists them.  A signature is
# the canonical JSON of exactly these keys; adding one is a version change.
COMPONENTS=('operation','operation_version','parameters','inputs','tools','implementation','schema_version')


def canonical(value):
    """The one serialization every signature in the platform agrees on."""
    return json.dumps(value,sort_keys=True,ensure_ascii=False,allow_nan=False)


def components(*,operation,operation_version=None,parameters=None,inputs=None,
               tools=None,implementation=None,schema_version=1):
    """The comparable description of a request, before it becomes a hash.

    ``parameters`` are the effective, resolved parameters only: cosmetic fields
    such as a block's position or title are excluded by the caller, as they
    already are today.  ``inputs`` maps each input to the digest of its
    content, never to a path, so a relocated project keeps its signature.
    """
    return {'operation':operation,'operation_version':operation_version,
            'parameters':dict(parameters or {}),'inputs':dict(inputs or {}),
            'tools':dict(tools or {}),'implementation':implementation,
            'schema_version':schema_version}


def signature(value=None,**fields):
    """The deterministic signature of a request."""
    value=value if value is not None else components(**fields)
    missing=[name for name in COMPONENTS if name not in value]
    if missing:
        raise ValueError('A assinatura não declara os componentes: '+', '.join(missing))
    payload={'signature_version':SIGNATURE_VERSION}
    payload.update({name:value[name] for name in COMPONENTS})
    return hashlib.sha256(canonical(payload).encode()).hexdigest()


def difference(available,requested):
    """Which components of two requests diverge, and how.

    Returned in the declared order, so a report reads the same way every time.
    Nested mappings are compared key by key, because "the parameters differ" is
    not a reason a user can act on, while "``charge_type``: gas ≠ am1bcc" is.
    """
    found=[]
    for name in COMPONENTS:
        first,second=available.get(name),requested.get(name)
        if first==second:continue
        if isinstance(first,dict) and isinstance(second,dict):
            for key in sorted(set(first)|set(second)):
                if first.get(key)!=second.get(key):
                    found.append({'component':name,'field':key,
                                  'available':first.get(key),'requested':second.get(key)})
        else:
            found.append({'component':name,'field':None,'available':first,'requested':second})
    return found


def describe(entries):
    """A short, readable account of a divergence, for a log or a prompt."""
    parts=[]
    for entry in entries:
        name=entry['component']+('.'+str(entry['field']) if entry['field'] is not None else '')
        parts.append('%s: %s ≠ %s'%(name,canonical(entry['available']),canonical(entry['requested'])))
    return '; '.join(parts)
