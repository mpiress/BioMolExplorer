"""When a prepared receptor may be reused, and why one may not.

Redocking, AutoDock Vina and DOCK6 all need a prepared receptor, and today each
prepares its own: the PHASE-00 assessment measured the same receptor prepared
three times.  Reusing one across the three is the point of PHASE-03, and the
condition is that *compatibility* be decidable — not assumed.

``preparation_cache.receptor_key`` already hashes the dimensions that matter,
which is enough to find an exact match and not enough to explain a miss: a hash
says "different", never "the charge model differs".  This module declares the
dimensions as values, so an entry can be compared field by field and refused
with the reason recorded (REQ-REUSE-002, REQ-REUSE-003).

A missing dimension is never treated as a match.  An entry published before the
descriptor existed has no dimensions to compare, so it stays usable by its own
exact key — as it always was — and is not eligible for reuse by another module:
insufficient provenance is not reused automatically (REQ-PROV-002).
"""
from .cache_signature import canonical

# Each dimension names what it reads and why a difference matters.  The order
# is the order a rejection is reported in.
DIMENSIONS=(
    ('source_structure','O arquivo de estrutura de origem'),
    ('chain','A cadeia selecionada'),
    ('model','O modelo selecionado'),
    ('solvent','A remoção das águas'),
    ('cofactors','Os cofatores retidos'),
    ('protonation','A protonação'),
    ('ph','O pH'),
    ('charge_model','O modelo de cargas'),
    ('minimization','A minimização'),
    ('tools','A ferramenta de preparo e sua versão'),
    ('formats','Os formatos exigidos pelo consumidor'),
)

LABELS=dict(DIMENSIONS)

# What each consumer needs to receive.  A receptor prepared with fewer formats
# than the consumer requires is not a hit: the missing file would have to be
# produced anyway, and a partial reuse is how a silent inconsistency starts.
CONSUMER_FORMATS={
    'redocking':('.dockprep.mol2','.noH.pdb'),
    'docking_vina':('.dockprep.pdbqt',),
    # GNINA reads Vina's rigid receptor, so it needs the same single format.
    'docking_gnina':('.dockprep.pdbqt',),
    'docking_dock6':('.dockprep.mol2','.noH.pdb'),
    'prepare_structures':('.dockprep.mol2','.noH.pdb'),
}


def descriptor(*,source_digest,chain,options,ph,tools,formats,model=None):
    """The comparable description of one prepared receptor.

    ``options`` is the effective preparation configuration, the same mapping
    ``redocking_config`` normalizes, so the dimensions below are read from what
    the preparation actually used rather than from what a form offered.
    """
    receptor=dict(options.get('receptor') or {})
    return {'source_structure':source_digest,
            'chain':str(chain) if chain is not None else None,
            'model':str(model) if model is not None else None,
            'solvent':bool(receptor.get('remove_solvent',True)),
            'cofactors':sorted(str(value) for value in options.get('cofactors') or ()),
            'protonation':{'remove_hydrogens':bool(receptor.get('remove_hydrogens',True)),
                           'add_hydrogens':bool(receptor.get('add_hydrogens',True))},
            'ph':ph,
            'charge_model':receptor.get('charge_type','gas'),
            'minimization':bool(receptor.get('minimize',True)),
            'tools':dict(tools or {}),
            'formats':sorted(set(formats or ()))}


def required_formats(operation):
    """The formats one consumer requires, or none when it is not a consumer."""
    return CONSUMER_FORMATS.get(operation,())


def evaluate(available,requested):
    """Whether a published receptor satisfies a request, and why not.

    ``formats`` is the one dimension that is not an equality: the consumer needs
    its formats to be present, and a receptor that carries more is still a hit.
    Every other dimension must match exactly.
    """
    if not available:
        return {'compatible':False,'rejections':[{'dimension':'descriptor','reason':
            'O receptor publicado não registra como foi preparado, então a compatibilidade não pode ser estabelecida.',
            'available':None,'requested':None}]}
    rejections=[]
    for name,_ in DIMENSIONS:
        first,second=available.get(name),requested.get(name)
        if name=='formats':
            missing=sorted(set(second or ())-set(first or ()))
            if missing:
                rejections.append({'dimension':name,'reason':
                    LABELS[name]+' não está entre os publicados: falta '+', '.join(missing)+'.',
                    'available':first,'requested':second})
            continue
        if name not in requested:
            # A dimension the request does not state is not compared: the
            # caller decides which ones apply, and silence is never a match.
            continue
        if first!=second:
            rejections.append({'dimension':name,'reason':
                LABELS[name]+' difere: publicado '+canonical(first)+', solicitado '+canonical(second)+'.',
                'available':first,'requested':second})
    return {'compatible':not rejections,'rejections':rejections}


def report(decision):
    """One line naming every reason a receptor was refused."""
    return ' '.join(entry['reason'] for entry in decision.get('rejections',()))
