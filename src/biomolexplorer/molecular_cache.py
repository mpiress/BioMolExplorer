"""Durable, compressed per-molecule fingerprint memoization without pickle.

Each fingerprint is keyed by the signature model of ADR-004: the protocol
(kind, radius, bit count) as parameters, the canonical isomeric SMILES as the
input, RDKit as the tool, and the digests of the worker function and of the
molecule parser as the implementation.  The components are stored with the
entry, so a miss on a molecule that was computed under another protocol says
which component differs, and every unit is recorded in the job's checkpoint
ledger (``checkpoint_ledger``).

Entries written before the signature model (table ``entries``, keyed by the
SHA-256 of a protocol string) stay readable: a request that misses its
signature looks up the legacy key, verifies the payload, and copies it under
the signature.  The legacy table is never written, so an earlier release that
shares this cache keeps working.
"""
import ast
import hashlib
import inspect
import json
import os
from pathlib import Path
import sqlite3
import textwrap
import time
import zlib

NAMESPACE='fingerprints'
SCHEMA_VERSION=1


def _valid(vector):
    return isinstance(vector,list) and bool(vector) and all(type(v) is int and v in (0,1) for v in vector)


def _decode(payload,sha):
    """The vector of a stored payload, or ``None`` when it does not verify."""
    try:
        if hashlib.sha256(payload).hexdigest()!=sha:return None
        vector=json.loads(zlib.decompress(payload))
    except (ValueError,zlib.error,TypeError):
        return None
    return vector if _valid(vector) else None


def protocol_components(kind,radius,n_bits):
    """The signature components of a fingerprint protocol, without the molecule."""
    from rdkit import rdBase
    from kernel.descriptors import Descriptors
    from .cache_signature import components
    from .stage_cache import file_digest
    from . import molecular_parsing
    worker=getattr(Descriptors,{'morgan':'morgan_worker','maccs':'maccs_worker','pharmacophore':'pharmacophore_worker'}[kind])
    return components(operation='fingerprint',
        parameters=dict(kind=kind,radius=radius if kind=='morgan' else None,bits=n_bits if kind=='morgan' else None),
        tools={'rdkit':rdBase.rdkitVersion},
        implementation={'worker':hashlib.sha256(ast.dump(ast.parse(textwrap.dedent(inspect.getsource(worker))),include_attributes=False).encode()).hexdigest(),
                        'parsing':file_digest(molecular_parsing.__file__)},
        schema_version=SCHEMA_VERSION)


def _legacy_protocol(base):
    """The protocol string the entries of the first schema were keyed by."""
    return json.dumps(dict(schema=1,kind=base['parameters']['kind'],radius=base['parameters']['radius'],
        bits=base['parameters']['bits'],rdkit=base['tools']['rdkit'],implementation=base['implementation']['worker'],
        parsing=base['implementation']['parsing']),sort_keys=True)


def _schema(db):
    db.execute('PRAGMA journal_mode=WAL');db.execute('PRAGMA synchronous=FULL')
    db.execute('CREATE TABLE IF NOT EXISTS entries (key TEXT PRIMARY KEY,label TEXT,protocol TEXT,payload BLOB,sha TEXT)')
    db.execute('''CREATE TABLE IF NOT EXISTS signed (key TEXT PRIMARY KEY,label TEXT NOT NULL,components TEXT NOT NULL,
        payload BLOB NOT NULL,sha TEXT NOT NULL,created REAL NOT NULL)''')
    db.execute('CREATE INDEX IF NOT EXISTS signed_label ON signed(label)')


def _chunks(values,size=400):
    for start in range(0,len(values),size):yield values[start:start+size]


def fingerprints(frame,compute,kind,radius,n_bits):
    base=os.environ.get('BIOMOL_CACHE_DIR')
    if not base or os.environ.get('BIOMOL_REUSE_RESULTS')=='0':return compute(frame)
    from rdkit import Chem
    from .cache_signature import canonical,difference,signature
    from .checkpoint_ledger import EXAMPLES,record_many
    from .molecular_parsing import mol_from_smiles
    directory=Path(base)/'calculations/molecular';directory.mkdir(parents=True,exist_ok=True)
    protocol=protocol_components(kind,radius,n_bits)
    stored_protocol=canonical(protocol)
    legacy_protocol=_legacy_protocol(protocol)
    keys=[];labels={};legacy={}
    for smile in frame['smiles']:
        molecule=mol_from_smiles(smile)
        canonical_smiles=Chem.MolToSmiles(molecule,isomericSmiles=True) if molecule is not None else str(smile)
        key=signature(dict(protocol,inputs={'molecule':hashlib.sha256(canonical_smiles.encode()).hexdigest()}))
        keys.append(key);labels[key]=canonical_smiles
        legacy[key]=hashlib.sha256((legacy_protocol+'\n'+canonical_smiles).encode()).hexdigest()
    decisions=[]
    with sqlite3.connect(directory/'fingerprints.sqlite3',timeout=60) as db:
        _schema(db)
        values={};unique=list(dict.fromkeys(keys));damaged=set()
        for chunk in _chunks(unique):
            for key,payload,sha in db.execute('SELECT key,payload,sha FROM signed WHERE key IN ('+','.join('?'*len(chunk))+')',chunk):
                vector=_decode(payload,sha)
                if vector is None:damaged.add(key)
                else:values[key]=vector
        # Entries of the first schema, verified and carried over.
        remaining=[key for key in unique if key not in values]
        by_legacy={legacy[key]:key for key in remaining}
        for chunk in _chunks(list(by_legacy)):
            for old,stored,payload,sha in db.execute('SELECT key,protocol,payload,sha FROM entries WHERE key IN ('+','.join('?'*len(chunk))+')',chunk):
                key=by_legacy[old]
                vector=_decode(payload,sha) if stored==legacy_protocol else None
                if vector is None:continue
                values[key]=vector;damaged.discard(key)
                db.execute('INSERT OR REPLACE INTO signed VALUES (?,?,?,?,?,?)',(key,labels[key],stored_protocol,payload,sha,time.time()))
        for key in unique:
            if key in values:decisions.append(dict(key=key,outcome='reused',subject=labels[key]))
        missing={key:index for index,key in reversed(list(enumerate(keys))) if key not in values}
        if missing:
            selected=list(missing)
            # Why each unit missed: another protocol computed this molecule, or
            # nothing did.  The difference itself is read for a few of them.
            other={}
            for chunk in _chunks(sorted({labels[key] for key in selected})):
                for label,components in db.execute('SELECT label,components FROM signed WHERE label IN ('+','.join('?'*len(chunk))+') AND components<>?',
                                                   (*chunk,stored_protocol)):
                    other.setdefault(label,components)
            started=time.monotonic()
            computed=compute(frame.iloc[[missing[key] for key in selected]])
            seconds=(time.monotonic()-started)/max(1,len(selected))
            explained=0
            for key,vector in zip(selected,computed['fingerprint']):
                found=other.get(labels[key])
                reason='content_changed' if key in damaged else 'signature_changed' if found else 'no_candidate'
                changes=None
                if found and explained<EXAMPLES:
                    changes=difference(json.loads(found),protocol);explained+=1
                decisions.append(dict(key=key,outcome='recomputed',reason=reason,seconds=seconds,subject=labels[key],difference=changes))
                if vector is None:continue
                vector=vector if isinstance(vector,list) else list(vector)
                payload=zlib.compress(json.dumps(vector,separators=(',',':'),default=int).encode())
                db.execute('INSERT OR REPLACE INTO signed VALUES (?,?,?,?,?,?)',
                           (key,labels[key],stored_protocol,payload,hashlib.sha256(payload).hexdigest(),time.time()))
                values[key]=vector
    record_many(NAMESPACE,decisions)
    import pandas as pd
    return pd.DataFrame({'fingerprint':[values.get(key) for key in keys]})
