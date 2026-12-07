"""Project-scoped, content-addressed native preparation shared by all blocks.

Immutable entries are published by atomic rename only after every required file
has been validated. Readers verify every digest; failures are never cache hits.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
from uuid import uuid4

from .stage_cache import file_digest
from .redocking_config import DEFAULTS
from .storage import copy_out

LEDGER='receptor_preparation'
# ``receptor_key`` notes the components of each key it computes, and the
# subject, so ``restore`` and ``publish`` can record the unit and explain a
# miss without a change to their callers' signatures.  Process-local.
_described={}
_pending={}


def receptor_key(source,record,options,ph):
    import ast
    import inspect
    import textwrap
    from .paths import resolve_path
    from . import chimera_preparation
    from .redocking_config import configure_template
    from caad.docking import Docking
    protocol=hashlib.sha256()
    for function in (configure_template,Docking.generate_docking_script,Docking.prepare_on_chimera,Docking.validate_prepared_file):
        protocol.update(ast.dump(ast.parse(textwrap.dedent(inspect.getsource(function))),include_attributes=False).encode())
    tools=tool_manifest()
    templates={name:file_digest(resolve_path('src/scripts/chimera/'+name+'.template'))
               for name in ('prepare_complex','prepare_receptor')}
    payload=dict(schema=1,source=file_digest(source),chain=str(record[3]),
        receptor=dict(DEFAULTS,**options.get('receptor',{})),cofactors=sorted(set(options.get('cofactors',[]))),
        ph=ph,templates=templates,tools=tools,implementation=file_digest(chimera_preparation.__file__),protocol=protocol.hexdigest())
    key=hashlib.sha256(json.dumps(payload,sort_keys=True).encode()).hexdigest()
    _described[key]=(payload_components(payload,code=str(record[0])),f'{record[0]}_{record[3]}')
    return key


def payload_components(payload,code=None):
    """The ADR-004 reading of a ``receptor_key`` payload.

    The key is not rebuilt from these: ADR-004 maps the existing signature,
    so no published receptor is invalidated.  ``code`` only names the
    structure in a difference; the key identifies it by ``source``.
    """
    from .cache_signature import components
    inputs=dict(source=payload['source'],chain=payload['chain'])
    if code is not None:inputs['code']=code
    return components(operation='receptor_preparation',
        parameters=dict(receptor=payload['receptor'],cofactors=payload['cofactors'],ph=payload['ph']),
        inputs=inputs,tools=payload['tools'],
        implementation=dict(implementation=payload['implementation'],protocol=payload['protocol'],
                            **{'template:'+name:digest for name,digest in payload['templates'].items()}),
        schema_version=payload['schema'])


def _record(key,outcome,**details):
    from .checkpoint_ledger import record
    described=_described.get(key)
    record(LEDGER,key,outcome,subject=described[1] if described else None,**details)


def _index(base):
    from .checkpoint_ledger import SubjectIndex
    return SubjectIndex(base)


def tool_manifest(search_path=None):
    tools={}
    for tool in ('chimera','obabel'):
        path=shutil.which(tool,path=search_path)
        if path:
            executable=Path(path).resolve();tools[tool]=file_digest(executable)
            if tool=='chimera':
                native=executable.parent.parent
                for relative in ('share/AddCharge/__init__.py','share/AddH/__init__.py','share/DockPrep/__init__.py',
                                 'share/MMMD/MMTKinter.py','bin/amber18/bin/sqm','bin/amber18/bin/antechamber'):
                    dependency=native/relative
                    if dependency.is_file():tools[relative]=file_digest(dependency)
    return tools


def root():
    if os.environ.get('BIOMOL_REUSE_RESULTS')=='0':return None
    value=os.environ.get('BIOMOL_CACHE_DIR')
    return Path(value)/'preparation'/'receptors' if value else None


def describe(source,record,options,ph,*,formats=()):
    """The comparable description of how a receptor was prepared.

    ``receptor_key`` hashes these same dimensions, which finds an exact match
    and cannot explain a miss.  Recording the values lets a consumer be refused
    with the reason (REQ-REUSE-002, REQ-REUSE-003).
    """
    from .receptor_compatibility import descriptor
    options=options or {}
    # The same effective configuration ``receptor_key`` hashes: the defaults
    # merged with the pair's options, and the cofactors as a sorted set.
    effective={'receptor':dict(DEFAULTS,**options.get('receptor',{})),
               'cofactors':sorted(set(options.get('cofactors',[])))}
    return descriptor(source_digest=file_digest(source),chain=record[3],
                      options=effective,ph=ph,tools=tool_manifest(),formats=formats)


def shared_store():
    """The content store that backs receptor materialization, when enabled."""
    value=os.environ.get('BIOMOL_CACHE_DIR')
    if not value or os.environ.get('BIOMOL_REUSE_RESULTS')=='0':return None
    from .content_store import ContentStore
    return ContentStore(Path(value)/'store')


def materialize_receptor(prepared,receptor,destination,suffixes=('.dockprep.mol2','.noH.pdb')):
    """Give a consumer the prepared receptor without copying its bytes again.

    The receptor of one pair is the receptor of every other pair that shares
    it, and F-06 measured 36 to 37 identical copies of it in one project.  The
    bytes enter the content store once and each consumer receives a hard link
    to the read-only object: it costs no bytes on a filesystem without
    copy-on-write, and anything that writes in place is refused by the kernel
    instead of corrupting a receptor the other pairs are reading.

    The DOCK6 adapter only ever reads this directory — every use of
    ``receptorpath`` builds an input path — so the link is sound, and the
    read-only mode keeps it that way if that ever changes.  Without a store the
    previous copy is made.
    """
    store=shared_store()
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=True)
    for suffix in suffixes:
        source=Path(prepared)/(receptor+suffix)
        target=destination/(receptor+suffix)
        if store is None:
            copy_out(source,target);continue
        digest=store.put(source)
        store.materialize(digest,target,'shared',verify=False)
    return destination


def entry_descriptor(key):
    """The descriptor a published entry recorded, or ``None`` for an older one."""
    base=root()
    if base is None:return None
    try:
        manifest=json.loads((base/key/'manifest.json').read_text())
    except (OSError,ValueError):
        return None
    return manifest.get('descriptor') if manifest.get('key')==key else None


def restore(key,prepared,prefix):
    base=root()
    if base is None:return False
    restored=_restore(base,key,prepared,prefix)
    described=_described.get(key)
    if restored:
        _record(key,'reused')
        if described:_index(base).remember(described[1],described[0])
    elif key not in _pending:
        reason,changes=(_index(base).explain(described[0],described[1],exists=(base/key).exists())
                        if described else ('no_candidate',None))
        _pending[key]=(reason,changes)
    return restored


def _restore(base,key,prepared,prefix):
    entry=base/key;prepared=Path(prepared)
    try:
        manifest=json.loads((entry/'manifest.json').read_text())
        if manifest.get('key')!=key:return False
        required={'.dockprep.mol2','.noH.pdb'}
        if not required<=set(manifest['files']):return False
        for suffix,digest in manifest['files'].items():
            if not suffix.startswith('.') or '/' in suffix or '\\' in suffix:return False
            if file_digest(entry/('receptor'+suffix))!=digest:return False
        for suffix in manifest['files']:
            target=prepared/(prefix+suffix)
            copy_out(entry/('receptor'+suffix),target)
            # An entry file is a hard link to a read-only store object, so the
            # copy would come out read-only without this.  ``copy_out`` already
            # adds the owner's write permission; the mode is narrowed further
            # because what a job receives belongs to the job, and the
            # scientific wrappers rewrite their prepared files.
            os.chmod(target,0o600)
        return True
    except (OSError,ValueError,KeyError):return False


def publish(key,prepared,prefix,descriptor=None):
    base=root()
    if base is None:return
    prepared=Path(prepared);required=('.dockprep.mol2','.noH.pdb')
    if not all((prepared/(prefix+s)).is_file() and (prepared/(prefix+s)).stat().st_size for s in required):return
    base.mkdir(parents=True,exist_ok=True)
    if restore_valid(base/key):return
    # Scientific caller validates native exports before publication.
    store=shared_store()
    with tempfile.TemporaryDirectory(dir=base,prefix='.building-') as temp:
        work=Path(temp);files={}
        for suffix in (*required,'.dockprep.pdbqt','.dockprep.preparation.json'):
            source=prepared/(prefix+suffix)
            if not source.is_file():continue
            # The entry used to keep a second copy of bytes the store already
            # held: #40 measured 1.1 MB per receptor key in four distinct
            # inodes.  The bytes enter the store once and the entry is a hard
            # link to the read-only object, so the entry costs no bytes and
            # anything that writes in place is refused instead of corrupting
            # what another pair is reading.  Without a store the copy stays.
            if store is None:
                copy_out(source,work/('receptor'+suffix));files[suffix]=file_digest(source)
                continue
            digest=store.put(source)
            store.materialize(digest,work/('receptor'+suffix),'shared',verify=False)
            files[suffix]=digest
        # The descriptor is recorded beside the files, so a later consumer can
        # be refused with the dimension that differs instead of a bare miss.
        # An entry published before it existed simply has none, and stays
        # usable by its own exact key.
        entry=dict(key=key,files=files)
        if descriptor:entry['descriptor']=dict(descriptor,formats=sorted(files))
        (work/'manifest.json').write_text(json.dumps(entry,sort_keys=True)+'\n')
        target=base/key
        # An invalid entry is quarantined atomically, never overwritten in place.
        if target.exists() and not restore_valid(target):
            quarantine=base/('.invalid-'+uuid4().hex)
            try:target.rename(quarantine)
            except FileNotFoundError:pass
            else:shutil.rmtree(quarantine,ignore_errors=True)
        try:work.rename(target)
        except OSError:
            if not restore_valid(target):raise
    described=_described.get(key)
    if described:_index(base).remember(described[1],described[0])
    pending=_pending.pop(key,None)
    if pending is not None:
        # Receptors are prepared together in one Chimera session, so the
        # time of one is not measured; its avoided time is reported unknown.
        _record(key,'recomputed',reason=pending[0],difference=pending[1])


def restore_valid(entry):
    try:
        meta=json.loads((entry/'manifest.json').read_text())
        return meta.get('key')==entry.name and {'.dockprep.mol2','.noH.pdb'}<=set(meta['files']) and all(
            s.startswith('.') and '/' not in s and '\\' not in s and file_digest(entry/('receptor'+s))==digest for s,digest in meta['files'].items())
    except (OSError,ValueError,KeyError):return False
