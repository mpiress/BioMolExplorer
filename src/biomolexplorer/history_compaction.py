"""Rewrite full history snapshots in the compact form, without losing a byte.

Since PHASE-02 a history event stores each run's stages once, as a
content-addressed blob under ``.history/run-stages``, and the snapshot refers
to it (``project_state._snapshot_runs``).  Snapshots written before that keep
a full copy of every run in every event: 413 of them in the large reference
project hold 211 GB, most of it the same run states repeated (F-01).

This module migrates those snapshots to the compact form (ADR-009, ADR-010):

* **Streaming.**  A snapshot can hold several gigabytes of JSON (6.9 GB
  measured), which no process can decode.  A tokenizer walks the file through
  ``mmap`` and finds each run's ``stages`` array without decoding it; only
  the brackets and the keys near the top are examined.
* **Exact.**  The blob is the literal text of the ``stages`` array, so the
  information is moved, not re-encoded.  ``read_snapshot`` reads it back with
  ``source_root_json`` set to ``"@project"``, the root the full snapshot
  already used, which makes its path translation the identity.
* **Verified before it replaces anything.**  The compact file and its blobs
  must reconstruct the original bytes, checked by SHA-256 over the whole
  file, and the compact file must decode.  Only then is the original replaced,
  atomically, after the blobs and the new file are on disk.  At every instant
  the snapshot path holds either the original or a verified equivalent.

Snapshots that already refer to blobs, or to another snapshot, are left alone.
"""
import hashlib
import json
import mmap
import os
import re
import tempfile
from pathlib import Path

# A ``stages`` array this small costs less inline than as a reference.
MINIMUM=1024
_TOKEN=re.compile(rb'"[^"\\]*(?:\\.[^"\\]*)*"|[\[\]{}]')
_SPACE=b' \t\r\n'
REFERENCE_ROOT=json.dumps('@project')


def _key(buffer,start,end):
    """Whether the string token ``[start,end)`` is an object key."""
    position=end
    while position<len(buffer) and buffer[position] in _SPACE:position+=1
    return position<len(buffer) and buffer[position]==0x3a  # ':'


def stage_ranges(buffer):
    """Byte ranges of each run's ``stages`` array in a full snapshot.

    Returns ``None`` when the file is not a full snapshot (already compact,
    a reference, or not a JSON object).
    """
    start=0
    while start<len(buffer) and buffer[start] in _SPACE:start+=1
    if start>=len(buffer) or buffer[start]!=0x7b:return None
    ranges=[];depth=0;expect=None;runs_depth=None;stages_start=None
    for match in _TOKEN.finditer(buffer):
        first=buffer[match.start()]
        if first==0x22:  # a string
            # Keys are examined only where they decide something: the top
            # level and the run objects.  The bulk of the file, inside the
            # stages, costs one iteration per string and no copy.
            if depth==1 or (runs_depth is not None and depth==runs_depth+1):
                if _key(buffer,match.start(),match.end()):
                    name=buffer[match.start():match.end()]
                    if depth==1 and name in (b'"_compact_runs"',b'"_snapshot_reference"'):return None
                    expect=(b'runs' if depth==1 and name==b'"runs"' else
                            b'stages' if depth!=1 and name==b'"stages"' else None)
                else:expect=None
            continue
        if first in (0x7b,0x5b):  # { [
            depth+=1
            if expect==b'runs' and first==0x5b:runs_depth=depth
            elif expect==b'stages' and first==0x5b:stages_start=match.start()
            expect=None
        else:
            if stages_start is not None and depth==runs_depth+2 and first==0x5d:
                ranges.append((stages_start,match.end()));stages_start=None
            if runs_depth is not None and depth==runs_depth and first==0x5d:runs_depth=None
            depth-=1;expect=None
    return ranges if depth==0 else None


def _worth(ranges):
    return [(start,end) for start,end in ranges or () if end-start>MINIMUM]


def top_level_value(buffer,key):
    """Decoded value of one top-level object or array, without decoding the rest.

    Used to read the ``files`` map of a snapshot too large to decode whole.
    Returns ``None`` when the key is absent or its value is not a container.
    """
    wanted=json.dumps(key).encode();depth=0;expect=False;start=None
    for match in _TOKEN.finditer(buffer):
        first=buffer[match.start()]
        if first==0x22:
            if depth==1 and start is None:
                expect=_key(buffer,match.start(),match.end()) and buffer[match.start():match.end()]==wanted
            continue
        if first in (0x7b,0x5b):
            depth+=1
            if expect and depth==2:start=match.start()
            expect=False
        else:
            depth-=1
            if start is not None and depth==1:
                return json.loads(bytes(buffer[start:match.end()]).decode('utf-8'))
    return None


def snapshot_references(path):
    """``(blob digests, run-stage digests)`` one snapshot refers to, or ``None``.

    A full snapshot is read through ``mmap`` and only its ``files`` map is
    decoded; a compact one is small enough to decode.  A reference snapshot
    adds nothing of its own.
    """
    path=Path(path)
    with path.open('rb') as stream,mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ) as buffer:
        head=bytes(buffer[:200])
        if b'"_snapshot_reference"' in head:return set(),set()
        if b'"_compact_runs"' in head:
            value=json.loads(bytes(buffer).decode('utf-8'))
            files=value.get('files') or {}
            stages={run['stages']['_stage_blob'] for run in value.get('runs') or ()
                    if isinstance(run,dict) and isinstance(run.get('stages'),dict) and run['stages'].get('_stage_blob')}
        else:
            files=top_level_value(buffer,'files') or {};stages=set()
    return {info['sha256'] for info in files.values() if isinstance(info,dict) and info.get('sha256')},stages


def _reference(digest):
    return json.dumps({'_stage_blob':digest,'source_root_json':REFERENCE_ROOT}).encode()


def assess(path):
    """What compacting one snapshot would write, read without writing.

    ``None`` when the snapshot is not full or holds no run worth moving out.
    Otherwise its size, the size the
    compact file would have, and each blob as ``(digest, size)``.
    """
    path=Path(path)
    size=path.stat().st_size
    if not size:return None
    with path.open('rb') as stream,mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ) as buffer:
        ranges=_worth(stage_ranges(buffer))
        if not ranges:return None
        blobs=[];compact=size+len(b'"_compact_runs": true, ')
        for start,end in ranges:
            digest=hashlib.sha256(buffer[start:end]).hexdigest()
            blobs.append((digest,end-start))
            compact+=len(_reference(digest))-(end-start)
    return dict(size=size,compact_size=compact,blobs=blobs)


def _write_blob(folder,digest,content):
    target=folder/(digest+'.json')
    if target.is_file() and target.stat().st_size==len(content):return 0
    with tempfile.NamedTemporaryFile(dir=folder,prefix='pending-',delete=False) as stream:
        temporary=Path(stream.name)
        stream.write(content);stream.flush();os.fsync(stream.fileno())
    try:
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)
    return len(content)


def compact(path):
    """Replace one full snapshot by its verified compact form.

    Returns ``(bytes_before, bytes_after, blob_bytes_written)``, or ``None`` when
    the snapshot is not full or holds no run worth moving out.  Raises, leaving the original in place, if the
    verification fails.
    """
    from .storage import sync_directory
    path=Path(path)
    blobs=path.parent.parent/'run-stages';blobs.mkdir(parents=True,exist_ok=True)
    with path.open('rb') as stream,mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ) as buffer:
        ranges=_worth(stage_ranges(buffer))
        if not ranges:return None
        original=hashlib.sha256()
        for offset in range(0,len(buffer),1<<24):original.update(buffer[offset:offset+(1<<24)])
        written=0;references=[]
        for start,end in ranges:
            content=buffer[start:end];digest=hashlib.sha256(content).hexdigest()
            written+=_write_blob(blobs,digest,content);references.append(digest)
        sync_directory(blobs)
        opening=buffer.find(b'{')
        with tempfile.NamedTemporaryFile(dir=path.parent,prefix='.compact-',delete=False) as stream:
            temporary=Path(stream.name)
            stream.write(buffer[:opening+1]+b'"_compact_runs": true, ')
            position=opening+1
            for (start,end),digest in zip(ranges,references):
                stream.write(buffer[position:start]);stream.write(_reference(digest));position=end
            stream.write(buffer[position:]);stream.flush();os.fsync(stream.fileno())
        try:
            _verify(temporary,blobs,original.hexdigest())
            before=len(buffer)
        except BaseException:
            temporary.unlink(missing_ok=True);raise
    after=temporary.stat().st_size
    temporary.replace(path);sync_directory(path.parent)
    return before,after,written


def _verify(candidate,blobs,expected):
    """The compact file and its blobs give back the original bytes."""
    value=json.loads(candidate.read_text(encoding='utf-8'))
    if value.get('_compact_runs') is not True:raise ValueError('Snapshot compacto inválido.')
    content=candidate.read_bytes()
    marker=b'"_compact_runs": true, '
    opening=content.find(b'{')
    if content[opening+1:opening+1+len(marker)]!=marker:raise ValueError('Snapshot compacto inválido.')
    body=content[:opening+1]+content[opening+1+len(marker):]
    rebuilt=hashlib.sha256();position=0
    for run in value.get('runs') or ():
        reference=run.get('stages')
        if not isinstance(reference,dict) or '_stage_blob' not in reference:continue
        encoded=_reference(reference['_stage_blob'])
        index=body.find(encoded,position)
        if index<0:raise ValueError('Referência de etapas ausente no snapshot compacto.')
        stored=(blobs/(reference['_stage_blob']+'.json')).read_bytes()
        if hashlib.sha256(stored).hexdigest()!=reference['_stage_blob']:
            raise ValueError('Blob de etapas corrompido durante a compactação.')
        rebuilt.update(body[position:index]);rebuilt.update(stored);position=index+len(encoded)
    rebuilt.update(body[position:])
    if rebuilt.hexdigest()!=expected:
        raise ValueError('A compactação do snapshot não reproduz o original; nada foi substituído.')
