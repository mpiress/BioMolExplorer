"""Disposable cache of derived visualizations (ADR-011).

A rendered view (a PNG report, for example) is a pure function of its source
files, the view parameters, the renderer and the run whose names label it.
The key holds all four: the SHA-256 of every source file, the parameters,
the renderer version and the run and project revisions.  A changed source,
a curated run or a new renderer therefore never reads an old entry.

Entries live under ``<project>/.biomolexplorer/cache/views``, beside the
result indexes: outside the scientific artifacts, the history snapshots and
the catalog.  Deleting the directory only costs a rebuild.  Each entry
stores the SHA-256 of its payload; an entry that does not match it, or that
cannot be read, is rebuilt.
"""
import hashlib
import json
import os
from pathlib import Path
import tempfile

from . import __version__
from .result_state import input_digest

SCHEMA_VERSION=1
MAX_ENTRIES=256
# Trimming lists the cache directory, so it runs once every TRIM_EVERY
# writes of the process rather than on each miss.
TRIM_EVERY=32
_HEADER_LIMIT=4096
_WRITES=[0]


class ViewCache:
    def __init__(self,project_root,*,max_entries=MAX_ENTRIES):
        self.root=Path(project_root)/'.biomolexplorer/cache/views'
        self.max_entries=max_entries
        self.hits=0;self.misses=0

    @staticmethod
    def key(renderer,renderer_version,sources,parameters,revision):
        """The entry name; sources are hashed by content, not by path."""
        payload=dict(schema=SCHEMA_VERSION,software=__version__,renderer=renderer,renderer_version=renderer_version,
                     sources=sorted(input_digest(path) for path in sources),parameters=parameters,revision=revision)
        return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':'),default=str).encode()).hexdigest()

    def get_or_build(self,renderer,renderer_version,sources,parameters,revision,build):
        """Return the cached bytes for this view, building them on a miss."""
        key=self.key(renderer,renderer_version,sources,parameters,revision)
        path=self.root/(key+'.view')
        cached=self._read(path)
        if cached is not None:
            self.hits+=1;return cached
        self.misses+=1
        content=build()
        if not isinstance(content,(bytes,bytearray)):raise TypeError('A visualização em cache deve ser binária.')
        self._write(path,bytes(content),dict(renderer=renderer,renderer_version=renderer_version))
        return bytes(content)

    @staticmethod
    def _read(path):
        try:
            with path.open('rb') as stream:
                header=json.loads(stream.readline(_HEADER_LIMIT))
                content=stream.read()
        except (OSError,ValueError):return None
        if (not isinstance(header,dict) or header.get('schema')!=SCHEMA_VERSION or header.get('size')!=len(content)
                or header.get('sha256')!=hashlib.sha256(content).hexdigest()):
            # Truncated, foreign or corrupted: drop it; the caller rebuilds.
            path.unlink(missing_ok=True);return None
        try:os.utime(path)
        except OSError:pass
        return content

    def _write(self,path,content,metadata):
        header=dict(metadata,schema=SCHEMA_VERSION,size=len(content),sha256=hashlib.sha256(content).hexdigest())
        try:
            path.parent.mkdir(parents=True,exist_ok=True)
            handle,temporary=tempfile.mkstemp(dir=path.parent,prefix='.'+path.name,suffix='.tmp')
            try:
                with os.fdopen(handle,'wb') as stream:
                    stream.write(json.dumps(header,sort_keys=True).encode()+b'\n');stream.write(content)
                os.replace(temporary,path)
            except BaseException:
                Path(temporary).unlink(missing_ok=True);raise
            _WRITES[0]+=1
            if (_WRITES[0]-1)%TRIM_EVERY==0:self._trim()
        except OSError:
            # A read-only or full disk only loses the cache, never the view.
            pass

    def _trim(self):
        # One flat directory of at most a few hundred entries: a single
        # listing of the cache, never of the results.
        entries=[entry for entry in self.root.iterdir() if entry.suffix=='.view']
        if len(entries)<=self.max_entries:return
        def used(entry):
            try:return entry.stat().st_mtime_ns
            except OSError:return 0
        for entry in sorted(entries,key=used)[:len(entries)-self.max_entries]:
            entry.unlink(missing_ok=True)
