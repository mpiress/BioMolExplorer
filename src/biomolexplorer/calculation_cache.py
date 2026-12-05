"""Project-scoped relational index of verified scientific checkpoints.

Objects are content addressed, shared across experiments and never hard-linked
to mutable output files. Publication is transactional and occurs after validation.
"""
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import sqlite3

from .stage_cache import file_digest


def identity(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def copy_artifact(source, destination):
    """Use copy-on-write where supported, otherwise an independent copy.

    The implementation lives in ``content_store``, which is the single place
    that writes immutable scientific bytes.  The name is kept because the
    scientific wrappers materialize their own outputs through it.
    """
    from .content_store import clone_or_copy
    clone_or_copy(source, destination)


class CalculationCache:
    def __init__(self, namespace, destination, *, root=None):
        preparation = os.environ.get('BIOMOL_PREPARATION_CACHE')
        self.root = Path(root) if root is not None else Path(preparation).parent / 'calculations' if preparation else Path(destination) / '.calculation-cache'
        self.root.mkdir(parents=True, exist_ok=True)
        self.namespace = namespace
        self.reuse = os.environ.get('BIOMOL_REUSE_PREPARATIONS', '1') != '0'
        self.database = self.root / 'index.sqlite3'
        # Every unit a caller restores and, on a miss, remembers is recorded in
        # the job's checkpoint ledger.  A caller that records its own units
        # (with ADR-004 components of its own) turns this off.
        self.ledger = True
        self._pending = {}
        self._reused = set()
        self._described = {}
        with self.connect() as db:
            db.executescript('''
                CREATE TABLE IF NOT EXISTS experiments (
                    namespace TEXT NOT NULL, key TEXT NOT NULL, metadata TEXT NOT NULL,
                    PRIMARY KEY(namespace,key));
                CREATE TABLE IF NOT EXISTS objects (
                    sha256 TEXT PRIMARY KEY, size INTEGER NOT NULL);
                CREATE TABLE IF NOT EXISTS artifacts (
                    namespace TEXT NOT NULL, experiment_key TEXT NOT NULL,
                    role TEXT NOT NULL, sha256 TEXT NOT NULL REFERENCES objects(sha256),
                    PRIMARY KEY(namespace,experiment_key,role),
                    FOREIGN KEY(namespace,experiment_key) REFERENCES experiments(namespace,key));
                CREATE INDEX IF NOT EXISTS artifacts_object ON artifacts(sha256);
                CREATE TABLE IF NOT EXISTS subjects (
                    namespace TEXT NOT NULL, experiment_key TEXT NOT NULL,
                    role TEXT NOT NULL, identifier TEXT NOT NULL, input_sha256 TEXT,
                    PRIMARY KEY(namespace,experiment_key,role),
                    FOREIGN KEY(namespace,experiment_key) REFERENCES experiments(namespace,key));
                CREATE INDEX IF NOT EXISTS subjects_identifier ON subjects(role,identifier);
                CREATE INDEX IF NOT EXISTS subjects_content ON subjects(input_sha256);
                CREATE TABLE IF NOT EXISTS content_checks (
                    path TEXT PRIMARY KEY, stamp TEXT NOT NULL, sha256 TEXT NOT NULL);
            ''')

    @staticmethod
    def _stamp(path):
        stat = Path(path).stat()
        return json.dumps((stat.st_dev, stat.st_ino, stat.st_size,
                           stat.st_mtime_ns, stat.st_ctime_ns))

    def _fingerprint(self, path, db):
        """Reuse verified bytes only while the complete filesystem stamp matches."""
        path = Path(path).absolute()
        stamp = self._stamp(path)
        row = db.execute('SELECT stamp,sha256 FROM content_checks WHERE path=?',
                         (str(path),)).fetchone()
        if row and row[0] == stamp:
            return row[1]
        digest = file_digest(path)
        if self._stamp(path) != stamp:
            raise ValueError('Cache artifact changed during verification: '+str(path))
        db.execute('INSERT OR REPLACE INTO content_checks VALUES (?,?,?)',
                   (str(path), stamp, digest))
        return digest

    @contextmanager
    def connect(self):
        db = sqlite3.connect(self.database, timeout=60)
        db.execute('PRAGMA foreign_keys=ON')
        try:
            with db:
                yield db
        finally:
            db.close()

    @contextmanager
    def locked(self, key):
        import fcntl
        # Independent scientific layers acquire nested locks (structure ->
        # charges/topology). Sharing stripes across namespaces can deadlock
        # even within one worker when two keys land on the same inode.
        locks = self.root / 'locks' / identity(self.namespace)[:16]
        locks.mkdir(parents=True,exist_ok=True)
        stripe=str(int(identity([self.namespace,key])[:2],16) % 64)+'.lock'
        with (locks / stripe).open('a') as stream:
            fcntl.flock(stream, fcntl.LOCK_EX)
            yield

    @property
    def store(self):
        """The one content-addressed store, rooted where this cache already is."""
        from .content_store import ContentStore
        return ContentStore(self.root)

    def object_path(self, digest):
        return self.store.object_path(digest)

    def metadata(self, key):
        if not self.reuse:
            return None
        with self.connect() as db:
            row = db.execute('SELECT metadata FROM experiments WHERE namespace=? AND key=?',
                             (self.namespace, key)).fetchone()
        try:
            metadata=json.loads(row[0]) if row else None
            return metadata if isinstance(metadata,dict) else None
        except (TypeError,ValueError):return None

    def restore(self, key, targets, validate=None):
        import time
        restored = self._restore(key, targets, validate)
        if not self.ledger:
            return restored
        if restored is not None:
            self._pending.pop(key, None)
            if key not in self._reused:
                self._reused.add(key)
                from .checkpoint_ledger import record
                record(self.namespace, key, 'reused', subject=_subject(restored))
        else:
            # The last miss before the computation starts its clock; a
            # pre-check miss followed by a locked one is one unit.
            existed = self._pending.get(key, (None, None))[1]
            if existed is None:
                existed = self.reuse and self._exists(key)
            self._pending[key] = (time.monotonic(), existed)
        return restored

    def describe(self, key, components, subject=None):
        """Keep the ADR-004 reading of the request behind ``key``.

        A caller that knows its request by component declares it here before
        it restores.  The entry this index writes for the key then carries the
        components and the subject they are of, so a later miss of the same
        subject is explained by the component that changed instead of by a
        bare "no candidate".  Declaring is not restoring: it starts no clock
        and records nothing.
        """
        self._described[key] = (components, subject)

    def _exists(self, key):
        with self.connect() as db:
            return db.execute('SELECT 1 FROM experiments WHERE namespace=? AND key=?',
                              (self.namespace, key)).fetchone() is not None

    def _restore(self, key, targets, validate=None):
        if not self.reuse:
            return None
        with self.connect() as db:
            db.execute('BEGIN')
            record = db.execute('SELECT metadata FROM experiments WHERE namespace=? AND key=?',
                                (self.namespace, key)).fetchone()
            rows = db.execute('SELECT role,sha256 FROM artifacts WHERE namespace=? AND experiment_key=?',
                              (self.namespace, key)).fetchall()
        if not record or set(targets) != {row[0] for row in rows}:
            return None
        try:
            metadata=json.loads(record[0])
            if not isinstance(metadata,dict):return None
            # Validate every object before materializing any output.
            with self.connect() as db:
                verified = []
                for role, digest in rows:
                    source = self.object_path(digest)
                    if self._fingerprint(source, db) != digest:
                        return None
                    stamp = self._stamp(source)
                    if validate:
                        validate(role, source)
                        if self._stamp(source) != stamp:
                            return None
                    verified.append((role, digest, source, stamp))
                for role, digest, source, stamp in verified:
                    target = Path(targets[role])
                    if self._stamp(source) != stamp:
                        return None
                    if target.is_file() and self._fingerprint(target, db) == digest:
                        continue
                    # The checkpoint belongs to the job that receives it: an
                    # isolated copy, so nothing the engine does to its inputs
                    # can reach the stored object.  The source was verified
                    # above, so the store does not hash it a second time.
                    self.store.materialize(digest, target, 'isolated', verify=False)
                    # Register the materialized bytes, not an assumed copy result.
                    if self._fingerprint(target, db) != digest:
                        return None
            from .diagnostics import event,get_logger
            event(get_logger('scientific_tools'),'calculation.reused','Checkpoint científico validado e reutilizado.',
                  tool=self.namespace,configuration=key,
                  compound_identifier=metadata.get('compound_identifier') or metadata.get('compound'))
            return metadata
        except (OSError, ValueError, KeyError):
            return None

    def remember(self, key, files, metadata=None, validate=None):
        from .diagnostics import current_context
        metadata=dict(metadata or {})
        metadata.setdefault('origin',current_context())
        described=self._described.pop(key,None)
        if described is not None:
            components,subject=described
            if isinstance(components,dict):metadata.setdefault('components',components)
            if subject not in (None,''):metadata.setdefault('subject',str(subject))
        entries = []
        for role, source in files.items():
            source = Path(source)
            if not source.is_file() or not source.stat().st_size:
                raise ValueError('Cache output is absent or empty: ' + str(source))
            if validate:
                validate(role, source)
            with self.connect() as db:
                digest = self._fingerprint(source, db)
                # The store publishes atomically and verifies the bytes it
                # wrote; the stamp cache of this index decides whether an
                # object already present may be trusted without rehashing it.
                self.store.put(source, digest=digest,
                               fingerprint=lambda path: self._fingerprint(path, db))
            entries.append((role, digest, source.stat().st_size))
        with self.connect() as db:
            db.execute('INSERT OR REPLACE INTO experiments VALUES (?,?,?)',
                       (self.namespace, key, json.dumps(metadata, allow_nan=False)))
            db.execute('DELETE FROM artifacts WHERE namespace=? AND experiment_key=?', (self.namespace, key))
            db.execute('DELETE FROM subjects WHERE namespace=? AND experiment_key=?', (self.namespace, key))
            compound=metadata.get('compound_identifier') or metadata.get('compound')
            recipe=metadata.get('recipe',{})
            record=metadata.get('record')
            subjects={}
            if compound:subjects['ligand']=(str(compound),recipe.get('ligand'))
            if metadata.get('receptor_identifier'):
                subjects['receptor']=(str(metadata['receptor_identifier']),recipe.get('receptor'))
            if record:
                subjects['receptor']=(str(record[0])+'_'+str(record[3]),recipe.get('receptor'))
                subjects['reference']=('|'.join(map(str,record[:4])),None)
            for role in ('receptor','ligand'):
                if role in recipe and role not in subjects:
                    subjects[role]=(str(recipe[role]),str(recipe[role]))
            if metadata.get('subject'):subjects['subject']=(str(metadata['subject']),None)
            unit=_unit(metadata)
            if unit:subjects['unit']=(unit,None)
            for role,(identifier,digest) in subjects.items():
                db.execute('INSERT INTO subjects VALUES (?,?,?,?,?)',(self.namespace,key,role,identifier,digest))
            for role, digest, size in entries:
                db.execute('INSERT OR IGNORE INTO objects VALUES (?,?)', (digest, size))
                db.execute('INSERT INTO artifacts VALUES (?,?,?,?)', (self.namespace, key, role, digest))
        pending=self._pending.pop(key,None) if self.ledger else None
        if pending is not None:
            import time
            from .checkpoint_ledger import record
            reason,changes=self._why(key,metadata,existed=pending[1])
            record(self.namespace,key,'recomputed',reason=reason,seconds=time.monotonic()-pending[0],
                   difference=changes,subject=_subject(metadata))

    def _why(self,key,metadata,*,existed):
        """Why ``key`` was computed, once its metadata is known.

        Another entry of the same unit (compound, receptor, step, pair) under
        another key is a changed signature; the recipes, or the ADR-004
        components, say how when both entries recorded them.  Entries written
        before units were recorded are never matched, so they explain nothing
        rather than something wrong.
        """
        if not self.reuse:return 'reuse_disabled',None
        if existed:return 'content_changed',None
        unit=_unit(metadata)
        if not unit:return 'no_candidate',None
        with self.connect() as db:
            row=db.execute('''SELECT e.metadata FROM subjects s JOIN experiments e
                ON e.namespace=s.namespace AND e.key=s.experiment_key
                WHERE s.namespace=? AND s.role='unit' AND s.identifier=? AND s.experiment_key<>? LIMIT 1''',
                (self.namespace,unit,key)).fetchone()
        if row is None:return 'no_candidate',None
        try:
            other=json.loads(row[0])
        except (TypeError,ValueError):
            return 'signature_changed',None
        return 'signature_changed',_recipe_difference(other,metadata)

    def explain(self, key, components, subject, *, detail=True):
        """Why ``key`` has no usable entry, in the terms of ADR-004.

        Returns ``(reason, difference)``.  An entry under the key itself that
        could not be used is ``content_changed``.  Another entry for the same
        subject (a molecule, a compound, a pair) recorded with its components
        is ``signature_changed``, with the components that differ when
        ``detail`` is set.  Anything else is ``no_candidate``: an entry of an
        earlier release has no components, and a difference is never guessed.
        """
        from .cache_signature import difference
        with self.connect() as db:
            if db.execute('SELECT 1 FROM experiments WHERE namespace=? AND key=?',(self.namespace,key)).fetchone():
                return 'content_changed',None
            row=db.execute('''SELECT e.metadata FROM subjects s JOIN experiments e
                ON e.namespace=s.namespace AND e.key=s.experiment_key
                WHERE s.namespace=? AND s.role='subject' AND s.identifier=? AND s.experiment_key<>? LIMIT 1''',
                (self.namespace,str(subject),key)).fetchone()
        if row is None:return 'no_candidate',None
        try:
            other=json.loads(row[0]).get('components')
        except (TypeError,ValueError,AttributeError):
            other=None
        if not isinstance(other,dict):return 'no_candidate',None
        return 'signature_changed',(difference(other,components) if detail else None)


def _unit(metadata):
    """What a checkpoint is a computation of, apart from how: its identity.

    Built from the fields callers already record (compound, receptor, step,
    pair, component, subject); ``None`` when there are none.
    """
    if not isinstance(metadata,dict):return None
    record=metadata.get('record')
    unit=dict(compound=metadata.get('compound_identifier') or metadata.get('compound'),
              receptor=metadata.get('receptor_identifier'),step=metadata.get('step'),
              component=metadata.get('component'),kind=metadata.get('kind'),subject=metadata.get('subject'),
              pair='|'.join(map(str,record[:4])) if isinstance(record,(list,tuple)) else None)
    unit={name:str(value) for name,value in unit.items() if value not in (None,'')}
    return json.dumps(unit,sort_keys=True) if unit else None


def _subject(metadata):
    if not isinstance(metadata,dict):return None
    record=metadata.get('record')
    return (metadata.get('compound_identifier') or metadata.get('compound') or metadata.get('subject')
            or ('|'.join(map(str,record[:4])) if isinstance(record,(list,tuple)) else None)
            or metadata.get('component') or metadata.get('kind'))


def _recipe_difference(available,requested):
    """The fields that differ between two entries' components or recipes."""
    from .cache_signature import difference
    if isinstance(available.get('components'),dict) and isinstance(requested.get('components'),dict):
        return difference(available['components'],requested['components'])
    first,second=available.get('recipe'),requested.get('recipe')
    if not (isinstance(first,dict) and isinstance(second,dict)):return None
    return [{'component':'recipe','field':name,'available':first.get(name),'requested':second.get(name)}
            for name in sorted(set(first)|set(second)) if first.get(name)!=second.get(name)]
