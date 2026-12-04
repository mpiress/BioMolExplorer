"""Recover file moves after process termination at either side of a DB commit."""
import json
import os
from pathlib import Path
import shutil
import sqlite3
from tempfile import NamedTemporaryFile
from uuid import uuid4


def sync(path):
    if os.name!='posix':return
    fd=os.open(path,os.O_DIRECTORY)
    try:os.fsync(fd)
    finally:os.close(fd)


def _movable(root,source,destination,scope):
    """Whether a journal may move ``source`` to ``destination``.

    Result cleanup never touches the history.  A lifecycle cleanup (ADR-010)
    removes history leftovers too, but never the journals themselves nor a
    staging folder of another cleanup.
    """
    history=root/'.history'
    if not source.is_relative_to(root) or source==root or not destination.is_relative_to(history) or destination==history:
        return False
    if not source.is_relative_to(history):return True
    if scope!='lifecycle':return False
    return not (source==history or source.is_relative_to(history/'.result-transactions')
                or source.is_relative_to(destination.parent) or destination.is_relative_to(source))


class ResultTransaction:
    def __init__(self,store,db,pid,*,scope='results'):
        self.store,self.pid,self.scope=store,pid,scope
        self.root=store.project_dir(pid,db).resolve();self.id=uuid4().hex;self.moves=[]
        self.planned=set();self.objects=[]
        self.journal=self.root/'.history/.result-transactions'/(self.id+'.json')
        db.execute('INSERT INTO result_file_transactions VALUES (?,?)',(self.id,pid))

    def record_objects(self,digests):
        """Name the content this transaction publishes, before it is written.

        The bytes reach the store before any row references them, so an
        interruption can leave content nothing points at.  The journal says
        which content this transaction introduced, so the recovery can tell it
        apart from content that was already under management.
        """
        for digest in digests:
            if digest not in self.objects:self.objects.append(digest)
        self._write()

    def prepare(self,moves):
        for source,destination in moves:
            source,destination=Path(source).resolve(),Path(destination).resolve()
            if not _movable(self.root,source,destination,self.scope):
                raise ValueError('Arquivo fora do projeto.')
            pair=(str(source),str(destination))
            if pair not in self.planned:self.moves.append(pair);self.planned.add(pair)
        self._write()

    def _write(self):
        self.journal.parent.mkdir(parents=True,exist_ok=True)
        with NamedTemporaryFile(dir=self.journal.parent,mode='w',encoding='utf-8',delete=False) as stream:
            temp=Path(stream.name)
            json.dump(dict(id=self.id,project_id=self.pid,moves=self.moves,objects=self.objects,scope=self.scope),stream)
            stream.flush();os.fsync(stream.fileno())
        temp.replace(self.journal);sync(self.journal.parent);sync(self.journal.parent.parent);sync(self.root)

    def move(self,source,destination):
        source,destination=Path(source).resolve(),Path(destination).resolve()
        if (str(source),str(destination)) not in self.planned:self.prepare([(source,destination)])
        source.replace(destination)

    def flush(self):
        for parent in {Path(path).parent for pair in self.moves for path in pair}:
            if parent.is_dir():sync(parent)

    def finish(self):
        # Retain the journal if filesystem cleanup needs another attempt.
        if any(Path(saved).exists() for _,saved in self.moves):return
        try:
            self.journal.unlink(missing_ok=True)
            if self.journal.parent.is_dir():sync(self.journal.parent)
            with self.store.connect() as db:db.execute('DELETE FROM result_file_transactions WHERE id=?',(self.id,))
        except (OSError,sqlite3.Error):
            from .diagnostics import get_logger
            get_logger('backend').exception('Result cleanup journal retained for recovery')


def discard_unreferenced(db,store,pid,digests):
    """Remove content an interrupted publication left that nothing references.

    Conservative by design: bytes that a logical artifact still claims, or that
    a registered content object points at, are kept.  Recovery never deletes
    scientific content in order to make the catalog consistent; it only drops
    bytes no row refers to.
    """
    if not digests:return 0
    from .artifact_manager import STORE_FOLDER
    from .content_store import ContentStore
    content=ContentStore(store.project_dir(pid,db).resolve().joinpath(*STORE_FOLDER))
    removed=0
    for digest in digests:
        if not isinstance(digest,str) or len(digest)!=64 or not digest.isalnum():continue
        if db.execute('''SELECT 1 FROM artifact_instances WHERE project_id=? AND content_sha256=?
            LIMIT 1''',(pid,digest)).fetchone():continue
        if db.execute('''SELECT 1 FROM content_objects WHERE sha256=? AND storage_ref IS NOT NULL
            LIMIT 1''',(digest,)).fetchone():continue
        if content.discard(digest):removed+=1
    return removed


def recover(store):
    """The write lock distinguishes a crashed transaction from a live writer."""
    with store.connect() as db:
        db.execute('BEGIN IMMEDIATE')
        for row in db.execute('SELECT id FROM projects WHERE deleted=0').fetchall():
            pid=row[0];root=store.project_dir(pid,db).resolve();folder=root/'.history/.result-transactions'
            for journal in folder.glob('*.json') if folder.is_dir() else []:
                value=json.loads(journal.read_text())
                if value.get('id')!=journal.stem or value.get('project_id')!=pid:continue
                committed=db.execute('SELECT 1 FROM result_file_transactions WHERE id=? AND project_id=?',(journal.stem,pid)).fetchone()
                moves=[]
                for original,saved in value.get('moves',[]):
                    original,saved=Path(original).resolve(),Path(saved).resolve()
                    if not _movable(root,original,saved,value.get('scope','results')):
                        raise ValueError('Arquivo fora do projeto.')
                    moves.append((original,saved))
                for original,saved in reversed(moves):
                    if not saved.exists():continue
                    if committed:
                        if saved.is_dir():shutil.rmtree(saved)
                        else:saved.unlink()
                    else:
                        if original.exists():raise ValueError('Conflito ao recuperar arquivos de resultados.')
                        original.parent.mkdir(parents=True,exist_ok=True);saved.replace(original);sync(original.parent)
                # Content reaches the store before any row references it, so an
                # uncommitted publication can only have left bytes nothing
                # points at.
                if not committed:discard_unreferenced(db,store,pid,value.get('objects',[]))
                # project.json is a portable mirror; SQLite remains authoritative
                # if termination interrupted its publication around the commit.
                from .project_state import mirror
                mirror(store,db,pid)
                journal.unlink();sync(folder)
                db.execute('DELETE FROM result_file_transactions WHERE id=?',(journal.stem,))
            # A committed metadata-only cleanup has no file journal.
            pending={p.stem for p in folder.glob('*.json')} if folder.is_dir() else set()
            for marker in db.execute('SELECT id FROM result_file_transactions WHERE project_id=?',(pid,)).fetchall():
                if marker[0] not in pending:db.execute('DELETE FROM result_file_transactions WHERE id=?',(marker[0],))
