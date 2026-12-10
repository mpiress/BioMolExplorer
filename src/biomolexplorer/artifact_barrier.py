"""A finished result's folder is read-only to whoever only reads from it.

``Pipeline._materialize_inputs`` hands a consumer its input in one of three
ways: a copy (``redocking`` and ``prepare_structures`` work on a snapshot,
because the legacy routine filters and deletes files in its input directory),
a materialization under ``.input-cache``, or -- when the input is a single
table identical to the producer's artifact -- the producer's own artifact
folder, by reference.  That last one carried the comment ``A read-only handoff
references the original artifact`` and nothing made it read-only.  It is the
handoff of ``admet``, ``fingerprints``, ``similarity``, ``graphs``,
``retrieve_pubchem`` and ``expand_similar_compounds`` whenever a block reads
one file, which is the common shape of a linear pipeline (#89).

What the platform lost to that in #85: ``perform_redocking`` wrote
``pdb_codes.csv`` into the folder of whoever retrieved the structures, reduced
to the pairs that survived preparation, and nobody re-recorded the producer.
``manifest_matches`` then refused the producer for good, and 57 units of the
reference workspace stopped being reusable.  That one writer is fixed; this is
the class.

**Why not the file system.**  Making the recorded files read-only does not
stop this.  The product publishes through a temporary file in the same folder
and ``os.replace``, which needs write permission on the *directory* and knows
nothing about the mode of the file it replaces: the ``pdb_codes.csv`` of #85
was ``0444`` and was rewritten anyway, coming out with the temporary's mode.
Making the *folder* read-only would refuse the write and break the pipeline,
because a consumer legitimately **creates** files inside the folder it reads
the complexes from (``Prepared/``).  The line that matters is between creating
and overwriting, and that is a distinction the file system cannot make.

**The rule.**  Inside a folder the running operation does not own, a file that
was already there must not be overwritten or removed; a new file may be
created, and anything under the operation's own output is unrestricted.

**Two lines, because one is not enough.**  The barrier refuses what passes
through the product's own write seam (:mod:`biomolexplorer.storage`, which is
where ``kernel.fileHandling`` publishes, and so where the write of #85 went).
A write that reaches the bytes by another route -- a raw ``open``, an external
engine, ``shutil`` -- cannot be refused there, so the barrier also takes a
census of the folders it watches when it is armed and compares it when the
operation returns: the stage then fails naming the file, before the result is
recorded in the catalog, instead of leaving a divergence for a later audit to
find.

**Whom it does not touch.**  It is armed only while a scientific operation
executes, in the worker process (:mod:`biomolexplorer.worker`).  The owner's
own paths are never armed and must never be: the ligand curation
(``result_files.set_pdb_ligands``) rewrites ``pdb_codes.csv`` deliberately and
re-records the manifest in the same transaction, the maintenance of #85
(``artifact_repair``) restores bytes against a proof, and the publication
renames of ``artifact_naming`` run on the UI side.  None of them is a
consumer.
"""
import os
from contextlib import contextmanager
from pathlib import Path

# Folder names that appear *inside* an artifact folder and never hold recorded
# bytes -- the same names ``stage_cache.path_manifest`` leaves out of a
# manifest.  A write there changes nothing a result recorded.
EXEMPT = frozenset({'.calculation-cache', '.curation', '.quality-inputs', '.history', '.exports',
                    '__pycache__', 'cache', 'logs'})
# A watched folder larger than this is censused no further: the limit is
# reported, so a run never silently loses the second line.
CENSUS_LIMIT = 50000
# How many files a refusal names before it counts the rest.
NAMED = 5


class ProtectedArtifact(PermissionError):
    """A consumer changed, or tried to change, bytes of a finished result."""


def _resolved(path):
    try:
        return Path(path).resolve()
    except (OSError, TypeError, ValueError):
        return None


class Barrier:
    """One armed barrier: what the operation owns, and what it may not change."""

    def __init__(self, owned, *, operation=None):
        self.operation = operation
        self.owned = [root for root in (_resolved(root) for root in owned) if root is not None]
        self.watched = []
        # Files the operation created itself: it may write them again.
        self.created = set()
        self.census = {}
        self.over_limit = []

    def owns(self, path):
        return any(path == root or root in path.parents for root in self.owned)

    def exempt(self, path):
        return bool(EXEMPT & set(path.parts))

    def guard(self, path, *, action='sobrescrever'):
        """Called before a write; raises when the bytes are not this run's."""
        resolved = _resolved(path)
        if resolved is None or self.owns(resolved) or self.exempt(resolved):
            return
        if resolved in self.created or not resolved.exists():
            # Creating a file beside what it reads is how the pipeline works.
            self.created.add(resolved)
            return
        raise ProtectedArtifact(
            f'A operação {self.operation or "em execução"} tentou {action} um arquivo de um resultado '
            f'concluído, que ela não produziu: {resolved}. Escreva no próprio resultado '
            f'({self.owned[0] if self.owned else "a saída da operação"}).')

    def watch(self, roots):
        """Take the census of the folders handed to the operation, by ``stat``.

        No bytes are read: the point is to notice a change cheaply, and a
        change of size or modification time is what a rewrite leaves behind.
        """
        for root in roots:
            resolved = _resolved(root)
            if resolved is None or not resolved.is_dir() or self.owns(resolved) or self.exempt(resolved):
                continue
            if any(resolved == seen or seen in resolved.parents for seen in self.watched):
                continue
            self.watched.append(resolved)
            counted = 0
            for folder, subfolders, names in os.walk(resolved):
                subfolders[:] = [name for name in subfolders
                                 if name not in EXEMPT and not self._sweeping(Path(folder) / name)]
                if counted >= CENSUS_LIMIT:
                    self.over_limit.append(str(resolved))
                    break
                for name in names:
                    path = Path(folder) / name
                    # The operation's own job folder lives under a watched root
                    # whenever the owner hands over a whole folder: its log, its
                    # progress file and its ledger grow while it runs.
                    if self.owns(path):
                        continue
                    try:
                        stat = path.stat()
                    except OSError:
                        continue
                    self.census[path] = (stat.st_size, stat.st_mtime_ns)
                    counted += 1
        return self

    def _sweeping(self, folder):
        """Whether a folder is the job tree of a root given whole.

        A watched root is normally one producer's artifact folder, and nobody
        writes there: a finished result is finished.  But the owner may hand
        over a whole folder -- ``base_input_path`` can be the workspace root --
        and then the census would sweep in the *jobs* tree: this operation's own
        files, and the artifacts another job is writing right now, which from
        here are indistinguishable from bytes a finished result recorded.
        Pruning that tree keeps the census about results nobody is producing.
        The refusal at the write seam is not pruned and still covers them.
        """
        return folder.name == 'jobs' and any(folder == root or folder in root.parents
                                             for root in self.owned)

    def differences(self):
        """Every censused file that is gone or no longer the bytes it was."""
        found = []
        for path, recorded in sorted(self.census.items()):
            try:
                stat = path.stat()
            except OSError:
                found.append({'path': str(path), 'state': 'removido'})
                continue
            if (stat.st_size, stat.st_mtime_ns) != recorded:
                found.append({'path': str(path), 'state': 'alterado',
                              'was': recorded[0], 'now': stat.st_size})
        return found

    def verify(self):
        """Raise when the operation changed a folder it only reads from."""
        found = self.differences()
        if not found:
            return []
        named = ', '.join(item['path'] for item in found[:NAMED])
        rest = f' e outros {len(found) - NAMED}' if len(found) > NAMED else ''
        raise ProtectedArtifact(
            f'A operação {self.operation or "em execução"} alterou arquivos de um resultado concluído, '
            f'fora do ponto de escrita do produto: {named}{rest}. O resultado não foi gravado.')


_installed = None


def current():
    return _installed


def arm(owned, *, watch=(), operation=None):
    global _installed
    if _installed is not None:
        raise RuntimeError('A barreira de escrita já está armada.')
    _installed = Barrier(owned, operation=operation).watch(watch)
    return _installed


def disarm():
    global _installed
    barrier, _installed = _installed, None
    return barrier


@contextmanager
def protecting(owned, *, watch=(), operation=None):
    barrier = arm(owned, watch=watch, operation=operation)
    try:
        yield barrier
    finally:
        disarm()


def guard(path, *, action='sobrescrever'):
    """The product's write seam asks this before publishing; a no-op unarmed."""
    barrier = _installed
    if barrier is not None:
        barrier.guard(path, action=action)
