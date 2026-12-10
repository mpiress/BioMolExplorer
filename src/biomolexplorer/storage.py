"""Atomic artifact writes and directory synchronization.

This is the product's write seam: ``kernel.fileHandling`` publishes through it,
and so did the write that rewrote a producer's index in #85.  Every function
here that publishes bytes asks :mod:`biomolexplorer.artifact_barrier` first,
which refuses an overwrite inside a folder the running operation does not own
(#89).  Unarmed -- the UI process, the owner's curation, the maintenance -- the
question costs one attribute read and changes nothing.
"""
import os
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

from .artifact_barrier import guard


def write_dataframe(frame, path):
    path = Path(path)
    guard(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(dir=path.parent, suffix='.tmp', mode='w', encoding='utf-8', delete=False) as stream:
            temporary = Path(stream.name)
            frame.to_csv(stream, index=False)
            stream.flush()
            os.fsync(stream.fileno())
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def sync_directory(path):
    path = Path(path)
    if not path.is_dir():
        return
    descriptor = os.open(path, os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def write_json(value, path):
    path = Path(path)
    guard(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(dir=path.parent, suffix='.tmp', mode='w', encoding='utf-8', delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(value, stream, allow_nan=False)
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def write_dataframe_chunks(frames, path):
    """Publish a sequence of frames only after every chunk has succeeded."""
    path = Path(path)
    guard(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(dir=path.parent, suffix='.tmp', mode='w', encoding='utf-8', delete=False) as stream:
            temporary = Path(stream.name)
            first = True
            for frame in frames:
                frame.to_csv(stream, header=first, index=False)
                first = False
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def write_text(value, path):
    """Publish a downloaded textual artifact after the write completes."""
    path = Path(path)
    guard(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(dir=path.parent, suffix='.tmp', mode='w', encoding='utf-8', delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(value)
            stream.flush()
            os.fsync(stream.fileno())
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def copy_out(source, destination, *, follow_symlinks=True):
    """Copy content out of managed storage as a file its owner can write.

    ``shutil.copy2`` carries the source's mode, and an adopted result is a hard
    link to a 0444 object (ADR-013), as is a shared materialization of an
    input.  A working copy that comes out read-only is a bug that has already
    cost once: in #40 a published DOCK6 grid reached the engine as
    ``-r--r--r--`` and the engine could not write beside it.  The destination
    is a working file, so it gets the write permission of its owner; the rest
    of the source's mode is kept, which leaves an isolated 0600 copy at 0600.

    It is also the ``copy_function`` to give ``shutil.copytree``, which copies
    with ``copy2`` by default and would carry the same mode into every file of
    the tree.
    """
    import shutil
    # ``copy2`` accepts a folder and keeps the source's name inside it.
    written = Path(destination)
    guard(written / Path(source).name if written.is_dir() else written, action='sobrescrever com uma cópia')
    target = shutil.copy2(source, destination, follow_symlinks=follow_symlinks)
    os.chmod(target, (os.stat(target).st_mode & 0o7777) | 0o200)
    return target
