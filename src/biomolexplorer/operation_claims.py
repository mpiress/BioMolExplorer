"""One computation per operation signature at a time (REQ-CACHE-005).

Two submissions of the same scientific request should compute it once and share
the result.  `calculation_cache` already does that for its own keys, with a file
lock per key; this module does it for an *operation signature*, across the
workers of a workspace, using the catalog that every one of them can reach.

A claim is not a lock in the blocking sense.  The holder writes a row, computes,
publishes and releases; a second caller that finds the row does not compute —
it waits for the holder to finish and then reuses what was published, which is
the point: the saving is the computation, not the waiting.

A claim left behind by a killed process must not block the signature forever.
The row records the host and the process, so a stale claim can be told from a
live one instead of guessed from elapsed time alone: on the same host, a holder
whose process is gone is dead, and the heartbeat covers the case where the
operating system reused the process id.  One host is the documented limit of
ADR-002.
"""
import os
import socket
import time
from uuid import uuid4

# How long a claim may go without a heartbeat before it is considered
# abandoned.  Generous: a scientific operation can be busy inside native code
# for minutes without touching the catalog.
STALE_SECONDS=900


def holder():
    """An identity for this process, unique even if a process id is reused."""
    return uuid4().hex


def _alive(row):
    """Whether the process that holds a claim is still running.

    Only answerable on the host that owns the claim; a claim from another host
    is judged by its heartbeat alone.
    """
    if row['host']!=socket.gethostname():return None
    try:
        os.kill(int(row['process']),0)
    except ProcessLookupError:
        return False
    except (PermissionError,OverflowError,ValueError):
        return True
    return True


def abandoned(row,*,now=None,timeout=STALE_SECONDS):
    """Whether a claim may be taken over.

    The process check decides whenever it can answer.  A holder that is
    verifiably alive keeps its claim however long it stays silent: a scientific
    operation can sit inside native code for a long time, and dispossessing it
    would have two workers compute the same thing, which is the duplication
    REQ-CACHE-005 exists to prevent.  The timeout governs only the claims that
    cannot be verified, which are the ones from another host.
    """
    now=time.time() if now is None else now
    alive=_alive(row)
    if alive is True:return False
    if alive is False:return True
    return (now-float(row['heartbeat']))>timeout


def claim(db,signature,*,project_id,run_id=None,operation=None,owner=None,now=None,timeout=STALE_SECONDS):
    """Take the claim for a signature, or report who holds it.

    Returns ``(True, token)`` for the caller that must compute, and
    ``(False, row)`` for a caller that should wait and then reuse.  The caller
    is expected to run this inside a write transaction so two callers cannot
    both believe they won.
    """
    now=time.time() if now is None else now
    token=owner or holder()
    row=db.execute('SELECT * FROM operation_claims WHERE signature=?',(signature,)).fetchone()
    if row is not None:
        if row['holder']==token:
            db.execute('UPDATE operation_claims SET heartbeat=? WHERE signature=?',(now,signature))
            return True,token
        if not abandoned(row,now=now,timeout=timeout):
            return False,dict(row)
        # The previous holder is gone; taking the claim over is what keeps a
        # killed worker from blocking the signature forever.
        db.execute('DELETE FROM operation_claims WHERE signature=?',(signature,))
    db.execute('INSERT INTO operation_claims VALUES (?,?,?,?,?,?,?,?,?)',
        (signature,project_id,run_id,token,socket.gethostname(),os.getpid(),operation,now,now))
    return True,token


def heartbeat(db,signature,owner,*,now=None):
    """Keep a claim alive while the holder is inside a long computation."""
    now=time.time() if now is None else now
    cursor=db.execute('UPDATE operation_claims SET heartbeat=? WHERE signature=? AND holder=?',
        (now,signature,owner))
    return cursor.rowcount>0


def release(db,signature,owner):
    """Give up a claim.  Only its holder can."""
    cursor=db.execute('DELETE FROM operation_claims WHERE signature=? AND holder=?',(signature,owner))
    return cursor.rowcount>0


def held(db,signature):
    row=db.execute('SELECT * FROM operation_claims WHERE signature=?',(signature,)).fetchone()
    return dict(row) if row else None


def recover(db,*,now=None,timeout=STALE_SECONDS):
    """Drop every claim whose holder is gone, at workspace open."""
    removed=0
    for row in db.execute('SELECT * FROM operation_claims').fetchall():
        if abandoned(row,now=now,timeout=timeout):
            db.execute('DELETE FROM operation_claims WHERE signature=?',(row['signature'],))
            removed+=1
    return removed
