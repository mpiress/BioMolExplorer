"""Discover the local GNINA installation, the way DOCK6's is discovered.

The engine this project means by "GNINA" is the molecular docking program at
https://github.com/gnina/gnina -- the one whose ``--score_only`` prints
CNNscore, CNNaffinity and Affinity, and whose ``--cnn_scoring`` accepts none,
rescore, refinement, metrorescore, metrorefine and all. Every flag and output
label the platform relies on was read from that source tree, in
``gninasrc/main/main.cpp`` and ``gninasrc/lib/result_info.cpp``. A different
program of the same name would answer ``--version`` and then disagree about
everything else, which is why the version and the binary's digest are recorded
with each result.

GNINA is optional. Everything here answers "is it there, and which one", and
answers `None` without complaint when it is not: no workflow may depend on the
answer being yes. The resolution order is the one `docking_tools.dock6_root`
established, so a machine configures its engines the same way twice.
"""
import os
import shutil
import sys
from pathlib import Path

EXECUTABLE = 'gnina'
ENVIRONMENT_VARIABLE = 'BIOMOL_GNINA_PATH'
# Where a locally built engine usually lands, searched only after the PATH.
CANDIDATE_DIRECTORIES = ('progs/gnina/build/bin', 'progs/gnina', 'gnina')


def gnina_executable(configured=None, worker_python=None):
    """The engine this installation would run, or None if there is none.

    `configured` is what the project recorded, which wins over everything; then
    the environment variable, then the PATH as the scientific worker sees it,
    then the usual build directories. A path that is configured but absent is
    not quietly replaced by another: the answer is None, so the caller reports
    the configuration rather than running a different binary than it was told.
    """
    if configured:
        candidate = Path(configured).expanduser()
        if candidate.is_dir():
            candidate = candidate/EXECUTABLE
        return candidate.resolve() if runnable(candidate) else None
    if os.environ.get(ENVIRONMENT_VARIABLE):
        candidate = Path(os.environ[ENVIRONMENT_VARIABLE]).expanduser()
        if candidate.is_dir():
            candidate = candidate/EXECUTABLE
        if runnable(candidate):
            return candidate.resolve()
    search_path = str(Path(worker_python or sys.executable).parent)+os.pathsep+os.environ.get('PATH', '')
    found = shutil.which(EXECUTABLE, path=search_path)
    if found:
        return Path(found).resolve()
    for relative in CANDIDATE_DIRECTORIES:
        candidate = Path.home()/relative/EXECUTABLE
        if runnable(candidate):
            return candidate.resolve()
    return None


def runnable(path):
    """A file that exists and that this user may execute."""
    path = Path(path)
    return path.is_file() and os.access(path, os.X_OK)


def gnina_source(configured=None):
    """Where the answer came from, so a report can say it.

    Its own keys, not DOCK6's: those name --dock6-path and BIOMOL_DOCK6_ROOT in
    the message itself, and a report that tells someone to set the wrong
    variable is worse than one that says nothing.
    """
    if configured:
        return 'gnina.source.configured'
    if os.environ.get(ENVIRONMENT_VARIABLE):
        return 'gnina.source.environment'
    return 'gnina.source.detected'


def gnina_version(executable):
    """The version GNINA reports, or an empty string when it will not say.

    Asked with a short timeout and never raising: an engine that cannot even
    answer `--version` is reported as unusable, not allowed to stop a check.
    """
    import re
    import subprocess
    try:
        result = subprocess.run([str(executable), '--version'], capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return ''
    text = (result.stdout or '')+' '+(result.stderr or '')
    found = re.search(r'gnina\s+v?([0-9][^\s,]*)', text, re.I) or re.search(r'\bv?(\d+\.\d+[^\s,]*)', text)
    return found[1] if found else ''
