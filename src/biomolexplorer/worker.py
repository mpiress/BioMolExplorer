"""Child process entry point; JSON is the boundary to scientific adapters."""
import json
import os
import sys
import time
from pathlib import Path
from .artifact_barrier import protecting
from .operations import execute_operation
from .diagnostics import configure_logging, diagnose_exception, event, write_summary
from .progress import report_progress

# Path parameters that name a folder the operation reads from.  ``dock6_app_path``
# is left out on purpose: it is the DOCK6 installation, not a result.
INPUT_FIELDS = ('base_input_path', 'base_selected_mols', 'base_vina_path', 'base_dock6_path', 'base_gnina_path',
                'similarity_path', 'fingerprints_path')


def barrier_scope(request):
    """What this operation owns, and which folders it may only read.

    The job folder is owned whole -- the artifacts, the progress file, the
    checkpoint ledger, the logs and the matplotlib cache all live there -- and
    so are the caches the supervisor points at through the environment.  Every
    other folder named in the parameters belongs to whoever produced it (#89).
    """
    output = Path(request['output_path'])
    owned = [output, output.parent]
    owned += [value for value in (os.environ.get(name) for name in
              ('BIOMOL_CACHE_DIR', 'BIOMOL_PREPARATION_CACHE', 'BIOMOL_LOG_DIR', 'MPLCONFIGDIR')) if value]
    parameters = request.get('parameters') or {}
    watch = [parameters[field] for field in INPUT_FIELDS if parameters.get(field)]
    return owned, watch


def main():
    logger=configure_logging('backend', console=True)
    started = time.monotonic()
    request_path, result_path = map(Path, sys.argv[1:])
    try:
        request = json.loads(request_path.read_text())
        event(logger, 'worker.started', f'Worker iniciado; python={sys.executable}', operation=request['operation'])
        write_summary('running', operation=request['operation'])
        report_progress('worker.starting')
        owned, watch = barrier_scope(request)
        with protecting(owned, watch=watch, operation=request['operation']) as barrier:
            result = execute_operation(**request).to_dict()
            # Before the result is written, and so before the catalog can
            # record it: a write that did not pass the product's seam is named
            # here instead of becoming a divergence for a later audit (#89).
            barrier.verify()
        report_progress('worker.done')
        exit_code = 0
        duration = round((time.monotonic()-started)*1000)
        event(logger, 'worker.succeeded', 'Scientific worker completed', duration_ms=duration, artifacts=len(result.get('artifacts', [])))
        write_summary('succeeded', duration_ms=duration, artifacts=len(result.get('artifacts', [])))
    except Exception as exc:
        diagnosis = diagnose_exception(exc)
        duration = round((time.monotonic()-started)*1000)
        logger.exception('Scientific worker failed: %s', exc, extra={'event': 'worker.failed', 'duration_ms': duration, **diagnosis})
        write_summary('failed', error=exc, duration_ms=duration)
        result = {'error': f'{type(exc).__name__}: {exc}', 'diagnostic': diagnosis}
        exit_code = 1
    temporary = result_path.with_suffix('.tmp')
    temporary.write_text(json.dumps(result, allow_nan=False))
    temporary.replace(result_path)
    return exit_code


if __name__ == '__main__':
    sys.exit(main())
