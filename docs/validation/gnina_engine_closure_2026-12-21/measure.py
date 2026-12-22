"""Which identities move when gnina_engine.py changes, under the current rule."""
import sys,json
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import biomolexplorer.stage_cache as cache
from biomolexplorer.stage_cache import operation_digest,implementation_digest
from biomolexplorer.operations import OPERATIONS
from unittest.mock import patch

real=Path.read_bytes
target=cache.SOURCE_ROOT/'biomolexplorer/gnina_engine.py'
def read(path):
    value=real(path)
    return value+b'\n# GNINA-only revision\n' if path==target else value

before={}
for op in sorted(OPERATIONS):
    operation_digest.cache_clear();before[op]=operation_digest(op)
with patch.object(Path,'read_bytes',read):
    after={}
    for op in sorted(OPERATIONS):
        operation_digest.cache_clear();after[op]=operation_digest(op)
operation_digest.cache_clear()
moved=[op for op in before if before[op]!=after[op]]
print('operations whose identity moves when gnina_engine.py changes: %d' % len(moved))
for op in moved:print('  '+op)
print('unaffected: %d' % (len(before)-len(moved)))
