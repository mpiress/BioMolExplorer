import sys,json
sys.path.insert(0,sys.argv[1])
from biomolexplorer.stage_cache import operation_digest,implementation_digest
from biomolexplorer.operations import OPERATIONS
out={'implementation':implementation_digest()}
for op in sorted(OPERATIONS):
    operation_digest.cache_clear();out[op]=operation_digest(op)
print(json.dumps(out,indent=1))
