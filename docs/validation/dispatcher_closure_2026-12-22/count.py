"""Package files each operation's identity is actually made of, by recording the reads."""
import json,sys
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,sys.argv[1])
import biomolexplorer.stage_cache as cache
from biomolexplorer.stage_cache import operation_digest
from biomolexplorer.operations import OPERATIONS
root=cache.SOURCE_ROOT/'biomolexplorer'
real=Path.read_bytes
out={}
for op in sorted(OPERATIONS):
    seen=set()
    def read(path):
        try:
            if Path(path).resolve().is_relative_to(root.resolve()) and str(path).endswith('.py'):seen.add(str(Path(path).relative_to(root)))
        except (ValueError,OSError):pass
        return real(path)
    operation_digest.cache_clear()
    with patch.object(Path,'read_bytes',read):operation_digest(op)
    operation_digest.cache_clear()
    out[op]=len(seen)
print(json.dumps(out,indent=1))
