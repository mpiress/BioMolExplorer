"""How many of the eighteen identities move when each closure file changes."""
import sys,json
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,sys.argv[1])
import biomolexplorer.stage_cache as cache
from biomolexplorer.stage_cache import operation_digest
from biomolexplorer.operations import OPERATIONS

root=cache.SOURCE_ROOT/'biomolexplorer'
files=sorted(p for p in root.rglob('*.py'))
ops=sorted(OPERATIONS)
real=Path.read_bytes

def digests():
    out={}
    for op in ops:
        operation_digest.cache_clear();out[op]=operation_digest(op)
    operation_digest.cache_clear()
    return out

before=digests()
rows=[]
for target in files:
    def read(path,_t=target):
        value=real(path)
        return value+b'\n# revision\n' if path==_t else value
    with patch.object(Path,'read_bytes',read):
        after=digests()
    moved=[op for op in ops if before[op]!=after[op]]
    if moved:rows.append((len(moved),str(target.relative_to(root)),moved))
rows.sort(key=lambda r:(-r[0],r[1]))
print('files in at least one closure: %d of %d .py files' % (len(rows),len(files)))
print()
for n,name,moved in rows:
    print('%2d  %s' % (n,name))
print()
print(json.dumps({name:moved for n,name,moved in rows},indent=1))
