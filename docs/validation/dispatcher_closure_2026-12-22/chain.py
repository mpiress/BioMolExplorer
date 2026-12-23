"""Shortest import chain from an operation's closure seeds to a target module."""
import ast,sys
from collections import deque
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from biomolexplorer.stage_cache import SOURCE_ROOT,KIND_MODULES,DISPATCH_READERS,kind_readers
from biomolexplorer.operations import OPERATIONS
INFRA={'workspace','pipeline','jobs','stage_cache','result_sync','clear_results','preparation_resources',
 'project_state','project_folders','project_archive','project_merge','config','contracts','catalog','operations',
 'bindings','paths','diagnostics','logging','progress','storage','artifacts','artifact_choices','artifact_naming',
 'result_origins','result_files'}
MD={'biomolexplorer.md_inputs','biomolexplorer.md_engine','biomolexplorer.md_analysis','biomolexplorer.md_config','biomolexplorer.md_cache','biomolexplorer.md_results'}

def imports(module):
    path=SOURCE_ROOT.joinpath(*module.split('.')).with_suffix('.py')
    if not path.is_file():path=SOURCE_ROOT.joinpath(*module.split('.'),'__init__.py')
    if not path.is_file():return [],None
    tree=ast.parse(path.read_bytes());out=[]
    for node in ast.walk(tree):
        names=[]
        if isinstance(node,ast.Import):names=[a.name for a in node.names]
        elif isinstance(node,ast.ImportFrom):
            base=node.module or ''
            if node.level:base='.'.join(module.split('.')[:-node.level])+('.'+base if base else '')
            names=[base]+[base+'.'+a.name for a in node.names]
        for n in names:
            if n.split('.')[0] in ('biomolexplorer','wrappers','kernel','caad','crawlers'):
                out.append((n,getattr(node,'lineno',0)))
    return out,path

def chain(operation,target):
    spec=OPERATIONS.get(operation)
    seeds=([spec.module] if spec else [])+['biomolexplorer.input_validation','biomolexplorer.molecule_quality']
    queue=deque((s,[(s,0)]) for s in seeds);seen=set()
    while queue:
        module,trail=queue.popleft()
        if operation!='dynamics_dock6' and module in MD:continue
        served=KIND_MODULES.get(module)
        if served is not None and operation not in kind_readers(served):continue
        if module.startswith('biomolexplorer.ui.') or module.startswith('biomolexplorer.') and module.split('.')[1] in INFRA:continue
        if module in seen:continue
        seen.add(module)
        if module==target:return trail
        found,path=imports(module)
        if path is None:continue
        for n,line in found:
            if module=='biomolexplorer.input_validation':
                g=DISPATCH_READERS.get(n)
                if g is not None and operation not in kind_readers(g):continue

            queue.append((n,trail+[(n,line)]))
    return None

target=sys.argv[2]
for operation in sys.argv[3:]:
    trail=chain(operation,target)
    print('%s -> %s' % (operation,target))
    if trail is None:print('  (not in the closure)')
    else:
        for i,(name,line) in enumerate(trail):
            print('  %s%s%s' % ('  '*i,name,(':%d' % line) if line else '  [seed]'))
    print()
