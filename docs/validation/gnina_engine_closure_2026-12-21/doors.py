"""Every closure module that imports gnina_engine, per operation."""
import ast,sys
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from biomolexplorer.stage_cache import SOURCE_ROOT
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
                out.append((n,getattr(node,'lineno',0),module))
    return out,path

def closure(operation):
    spec=OPERATIONS.get(operation)
    pending=[spec.module] if spec else []
    pending+=['biomolexplorer.input_validation','biomolexplorer.molecule_quality']
    visited=set();doors=[]
    while pending:
        module=pending.pop()
        if operation!='dynamics_dock6' and module in MD:continue
        if module.startswith('biomolexplorer.ui.') or module.startswith('biomolexplorer.') and module.split('.')[1] in INFRA:continue
        if module in visited:continue
        visited.add(module)
        found,path=imports(module)
        if path is None:continue
        for n,line,owner in found:
            if owner=='biomolexplorer.input_validation' and n.endswith('md_inputs') and operation!='dynamics_dock6':continue
            if n=='biomolexplorer.gnina_engine' or n.startswith('biomolexplorer.gnina_engine.'):
                doors.append('%s:%d' % (owner,line))
            pending.append(n)
    return visited,sorted(set(doors))

for operation in sorted(OPERATIONS):
    v,d=closure(operation)
    print('%-26s %s' % (operation,', '.join(d) or '-'))
