"""Check local documentation links, HTML IDs and target anchors."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urlsplit,unquote
import ast
import re
class Page(HTMLParser):
    def __init__(self,path):
        super().__init__(convert_charrefs=True);self.path=path;self.ids=set();self.links=[];self.operations=[];self.guides=[]
    def handle_starttag(self,tag,attrs):
        attrs=dict(attrs)
        if 'data-operation' in attrs:self.operations.append(attrs['data-operation'])
        if 'data-guide' in attrs:self.guides.append(attrs['data-guide'])
        if 'id' in attrs:
            if attrs['id'] in self.ids:raise ValueError(f'Duplicate id {self.path}: {attrs["id"]}')
            self.ids.add(attrs['id'])
        for attr in ('href','src','data-link-pt','data-link-en','data-quick-pt','data-quick-en'):
            if attr in attrs:self.links.append(attrs[attr])
root=Path(__file__).resolve().parents[1];pages={}
for p in [root/'index.html',root/'index_doc.html',*(p for p in (root/'docs').rglob('*.html') if not p.name.endswith('.template.html'))]:
    page=Page(p);page.feed(p.read_text());pages[p.resolve()]=page
errors=[]
for p,page in pages.items():
    for link in page.links:
        u=urlsplit(link)
        if u.scheme or u.netloc:continue
        target=(p.parent/unquote(u.path)).resolve() if u.path else p
        if not target.exists():errors.append(f'{p.relative_to(root)}: missing {link}')
        elif u.fragment and target in pages and unquote(u.fragment) not in pages[target].ids:
            errors.append(f'{p.relative_to(root)}: unknown anchor {link}')
# Check designed catalogs against the documentation registry without running the builder.
builder=ast.parse((root/'scripts/build_docs.py').read_text())
guides=[]
for node in builder.body:
    if isinstance(node,ast.Assign) and any(getattr(t,'id',None)=='GUIDES' for t in node.targets):
        guides=list(ast.literal_eval(node.value))
    elif isinstance(node,ast.AugAssign) and getattr(node.target,'id',None)=='GUIDES':
        guides.extend(ast.literal_eval(node.value))
for filename in ('docs/index.html','docs/pt/index.html'):
    catalog=pages[(root/filename).resolve()].guides
    if set(catalog)!=set(guides) or len(catalog)!=len(guides):
        errors.append(filename+': catalog must contain each published guide exactly once across the two hubs')
# Check documentation against source without importing scientific dependencies.
registry=ast.parse((root/'src/biomolexplorer/operations.py').read_text())
operations=next(n.value for n in registry.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='OPERATIONS' for t in n.targets))
active={ast.literal_eval(key) for key in operations.keys}
for key,spec in zip(operations.keys,operations.values):
    module,function=(ast.literal_eval(v) for v in spec.args[:2])
    source=root/'src'/Path(*module.split('.')).with_suffix('.py')
    if not source.is_file():errors.append(f'{key.value}: missing implementation {module}')
    elif not any(isinstance(n,(ast.FunctionDef,ast.ClassDef)) and n.name==function for n in ast.parse(source.read_text()).body):
        errors.append(f'{key.value}: missing entry point {module}.{function}')
expected=active|{'import_results'}
features=pages[(root/'index.html').resolve()].operations
if set(features)!=expected or len(features)!=len(expected):
    errors.append('index.html: feature cards must match each active operation and the import block exactly once')
for path in (root/'docs/user_manual.md',root/'docs/en/user_manual.md'):
    examples=re.findall(r'^### [^\n]+\(`([a-z_0-9]+)`\)\n\n```text\n(.*?)\n```',path.read_text(),re.M|re.S)
    if {op for op,_ in examples}!=expected or len(examples)!=len(expected):
        errors.append(f'{path.relative_to(root)}: missing or duplicate operation examples')
    for op,example in examples:
        if not 3<=len(example.splitlines())<=5:errors.append(f'{path.relative_to(root)}: {op} example must have 3 to 5 lines')
# Pages that spell out, for one operation, which kinds a port accepts or
# publishes, using the contract's own identifiers. The manuals say the same
# thing in prose, on purpose, and are not checked here. #156 found a port table
# that named four kinds of six, three months after the other two were added.
PORT_PAGES={'docs/pose_validation.md':'pose_validation','docs/en/pose_validation.md':'pose_validation'}
contracts=ast.parse((root/'src/biomolexplorer/artifact_contracts.py').read_text())
ports={}
for node in contracts.body:
    if isinstance(node,ast.Assign) and any(getattr(t,'id','') in ('INPUT_PORTS','OUTPUT_PORTS') for t in node.targets):
        for operation,declared in ast.literal_eval(node.value).items():
            for port,kinds in declared.items():ports.setdefault(operation,{}).setdefault(port,set()).update(kinds)
vocabulary={kind for declared in ports.values() for kinds in declared.values() for kind in kinds}
for filename,operation in sorted(PORT_PAGES.items()):
    text=(root/filename).read_text()
    # A port that the page tabulates is checked in its own row: naming the kind
    # elsewhere on the page does not make the table right, and the table is
    # what a reader consults. A port described only in prose is checked against
    # the whole page.
    for port,kinds in sorted(ports[operation].items()):
        row=next((line for line in text.splitlines() if re.match(rf'\|\s*`{port}`\s*\|',line)),None)
        where=row if row is not None else text
        missing=sorted(kind for kind in kinds if f'`{kind}`' not in where)
        if missing:
            place='the row that tabulates it' if row is not None else 'the page'
            errors.append(f'{filename}: {operation}.{port} accepts or publishes {", ".join(missing)}, and {place} never names them')
# A page that tabulates a port together with its kinds must be declared above,
# so the next kind added to a contract cannot drift out of the documentation.
for path in [*(root/'docs').glob('*.md'),*(root/'docs/en').glob('*.md')]:
    name=str(path.relative_to(root))
    if name in PORT_PAGES:continue
    for line in path.read_text().splitlines():
        cell=re.match(r'\|\s*`([a-z_0-9]+)`\s*\|',line)
        if cell and any(cell.group(1) in declared for declared in ports.values()) and len([k for k in vocabulary if f'`{k}`' in line])>=2:
            errors.append(f'{name}: tabulates the port {cell.group(1)} with its kinds but is not declared in PORT_PAGES');break
# The pages that promise a per-operation reference, and the heading each one
# spells. A promise of exactness is checked against the registry, not trusted:
# #156 found a port table four kinds behind, and the same audit found both
# GNINA operations missing from the two pages every guide cites for parameters,
# three weeks after the engine shipped.
REFERENCE_PAGES={'docs/backend_usage.md':'### API {}','docs/en/backend_usage.md':'### API {}',
                 'docs/current_reference.md':'### {}','docs/en/current_reference.md':'### {}'}
for filename,heading in sorted(REFERENCE_PAGES.items()):
    text=(root/filename).read_text()
    documented={name for name in active if re.search(r'^'+re.escape(heading.format(name))+r'$',text,re.M)}
    missing=sorted(active-documented)
    if missing:
        errors.append(f'{filename}: promises a reference per operation and never names '+', '.join(missing))
# A count of what the registry holds is a fact, so it is read from the registry.
# Dated audit reports state what was true when they were written and are left
# alone; every other page must agree with the code.
COUNTS=((r'(\d+)\s+(?:registered scientific operations|scientific operations|operações científicas)',len(active),'scientific operations','the registry holds'),
        (r'(\d+)(?:º|th|st|nd|rd)?\s+(?:tipos? de bloco|block types?)',len(active)+1,'block types','the registry holds'),
        (r'(\d+)\s+(?:cartões pesquisáveis|searchable cards)',len(guides),'searchable cards','the builder publishes'))
for path in sorted({root/'README.md',root/'docs/README.md',*(root/'docs').glob('*.md'),*(root/'docs/en').glob('*.md')}):
    if path.name.startswith('documentation_audit_') or path.name=='ARTIFACT_REFACTOR_STATUS.md':continue
    text=path.read_text()
    for pattern,expected,what,source in COUNTS:
        for found in sorted({int(value) for value in re.findall(pattern,text)}):
            if found!=expected:
                errors.append(f'{path.relative_to(root)}: says {found} {what}, and {source} {expected}')
for path in [root/'README.md',root/'docs/README.md',*(root/'docs').glob('*.md'),*(root/'docs/en').glob('*.md')]:
    for link in re.findall(r'\]\(([^\s)]+)\)',path.read_text()):
        u=urlsplit(link)
        if u.scheme or u.netloc or not u.path:continue
        if not (path.parent/unquote(u.path)).exists():errors.append(f'{path.relative_to(root)}: missing {link}')
print('\n'.join(errors) or f'{len(pages)} HTML pages: local files, anchors and IDs valid; {len(active)} scientific operations and import documented in both manuals and index')
raise SystemExit(bool(errors))
