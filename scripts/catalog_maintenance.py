"""Assess, index, rebuild and plan the cleanup of a BioMolExplorer workspace.

``assess`` only reads: it opens the database with ``mode=ro`` and never
constructs a ``WorkspaceStore`` (whose construction migrates the schema).  It
reports missing content, hash mismatches, orphaned objects, dangling references
and catalog/run-JSON divergence, and fixes nothing (ADR-012, REQ-INT-001).

``index``, ``rebuild`` and ``plan`` open the workspace normally and therefore
write to it; they require ``--yes``:

* ``index`` indexes a project of an earlier release in place (ADR-009);
* ``rebuild`` derives the catalog of a project again from the run JSON;
* ``plan`` prints the cleanup dry run of a project (ADR-010).  Applying a
  cleanup is a user action and goes through the application, as owner.

Examples::

    python scripts/catalog_maintenance.py assess --content --output report.json
    python scripts/catalog_maintenance.py index --project <id> --yes
"""
import argparse
import json
import sqlite3
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
DEFAULT=Path.home()/'.local/share/biomolexplorer'


def progress(event):
    print(json.dumps(event,sort_keys=True),file=sys.stderr,flush=True)


def assess(arguments):
    from biomolexplorer.integrity import assess as run
    database=arguments.data_dir/'workspace.sqlite3'
    if not database.is_file():raise SystemExit(f'Banco de dados não encontrado: {database}')
    db=sqlite3.connect(f'{database.resolve().as_uri()}?mode=ro',uri=True)
    db.row_factory=sqlite3.Row
    try:
        return run(db,workspace_root=arguments.data_dir,project_id=arguments.project,content=arguments.content,
                   history=arguments.history,progress=progress if arguments.verbose else None)
    finally:
        db.close()


def writing(arguments):
    from biomolexplorer.workspace import WorkspaceStore
    if not arguments.yes:
        raise SystemExit('Este comando grava no workspace; confirme com --yes.')
    if not arguments.project:raise SystemExit('Informe o projeto com --project.')
    store=WorkspaceStore(arguments.data_dir)
    if arguments.command=='index':
        from biomolexplorer.legacy_index import index_project
        return index_project(store,arguments.project,adopt=arguments.adopt,progress=progress if arguments.verbose else None)
    if arguments.command=='rebuild':
        from biomolexplorer.recovery import rebuild_catalog
        return rebuild_catalog(store,arguments.project,progress=progress if arguments.verbose else None)
    from biomolexplorer.lifecycle import CLASSES,plan_project
    classes=list(CLASSES) if arguments.all_classes else None
    result=plan_project(store,arguments.project,classes)
    result.pop('_listing',None)
    return result


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('command',choices=('assess','index','rebuild','plan'))
    parser.add_argument('--data-dir',type=Path,default=DEFAULT)
    parser.add_argument('--project')
    parser.add_argument('--content',action='store_true',help='assess: hash every file (reads every byte)')
    parser.add_argument('--history',action='store_true',help='assess: read every history snapshot')
    parser.add_argument('--adopt',action='store_true',help='index: copy verified content into the store')
    parser.add_argument('--all-classes',action='store_true',help='plan: include the opt-in classes')
    parser.add_argument('--yes',action='store_true',help='confirm a command that writes to the workspace')
    parser.add_argument('--output',type=Path)
    parser.add_argument('--verbose',action='store_true')
    arguments=parser.parse_args(argv)
    arguments.data_dir=arguments.data_dir.expanduser()
    result=assess(arguments) if arguments.command=='assess' else writing(arguments)
    text=json.dumps(result,indent=2,sort_keys=True,ensure_ascii=False,default=str)
    if arguments.output:arguments.output.write_text(text+'\n',encoding='utf-8')
    else:print(text)
    if arguments.command=='assess' and not result['clean']:return 1
    return 0


if __name__=='__main__':
    raise SystemExit(main())
