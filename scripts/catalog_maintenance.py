"""Assess, index, rebuild, plan, clean and migrate a BioMolExplorer workspace.

``assess`` only reads: it opens the database with ``mode=ro`` and never
constructs a ``WorkspaceStore`` (whose construction migrates the schema).  It
reports missing content, hash mismatches, orphaned objects, dangling references
and catalog/run-JSON divergence, and fixes nothing (ADR-012, REQ-INT-001).

``index``, ``rebuild`` and ``plan`` open the workspace normally and therefore
write to it; they require ``--yes``:

* ``index`` indexes a project of an earlier release in place (ADR-009);
* ``rebuild`` derives the catalog of a project again from the run JSON;
* ``plan`` prints the cleanup dry run of a project (ADR-010), and ``clean``
  applies exactly what a dry run listed, given the digest it printed.  Until
  #40 this script said that deleting what ``plan`` lists "goes through the
  application, as owner" -- and no path of the application ever called
  :func:`biomolexplorer.lifecycle.apply`, so the second step of ADR-010's two
  steps had no entry point at all, for any class but ``history_snapshots``.
  ``clean`` is that step: it recomputes the plan, refuses a digest that no
  longer matches, moves what it removes through the result-transaction journal,
  and records the action and an audit file.  Nothing here runs by itself.
* ``compact-history`` rewrites the history snapshots of a project that are still
  in the full form, in the verified compact form (#41).  It applies one class,
  ``history_snapshots``, and never deletes anything: each snapshot is replaced by
  an equivalent whose digest was checked, or left as it was.  It needs the digest
  of the dry run of that same class, so what is applied is what was reviewed.
* ``plan-adoption`` is the dry run of the result adoption of a project, and
  ``adopt-results`` applies it (ADR-013, #59): the published results of an
  earlier release become second names of their own content objects.  Nothing is
  copied, nothing is deleted, and a result whose bytes diverge from the recorded
  identity is refused and left as it is.  It needs the digest the dry run
  printed.  ``plan-adoption`` opens the workspace and so requires ``--yes`` like
  ``plan``, but it writes nothing of its own.

Examples::

    python scripts/catalog_maintenance.py assess --content --output report.json
    python scripts/catalog_maintenance.py index --project <id> --yes
    python scripts/catalog_maintenance.py plan --project <id> --classes history_snapshots
    python scripts/catalog_maintenance.py clean --project <id> --digest <digest> --yes
    python scripts/catalog_maintenance.py compact-history --project <id> --digest <digest> --yes
    python scripts/catalog_maintenance.py plan-adoption --project <id> --yes
    python scripts/catalog_maintenance.py adopt-results --project <id> --digest <digest> --yes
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
    if arguments.command in ('plan-adoption','adopt-results'):
        from biomolexplorer import store_adoption
        if arguments.command=='plan-adoption':
            result=store_adoption.plan(store,arguments.project)
            result.pop('_listing',None)
            return result
        if not arguments.digest:
            raise SystemExit('Informe com --digest o digest da simulação da adoção:\n'
                             '  plan-adoption --project <id> --yes')
        return store_adoption.apply(store,arguments.project,arguments.digest,
                                    progress=progress if arguments.verbose else None)
    from biomolexplorer.lifecycle import CLASSES,apply_project,plan_project
    if arguments.command=='compact-history':
        if not arguments.digest:
            raise SystemExit('Informe com --digest o digest da simulação desta mesma classe:\n'
                             '  plan --project <id> --classes history_snapshots')
        return apply_project(store,arguments.project,arguments.digest,['history_snapshots'],
                             progress=progress if arguments.verbose else None)
    if arguments.classes:
        classes=[name.strip() for name in arguments.classes.split(',') if name.strip()]
    else:
        classes=list(CLASSES) if arguments.all_classes else None
    if arguments.command=='clean':
        if not arguments.digest:
            raise SystemExit('Informe com --digest o digest da simulação destas mesmas classes:\n'
                             '  plan --project '+arguments.project+
                             (' --classes '+arguments.classes if arguments.classes else
                              (' --all-classes' if arguments.all_classes else ''))+' --yes')
        # The class selection is part of the listing the digest covers, so a
        # selection other than the one reviewed is refused by the digest alone.
        return apply_project(store,arguments.project,arguments.digest,classes,
                             progress=progress if arguments.verbose else None)
    result=plan_project(store,arguments.project,classes)
    result.pop('_listing',None)
    return result


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('command',choices=('assess','index','rebuild','plan','clean','compact-history',
                                          'plan-adoption','adopt-results'))
    parser.add_argument('--data-dir',type=Path,default=DEFAULT)
    parser.add_argument('--project')
    parser.add_argument('--content',action='store_true',help='assess: hash every file (reads every byte)')
    parser.add_argument('--history',action='store_true',help='assess: read every history snapshot')
    parser.add_argument('--adopt',action='store_true',
                        help='index: adopt verified content into the store, by link (ADR-013)')
    parser.add_argument('--all-classes',action='store_true',help='plan, clean: include the opt-in classes')
    parser.add_argument('--classes',help='plan, clean: only these cleanup classes, comma separated')
    parser.add_argument('--digest',help='clean, compact-history, adopt-results: the digest the dry run printed')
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
