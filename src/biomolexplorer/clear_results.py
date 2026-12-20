"""Audited project result cleanup, keeping source assets and pipeline edges."""
import copy
import json
from pathlib import Path
import shutil
import time
from uuid import uuid4

from .bindings import sources,pack
from .workspace import AccessDenied


def unregistered_original(item):
    """Legacy supplied files without library provenance may be the only original."""
    config=item.get('configuration',{})
    supplied=item.get('operation')=='import_results' or item.get('provided') or config.get('provided_results')
    ids=(config.get('provided_results') or config.get('parameters',{})).get('asset_ids',[])
    return bool(supplied and not ids)


def reset_selections(pipeline):
    pipeline=copy.deepcopy(pipeline);count=0
    for stage in pipeline:
        bindings=stage.get('bindings',{})
        for field,group in list(bindings.items()):
            refs=[]
            for ref in sources(group):
                if 'stage' in ref:refs.append(dict(stage=ref['stage'],selector='auto'))
                elif 'asset' in ref:refs.append(dict(asset=ref['asset']))
            updated=pack(refs)
            if updated!=group:count+=1
            if updated is None:bindings.pop(field)
            else:bindings[field]=updated
        params=stage.get('parameters',{})
        if stage['operation'] in ('redocking','prepare_structures','docking_vina','docking_dock6','docking_gnina'):
            for key in ('pdb_codes','pdb_code','preparation_pairs'):params.pop(key,None)
        if not bindings:continue
        for field in bindings:params.pop(field,None)
        for key in ('input_file','files','filename','mol_filename','compound_id','graph_inputs','dataset_origin'):
            params.pop(key,None)
        if 'selection_mode' in params:params['selection_mode']='all'
        for key in ('input_expansions','input_files','artifact_records'):stage.pop(key,None)
    return pipeline,count


def reset_defaults(pipeline):
    """Restore block configuration, retaining identities and visual topology."""
    from .catalog import new_stage
    pipeline=copy.deepcopy(pipeline)
    for stage in pipeline:
        defaults=new_stage(stage['operation'])
        stage['parameters']=defaults['parameters'];stage['templates']={}
        for key in ('provided_results','input_processing','follow_inputs','preparation_pairs','input_expansions','input_files','artifact_records','dataset_origin'):
            stage.pop(key,None)
        if 'process_all' in defaults:stage['process_all']=defaults['process_all']
        for field,group in list(stage.get('bindings',{}).items()):
            value=pack([dict(stage=r['stage'],selector='auto') for r in sources(group) if 'stage' in r])
            if value:stage['bindings'][field]=value
            else:stage['bindings'].pop(field,None)
    return pipeline


def _sweep(store,pid):
    """Discard the managed objects the removal left unreferenced.

    A sweep that fails leaves bytes behind and nothing else: the removal it
    follows is already committed, so it is reported and not raised.
    """
    try:
        from .artifact_manager import ArtifactManager
        return ArtifactManager(store,pid).sweep()
    except Exception as exc:
        from .diagnostics import get_logger
        get_logger('backend').exception('Could not discard the unreferenced objects: %s',exc,
            extra={'event':'results.sweep_failed','project_id':pid})
        return 0


def clear_project_results(store,token,pid,*,reset_configuration=True):
    """Commit file removal and selection reset together, restoring both on failure."""
    moved=[];backup=None;files_removed=0;stages_cleared=0;journal=None
    try:
        with store.change(token,pid,'editor','clear_all_results' if reset_configuration else 'remove_all_results','Limpeza de resultados persistidos') as db:
            if db.execute("SELECT 1 FROM runs WHERE project_id=? AND status IN ('queued','running','awaiting_input')",(pid,)).fetchone():
                raise ValueError('Aguarde ou cancele a execução antes de limpar os resultados.')
            root=store.project_dir(pid,db).resolve()
            def scoped(value):
                path=Path(value)
                path=(root/path).resolve() if not path.is_absolute() else path.resolve()
                return path if path.is_relative_to(root) and path!=root else None
            runs=[(row[0],json.loads(row[1])) for row in db.execute('SELECT id,stages FROM runs WHERE project_id=?',(pid,))]
            # The originals rule is shared with the lifecycle cleanup (ADR-010).
            from .lifecycle import protected_originals
            protected=protected_originals(db,root,pid,runs)
            def provided(item):return unregistered_original(item)
            candidates=set()
            for rid,stages in runs:
                for item in stages:
                    # Remove All preserves legacy source references as well
                    # as their bytes; Clear All still resets configuration.
                    if not reset_configuration and provided(item):continue
                    stages_cleared+=1
                    candidates.update(p for value in item.get('artifacts',[]) if (p:=scoped(value)))
                    stage_root=root/'runs'/rid/item['id']
                    if stage_root.is_dir():
                        for name in ('artifacts','inputs','redocking-inputs'):
                            candidates.update(p.resolve() for p in stage_root.rglob(name) if p.is_dir() and not p.is_symlink())
                    item.update(artifacts=[],artifact_manifest={},artifact_records=[],input_files={},batches=[],
                        outputs_removed=True,curated_at=time.time(),reused=False,redocking_failures=0,redocking_reused=0,excluded_records=0,docking_failures=0)
                    for key in ('cache_key','cache_software','reused_from_run','current_batch','progress','input_manifest','docking_accounting'):item.pop(key,None)
            if (root/'.input-cache').is_dir():candidates.add(root/'.input-cache')
            if (root/'.biomolexplorer/cache/preparation').is_dir():candidates.add(root/'.biomolexplorer/cache/preparation')
            if (root/'.biomolexplorer/cache/calculations/molecular').is_dir():candidates.add(root/'.biomolexplorer/cache/calculations/molecular')
            owned=set()
            for path in candidates:
                if not path.is_relative_to(root) or path in protected:continue
                if path.is_dir() and any(p.is_relative_to(path) for p in protected):
                    owned.update(p for p in path.rglob('*') if p.is_file() and p.resolve().is_relative_to(root) and p.resolve() not in protected)
                else:owned.add(path)
            # Move parent directories once; never move the same bytes twice.
            selected=[]
            for path in sorted(owned,key=lambda p:(len(p.parts),str(p))):
                if path.exists() and not any(path.is_relative_to(parent) for parent in selected if parent.is_dir()):selected.append(path)
            backup=root/'.history'/('.clear-'+uuid4().hex);backup.mkdir(parents=True)
            from .result_transactions import ResultTransaction
            journal=ResultTransaction(store,db,pid)
            journal.prepare([(path,backup/str(i)) for i,path in enumerate(selected)])
            for index,path in enumerate(selected):
                files_removed+=sum(p.is_file() for p in path.rglob('*')) if path.is_dir() else 1
                destination=backup/str(index);journal.move(path,destination);moved.append((path,destination))
            journal.flush()
            pipeline=json.loads(db.execute('SELECT pipeline FROM projects WHERE id=?',(pid,)).fetchone()[0])
            links_reset=0
            for stage in pipeline:
                if stage['operation']=='dynamics_dock6':stage['result_cache_epoch']=uuid4().hex
            if reset_configuration:
                pipeline,links_reset=reset_selections(pipeline)
                pipeline=reset_defaults(pipeline)
            # Run timestamps describe execution, not the later cleanup duration.
            from .artifact_registry import register_run
            for rid,stages in runs:
                register_run(db,pid,rid,stages)
                db.execute('UPDATE runs SET stages=? WHERE id=?',(json.dumps(stages),rid))
            db.execute('UPDATE projects SET pipeline=?,revision=revision+1,updated=? WHERE id=?',(json.dumps(pipeline),time.time(),pid))
            from .lifecycle import record_action
            record_action(db,pid,'clear_results' if reset_configuration else 'remove_results',
                          dict(files_removed=files_removed,stages_cleared=stages_cleared,links_reset=links_reset))
    except BaseException:
        for path,saved in reversed(moved):
            if saved.exists():path.parent.mkdir(parents=True,exist_ok=True);saved.replace(path)
        if backup:shutil.rmtree(backup,ignore_errors=True)
        if journal:journal.finish()
        raise
    if backup:shutil.rmtree(backup,ignore_errors=True)
    if journal:journal.finish()
    # A published result is a link to its object (ADR-013), so the bytes only
    # go when the object goes too.  After the names are gone and the rows that
    # referenced them have been rewritten, nothing in the project claims them.
    objects_removed=_sweep(store,pid)
    return dict(files_removed=files_removed,stages_cleared=stages_cleared,links_reset=links_reset,
                objects_removed=objects_removed)
