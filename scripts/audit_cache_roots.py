"""Inventory of the cache roots of a workspace, measured and read-only (#40).

Every unit cache resolves its own root, and some of those roots keep bytes that
the project's content store and the catalog already hold.  This script states
where each root is, what it holds and how much of its content is already known
elsewhere, so that removing a root is decided on measurement instead of on
inspection.

It only reads: the database is opened with ``mode=ro`` and no ``WorkspaceStore``
is constructed (whose construction migrates the schema).  Nothing is deleted
here, and nothing is deleted by any other path of the application without the
owner's two-step confirmation (ADR-010).

Examples::

    python scripts/audit_cache_roots.py --output inventory.json
    python scripts/audit_cache_roots.py --cache-dir <run>/cache --output run.json
"""
import argparse
import json
import sqlite3
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
DEFAULT=Path.home()/'.local/share/biomolexplorer'

# Each root as the code resolves it.  ``store`` marks a content store, whose
# objects are addressed by the SHA-256 of their bytes and can therefore be
# compared across roots and against the catalog.
ROOTS=(
    {'key':'project_store','owner':'artifact_manager','store':True,
     'path':('<project>','.biomolexplorer','store'),
     'holds':('every result a successful run publishes, adopted by link: the published path '
              'and the object here are two names of one read-only inode, so the root costs no '
              'bytes of its own (ADR-013, #59). A normal run creates it; results of a release '
              'before #59 are brought in by store_adoption. ADR-003 had deferred this decision '
              'and #40 measured the deferral: 0 objects, no directory'),
     'writers':('result_transactions','artifact_manager','pipeline','store_adoption'),
     'readers':('artifact_manager','query_service','result_files','lifecycle','integrity','recovery',
                'project_archive','redocking_curation','clear_results')},
    {'key':'result_index','owner':'result_catalog','store':False,
     'path':('<project>','.biomolexplorer','cache','result-index'),
     'holds':('derived table indexes, rebuilt on demand; the one cache root the measurement '
              'recommends removing, since nothing here is scientific work. The derived_views class '
              'lists it and catalog_maintenance.py clean applies the removal (#40)'),
     'writers':('result_catalog',),'readers':('result_catalog','query_service')},
    {'key':'view_cache','owner':'view_cache','store':False,
     'path':('<project>','.biomolexplorer','cache','views'),
     'holds':'rendered views keyed by source content (PHASE-06)',
     'writers':('result_files',),'readers':('result_files',)},
    {'key':'input_views','owner':'pipeline','store':False,
     'path':('<project>','.input-cache'),
     'holds':('input views materialized for a run, and the graph selections; a view of a '
              'structure is a hard link to the object of input_objects below it, so its own '
              'bytes are the tables each block writes'),
     'writers':('pipeline',),
     'readers':('pipeline','graph_inputs','redocking_curation','lifecycle','clear_results','project_archive')},
    {'key':'input_objects','owner':'pipeline','store':True,
     'path':('<project>','.input-cache','.store'),
     'holds':('the bytes the input views of this project are materialized from (#40); '
              'inside .input-cache so the cache stays one removable unit, and reclaimed by '
              'lifecycle when an object has no view left to link it'),
     'writers':('pipeline',),'readers':('pipeline','lifecycle','redocking_curation')},
    {'key':'receptor_preparation','owner':'preparation_cache','store':False,
     'path':('<cache_dir>','preparation','receptors'),
     'holds':'prepared receptors, one entry per key with a manifest',
     'writers':('preparation_cache',),'readers':('caad.docking','redocking_dock6','stage_cache')},
    {'key':'receptor_store','owner':'preparation_cache','store':True,
     'path':('<cache_dir>','store'),
     'holds':'the bytes a prepared receptor is materialized from (PHASE-03)',
     'writers':('preparation_cache',),'readers':('preparation_cache',)},
    {'key':'ligand_preparation','owner':'ligand_cache','store':False,
     'path':('<preparation_cache>',),
     'holds':'prepared ligands, one entry per key, with the derived .subjects index',
     'writers':('ligand_cache',),
     'readers':('docking_data','docking_preparation','molecular_adapters','vina_batch','vina_session','structure_cache','artifact_validation')},
    {'key':'calculation_cache','owner':'calculation_cache','store':True,
     'path':('<preparation_cache>','..','calculations'),
     'holds':('unit checkpoints of every module, with index.sqlite3, locks and a content store; '
              'the chemical definitions of structure_selection live in its ccd subtree, and when '
              'BIOMOL_PREPARATION_CACHE is unset the whole root falls back to <output>/.calculation-cache'),
     'writers':('calculation_cache',),'readers':('calculation_cache','structure_selection')},
    {'key':'molecular_cache','owner':'molecular_cache','store':False,
     'path':('<cache_dir>','calculations','molecular'),
     'holds':'descriptor frames of one caller, in its own layout',
     'writers':('molecular_cache',),'readers':('molecular_cache',)},
    {'key':'pubchem','owner':'crawlers.pubchem','store':False,
     'path':('<cache_dir>','pubchem'),
     'holds':('PubChem responses with the derived .subjects index; without BIOMOL_CACHE_DIR it falls '
              'back to <output>/cache, one copy per retrieval output. Measured in the reference '
              'workspace (#40): 8 such roots, 6,785 files, 23,053,176 B duplicated and 1,480 '
              'contents present in more than one of them, which is what the per-output fallback '
              'costs. Changing the fallback moves where the key looks, not only where the bytes '
              'live, so it stays a decision of the owner'),
     'writers':('crawlers.pubchem',),'readers':('crawlers.pubchem',)},
)


def inside(path,nested):
    """Whether ``path`` belongs to another root declared below this one."""
    return any(path==other or other in path.parents for other in nested)


def content(path,nested=()):
    """Digest to size for every regular file under ``path``, links excluded.

    Files of another declared root below this one are left to that root:
    ``molecular_cache`` lives inside the calculation cache, and counting it
    twice would report its bytes as a duplicate of themselves.
    """
    from biomolexplorer.stage_cache import file_digest
    found={}
    for child in path.rglob('*'):
        if child.is_symlink() or not child.is_file() or inside(child,nested):continue
        try:found[file_digest(child)]=child.stat().st_size
        except OSError:pass
    return found


def measure(path,nested=()):
    """Count entries, files and bytes under ``path`` without following links.

    ``bytes`` is what the files claim to hold, counting a shared inode once per
    name.  ``bytes_on_disk`` counts each inode once, which is what the root
    costs by itself, and ``bytes_shared_outside`` is the part of that whose
    inode has more names than this root holds: content the root references
    instead of copying, so the bytes are paid once for every holder together.
    A root that keeps its own copy of everything reports zero there.
    """
    entries=files=size=0
    if not path.is_dir():return None
    seen={}
    for child in sorted(path.iterdir()):
        if not inside(child,nested):entries+=1
    for child in path.rglob('*'):
        if child.is_symlink() or inside(child,nested):continue
        if child.is_file():
            files+=1
            try:status=child.stat()
            except OSError:continue
            size+=status.st_size
            key=(status.st_dev,status.st_ino)
            found=seen.get(key)
            seen[key]=(status.st_size,status.st_nlink,(found[2]+1) if found else 1)
    unique=sum(size for size,_,_ in seen.values())
    shared=sum(size for size,links,names in seen.values() if links>names)
    return {'entries':entries,'files':files,'bytes':size,'bytes_on_disk':unique,
            'bytes_shared_outside':shared,'inodes':len(seen)}


def digests(path):
    """The content digests a store holds, from its object layout."""
    objects=path/'objects'
    if not objects.is_dir():return set()
    return {child.name for folder in objects.iterdir() if folder.is_dir()
            for child in folder.iterdir() if child.is_file() and len(child.name)==64}


def resolve(template,places):
    parts=[places.get(part,part) for part in template]
    if parts[0] is None:return None
    return Path(*[str(part) for part in parts]).resolve()


def catalog_digests(database,project_id=None):
    """The content digests the catalog knows, read-only."""
    if not database.is_file():return None
    db=sqlite3.connect(f'{database.resolve().as_uri()}?mode=ro',uri=True)
    try:
        db.execute('PRAGMA query_only=1')
        names={row[0] for row in db.execute("select name from sqlite_master where type='table'")}
        if 'content_objects' not in names:return None
        # ``content_objects`` is keyed by the content digest and is not scoped
        # by project: one object per content, as PHASE-02 established.  A
        # project is compared through the artifacts that reference it.
        if project_id and 'artifact_instances' in names:
            rows=db.execute('select distinct content_sha256 from artifact_instances where project_id=?',(project_id,))
        else:
            rows=db.execute('select sha256 from content_objects')
        return {row[0] for row in rows if row[0]}
    finally:
        db.close()


def inventory(arguments):
    places={'<project>':arguments.project_dir,'<cache_dir>':arguments.cache_dir,
            '<preparation_cache>':arguments.preparation_cache}
    known=catalog_digests(arguments.data_dir/'workspace.sqlite3',arguments.project)
    report={'places':{name:(str(value) if value else None) for name,value in places.items()},
            'catalog_contents':(len(known) if known is not None else None),'roots':{},'overlap':[]}
    stores={}
    resolved={declared['key']:resolve(declared['path'],places) for declared in ROOTS}
    for declared in ROOTS:
        path=resolved[declared['key']]
        # A root declared below this one is measured on its own, never twice.
        nested=[other for key,other in resolved.items()
                if key!=declared['key'] and other and path and path in other.parents]
        entry={field:declared[field] for field in ('owner','holds','writers','readers','store')}
        entry['path']=str(path) if path else None
        entry['present']=bool(path and path.is_dir())
        entry['contains']=sorted(key for key,other in resolved.items() if other in nested)
        entry['measured']=measure(path,nested) if path else None
        if entry['present'] and declared['store']:
            held=digests(path)
            stores[declared['key']]=held
            entry['objects']=len(held)
            if known is not None:
                entry['objects_known_to_catalog']=len(held&known)
        if entry['present'] and arguments.content:
            entry['content']=content(path,nested)
            if known is not None:
                shared=set(entry['content'])&known
                entry['contents_known_to_catalog']={
                    'contents':len(shared),'bytes':sum(entry['content'][digest] for digest in shared),
                    'total_contents':len(entry['content']),
                    'total_bytes':sum(entry['content'].values())}
        report['roots'][declared['key']]=entry
    keys=sorted(stores)
    for first in range(len(keys)):
        for second in range(first+1,len(keys)):
            a,b=keys[first],keys[second]
            shared=stores[a]&stores[b]
            if shared or stores[a] or stores[b]:
                report['overlap'].append({'stores':[a,b],'shared_objects':len(shared),
                                          'only_in_first':len(stores[a]-stores[b]),
                                          'only_in_second':len(stores[b]-stores[a])})
    if arguments.content:
        # A root that keeps bytes a store already holds is keeping a second
        # copy of the same content under a different address.
        held={digest:size for key in stores for digest,size in
              (report['roots'][key].get('content') or {}).items()}
        for key,entry in report['roots'].items():
            holding=entry.get('content')
            if holding is None or entry['store']:continue
            shared=set(holding)&set(held)
            entry['duplicated_in_a_store']={'contents':len(shared),
                                            'bytes':sum(holding[digest] for digest in shared)}
    if arguments.published:
        published=content(arguments.published)
        for key in keys:
            holding=report['roots'][key].get('content')
            if holding is None:continue
            shared=set(holding)&set(published)
            report['roots'][key]['also_in_published_tree']={
                'contents':len(shared),'bytes':sum(holding[digest] for digest in shared),
                'published_contents':len(published)}
    for entry in report['roots'].values():
        entry.pop('content',None)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--data-dir',type=Path,default=DEFAULT,help='Workspace directory; only read')
    parser.add_argument('--project',help='Project identifier, to restrict the catalog comparison')
    parser.add_argument('--project-dir',type=Path,help='Project folder, for the project-side roots')
    parser.add_argument('--cache-dir',type=Path,help='BIOMOL_CACHE_DIR of a run; defaults to the project cache')
    parser.add_argument('--preparation-cache',type=Path,help='BIOMOL_PREPARATION_CACHE of a run')
    parser.add_argument('--content',action='store_true',
                        help='Digest every file, to report how much of a root a store already holds')
    parser.add_argument('--published',type=Path,
                        help='A run output tree to compare the stores against, by content')
    parser.add_argument('--output',type=Path,help='Write the report as JSON instead of printing it')
    arguments=parser.parse_args()
    if arguments.cache_dir is None and arguments.project_dir is not None:
        arguments.cache_dir=arguments.project_dir/'.biomolexplorer'/'cache'
    if arguments.preparation_cache is None and arguments.cache_dir is not None:
        arguments.preparation_cache=arguments.cache_dir/'ligand-preparation'
    report=inventory(arguments)
    text=json.dumps(report,indent=2,sort_keys=True)
    if arguments.output:arguments.output.write_text(text+'\n')
    else:print(text)


if __name__=='__main__':main()
