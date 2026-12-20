"""Qualified output selectors prevent ambiguous filenames across data sources."""
from pathlib import Path
from .input_validation import columns
from .pose_sources import consensus_table
import re


def logical_path(path):
    """Remove the worker job identity while retaining the batch and output tree."""
    return re.sub(r'\.biomolexplorer/jobs/[^/]+/artifacts/', '', Path(path).as_posix())


def matches_selector(path, selector):
    physical=path
    path=logical_path(path); selector=logical_path(selector)
    if path==selector or path.endswith('/'+selector):return True
    from .artifact_naming import parse_filename,publication_metadata
    public=parse_filename(selector)
    return bool(public and public['scheme']==1 and publication_metadata(physical).get('public_name')==selector)


_UNIT=re.compile(r'(\d{3})_(.+)')


def legacy_batch_selector(selector, files):
    """The one current file an old individual-batch selector named, or ``None``.

    Before batches were published under ``individual/`` and before each
    fingerprint action became its own unit, the n-th input of an individual
    stage was written to ``NNN_<label>/``.  The same output is now at
    ``individual/NNN_<label>___<action>/`` (fingerprints) or
    ``individual/NNN_<label>/`` (every other operation).

    The translation needs the whole set of files, never one path: with several
    fingerprint actions the unit number counts actions as well as inputs, so
    the n-th *input* is recovered from the number of actions the stage ran.
    The answer is accepted only when exactly one file matches the input
    ordinal, the label and the rest of the path.  Anything else stays
    unresolved, and the caller reports it as it did before (triage I2).
    """
    from .result_state import FINGERPRINTS
    parts=Path(logical_path(selector)).parts
    if len(parts)<2 or parts[0]=='individual':return None
    old=_UNIT.fullmatch(parts[0])
    if not old:return None
    ordinal,label,rest=int(old[1]),old[2],parts[1:]
    units=[]
    for path in files:
        logical=Path(logical_path(path)).parts
        positions=[index for index,value in enumerate(logical[:-1]) if value=='individual']
        if not positions:continue
        start=positions[-1]+1
        unit=_UNIT.fullmatch(logical[start]) if start<len(logical) else None
        if not unit:continue
        base,action=unit[2],None
        for name in FINGERPRINTS:
            if base.endswith('___'+name):base,action=base[:-len(name)-3],name;break
        units.append((path,int(unit[1]),base,action,tuple(logical[start+1:])))
    if not units:return None
    actions={action for _,_,_,action,_ in units}
    if None in actions and len(actions)>1:return None  # Mixed layouts are not translated.
    width=1 if actions=={None} else len(actions)
    matches=[path for path,number,base,_,tail in units
             if (number-1)//width+1==ordinal and base==label and tail==rest]
    return matches[0] if len(matches)==1 else None


def selector_for(path, files):
    """Find the shortest unique suffix after removing transient job directories."""
    parts=Path(logical_path(path)).parts
    for length in range(1,len(parts)+1):
        suffix='/'.join(parts[-length:])
        if sum(matches_selector(p,suffix) for p in files)==1:
            return suffix
    raise ValueError('Os resultados contêm caminhos de arquivo duplicados.')


def _public_kind(path):
    from .artifact_naming import parse_filename
    parsed=parse_filename(path)
    return parsed['result_type'] if parsed and parsed['scheme']==1 else None


def produced_files(item):
    """Public outputs; ADMET inputs are lineage, not downstream datasets."""
    files=list(dict.fromkeys(Path(p) for p in item.get('artifacts',[])))
    config=item.get('configuration',item)
    if item.get('operation',config.get('operation'))!='admet' or config.get('provided_results'):return files
    inputs={str(Path(p)) for owner in [item,*item.get('batches',item.get('_execution_batches',[]))]
            for paths in owner.get('input_files',{}).values() for p in paths}
    result=[]
    for path in files:
        if str(path) in inputs or '.quality-inputs' in path.parts or '.inputs' in path.parts:continue
        if path.suffix.lower()=='.csv':
            canonical=re.fullmatch(r'B\d+__admet__(?:compounds|evaluated|selected|rejected|bbb-pos|bbb-neg|hia-pos|hia-neg|alerts|rules-lipinski-veber|rules-lipinski|rules-veber|rules-fragment)(?:-[a-f0-9]{8})?',path.stem)
            if not canonical:
                fields=columns(path)
                if not ({'BBB','HIA'}<=fields or 'ADMET_selected' in fields):continue
        result.append(path)
    return result


def choices(item):
    files=produced_files(item)
    if item['operation'] in ('retrieve_compounds','retrieve_pubchem','expand_similar_compounds') and not item.get('configuration',{}).get('provided_results'):
        files=[p for p in files if p.suffix=='.csv' and (any('__'+role in p.stem for role in ('compounds','mol','sim','merged')) or p.name=='compounds.csv' and p.parent.parent.name=='compounds'
                or p.stem.endswith(('_FULL','_MOLS','_SIMS')) or _public_kind(p) in ('MOL','SIM','ALL'))]
    if item['operation']=='retrieve_structures':
        files=[p for p in files if p.suffix.lower()=='.pdb']
    if item['operation'] in ('docking_vina','docking_dock6','docking_gnina','consensus') and not item.get('configuration',{}).get('provided_results'):
        files=consolidated_docking_tables(files,item['operation'])
    if item['operation']=='graphs' and not item.get('configuration',{}).get('provided_results'):
        from .graph_exports import molecular_files
        files=molecular_files(files)
    if item['operation']=='redocking':files=redocking_receptors(files)
    result=set()
    for p in files:
        parts=p.parts
        if item.get('batches') and item['id'] in parts:
            result.add(logical_path('/'.join(parts[parts.index(item['id'])+1:])))
        elif 'artifacts' in parts:
            index=len(parts)-1-list(reversed(parts)).index('artifacts')
            result.add('/'.join(parts[index+1:]))
        elif p.suffix.lower() in ('.csv','.pdb','.pdbqt','.mol2','.txt'):
            result.add(p.name)
    return result


def consolidated_docking_tables(paths,operation=None):
    """Final full compound score tables, excluding contexts and pose intermediates."""
    tables=[]
    for path in dict.fromkeys(Path(p) for p in paths):
        if path.suffix.lower()!='.csv' or path.parent.name in ('context','poses','Prepared','inputs','.inputs'):continue
        fields=columns(path)
        docking={'molecule_chembl_id','engine','score','conformer_file'}<=fields
        consensus=consensus_table(fields)
        if (operation!='consensus' and docking) or (operation not in ('docking_vina','docking_dock6','docking_gnina') and consensus):tables.append(path)
    return tables


def redocking_receptors(paths):
    """Public redocking handoffs expose receptors, never crystal ligands."""
    from .docking_inputs import preferred_receptors,prepared_receptor
    from .md_inputs import receptor_input_files
    paths=[Path(p) for p in paths]
    return list(dict.fromkeys([*preferred_receptors(p for p in paths if prepared_receptor(p)),*receptor_input_files(paths)]))
