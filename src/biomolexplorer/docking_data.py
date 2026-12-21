"""Compound identities, pose-preserving preparation and interoperable scores."""
from biomolexplorer.molecular_parsing import mol_from_smiles
import csv
import json
import math
import re
import shutil
import subprocess
from pathlib import Path
from .storage import copy_out

RESULT_FILE = 'docking_results.csv'
# The published two-engine campaign keeps this sentence, word for word: it is
# recorded inside results that already exist, and it is the only configuration
# that could ever have produced it before the consensus read any set of sources.
NO_INTERSECTION = 'O consenso não foi executado: Vina e DOCK6 não avaliaram compostos em comum para o mesmo receptor. Selecione resultados com códigos de molécula e receptores correspondentes.'
# Any other set says which sources it read and which rule it applied. Naming two
# engines that were not the only ones involved sends a reader to check two
# tables when the gap may be in the third, and under ``any-two`` it states a
# requirement that is not even the one in force.
NO_INTERSECTION_ALL = 'O consenso não foi executado: nenhum composto foi avaliado por todas as fontes ({0}) para o mesmo receptor. Selecione resultados com códigos de molécula e receptores correspondentes.'
NO_INTERSECTION_ANY_TWO = 'O consenso não foi executado: nenhum composto foi avaliado por pelo menos duas das fontes ({0}) para o mesmo receptor. Selecione resultados com códigos de molécula e receptores correspondentes.'
#: The sources and pairing the published campaign had.
PUBLISHED_SOURCES = ('vina', 'dock6')


def no_intersection(names=None, pairing='all'):
    """Why the consensus produced no row, naming the sources and the rule.

    The sources are written in the order they were declared, which is the order
    the report lists them in and the order pose precedence falls back to, so a
    reader comparing the two sees the same sequence.
    """
    declared = [str(name) for name in (names or ())]
    if tuple(declared) == PUBLISHED_SOURCES and pairing == 'all':
        return NO_INTERSECTION
    if not declared:
        return NO_INTERSECTION
    sentence = NO_INTERSECTION_ANY_TWO if pairing == 'any-two' else NO_INTERSECTION_ALL
    return sentence.format(', '.join(declared))


def result_tables(paths):
    """Use each batch summary, excluding its redundant per-receptor tables.

    An empty curated summary remains authoritative: deleted rows must never
    reappear from a nested table or from the original pose files.
    """
    tables=list(dict.fromkeys(Path(p) for p in paths))
    return [p for p in tables if not any(other != p and other.parent in p.parent.parents for other in tables)]


def read_compounds(path):
    from .input_validation import ALIASES
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        return [{ALIASES.get(k,k):v for k,v in row.items()} for row in csv.DictReader(stream)]


def convert_structure(source, destination, *, ph=None, charges=None, index=1):
    source, destination = Path(source), Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    command = ['obabel', '-i'+source.suffix[1:], str(source), '-o'+destination.suffix[1:],
               '-O', str(destination), '-f', str(index), '-l', str(index)]
    if ph is not None: command.extend(['-p', str(ph)])
    if charges: command.extend(['--partialcharge', charges])
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode or not destination.is_file() or not destination.stat().st_size:
        raise ValueError('Não foi possível converter a conformação molecular: '+result.stderr[-1000:])
    return destination


def structure_smiles(path):
    """Read a pose identity without making result browsing depend on the CLI.

    Open Babel remains the preferred parser because it covers all accepted
    formats.  RDKit is already a runtime dependency and provides a safe
    fallback for result inspection when only the Python bindings are present.
    """
    path=Path(path)
    executable=shutil.which('obabel')
    if executable:
        result = subprocess.run([executable, '-i'+path.suffix[1:], str(path), '-ocan', '-f', '1', '-l', '1'],
                                capture_output=True, text=True)
        if not result.returncode and result.stdout.strip():return result.stdout.split()[0]
    from rdkit import Chem
    suffix=path.suffix.lower();text=path.read_text(errors='replace')
    if suffix=='.mol2':molecule=Chem.MolFromMol2Block(text,sanitize=False,removeHs=False)
    elif suffix in ('.pdb','.pdbqt'):molecule=Chem.MolFromPDBBlock(text,sanitize=False,removeHs=False)
    elif suffix in ('.sdf','.mol'):molecule=Chem.MolFromMolBlock(text,sanitize=False,removeHs=False)
    else:molecule=None
    if molecule is None:raise ValueError('Não foi possível obter o SMILES da conformação molecular.')
    return Chem.MolToSmiles(molecule,canonical=True)


def binding_center(prepared, record):
    import pandas as pd
    centers=pd.read_csv(Path(prepared)/'centers.csv')
    native=f'{record[0]}_{record[1]}_{record[2]}{record[3]}'
    legacy=f'{record[0]}_{record[1]}_{record[2]}_{record[3]}'
    values=centers[native if native in centers else legacy].tolist()
    if len(values)!=3 or not all(math.isfinite(float(v)) for v in values):
        raise ValueError('Centro do sítio de docking ausente ou inválido.')
    return list(map(float,values))


def center_mol2(path, center):
    """Place a newly generated ligand in the selected site, retaining charges/types."""
    lines=Path(path).read_text().splitlines(keepends=True);atoms=[];active=False
    for i,line in enumerate(lines):
        if line.startswith('@<TRIPOS>'):active=line.strip()=='@<TRIPOS>ATOM';continue
        if active and line.strip():atoms.append((i,line.split()))
    if not atoms:raise ValueError('O ligante MOL2 não contém átomos.')
    centroid=[sum(float(a[1][k]) for a in atoms)/len(atoms) for k in (2,3,4)]
    for i,fields in atoms:
        fields[2:5]=[f'{float(fields[k+2])+center[k]-centroid[k]:.4f}' for k in range(3)]
        lines[i]=' '.join(fields)+'\n'
    Path(path).write_text(''.join(lines))


def prepare_ligands(dataset, destination, format, ph=7.4, charge_type='gas', center=None, preparation_options=None):
    """Prepare through Chimera, then place/export that same conformation."""
    from copy import deepcopy
    from .docking_preparation import prepare_candidates
    from .calculation_cache import copy_artifact
    from .ligand_cache import validate_prepared_ligand
    from .preparation_failures import CURRENT_REPORT,PreparationFailures
    dataset,destination=Path(dataset),Path(destination)
    destination.mkdir(parents=True,exist_ok=True)
    config=deepcopy(preparation_options or {})
    config.setdefault('ligand',{}).setdefault('charge_type',charge_type)
    from .redocking_config import chimera_preparation
    config=chimera_preparation(config)
    report=CURRENT_REPORT.get() or PreparationFailures()
    input_codes={row['molecule_chembl_id'] for row in read_compounds(dataset)}
    token=CURRENT_REPORT.set(report)
    try:dataset=prepare_candidates(dataset,destination,config,ph,'vina' if format=='pdbqt' else 'dock6')
    finally:CURRENT_REPORT.reset(token)
    ready_codes={row['molecule_chembl_id'] for row in read_compounds(dataset)}
    for code in input_codes-ready_codes:
        if re.fullmatch(r'[A-Za-z0-9_.+-]{1,100}',code) and '..' not in code:
            (destination/(code+'.lig.'+format)).unlink(missing_ok=True)
    outputs=[]
    for row_number,row in enumerate(read_compounds(dataset),2):
        owned=[]
        with report.compound(dataset,row_number,row,destination,owned):
            code=row['molecule_chembl_id']
            if not re.fullmatch(r'[A-Za-z0-9_.+-]{1,100}',code) or '..' in code:
                raise ValueError('Código molecular inválido para o docking.')
            prepared=row.get('prepared_'+format)
            if not prepared:raise ValueError('A saída de preparação não inclui o formato solicitado pelo docking.')
            source=Path(prepared)
            if not source.is_absolute():source=dataset.parent/source
            validate_prepared_ligand(source,format)
            output=destination/(code+'.lig.'+format);owned.append(output)
            if source.resolve()!=output.resolve():copy_artifact(source,output)
            if format=='mol2' and center is not None and row.get('prepared_origin') in ('smiles','library'):center_mol2(output,center)
            outputs.append(output)
    report.write(destination)
    return outputs


def input_records(selected, available):
    """Keep identities from result tables when individual poses are selected."""
    selected=list(map(Path,selected))
    allowed={Path(p).resolve() for p in available}
    metadata={}
    def table_rows(path):
        rows=read_compounds(path)
        for row in rows:
            for key in ('conformer_file','pose_file','vina_pose','dock6_pose','gnina_pose','prepared_pdbqt','prepared_mol2'):
                pose=row.get(key)
                if not pose:continue
                resolved=(Path(pose) if Path(pose).is_absolute() else Path(path).parent/pose).resolve()
                if resolved not in allowed:raise ValueError('A conformação não pertence aos arquivos autorizados da entrada.')
                row[key]=str(resolved)
        return rows
    from .input_validation import columns
    # CSV inputs already carry their identities. Auxiliary tables are needed
    # only when resolving standalone poses, never for unrelated CSV inputs.
    if any(path.suffix.lower()!='.csv' for path in selected):
        for path in available:
            if Path(path).suffix.lower()=='.csv' and {'molecule_chembl_id','canonical_smiles'}<=columns(path):
                rows=read_compounds(path)
                for row in rows:
                    for key in ('conformer_file','pose_file','vina_pose','dock6_pose','gnina_pose','prepared_pdbqt','prepared_mol2'):
                        pose=row.get(key)
                        if not pose:continue
                        resolved=(Path(pose) if Path(pose).is_absolute() else Path(path).parent/pose).resolve()
                        if resolved not in allowed:raise ValueError('A conformação não pertence aos arquivos autorizados da entrada.')
                        metadata[resolved]=dict(row,conformer_file=str(resolved))
    result=[]
    for path in map(Path,selected):
        if path.suffix=='.csv':result.extend(table_rows(path));continue
        if path.resolve() in metadata:
            result.append(dict(metadata[path.resolve()]));continue
        output=subprocess.run(['obabel','-i'+path.suffix[1:],str(path),'-ocan'],capture_output=True,text=True)
        if output.returncode or not output.stdout.strip():raise ValueError('Estrutura molecular inválida: '+path.name)
        lines=output.stdout.strip().splitlines()
        for index,line in enumerate(lines,1):
            smiles,*name=line.split()
            code=path.name.removesuffix('_scored.mol2').removesuffix(path.suffix).removesuffix('.lig')
            if len(lines)>1:code=(name[0] if name and re.fullmatch(r'[A-Za-z0-9_+-]{1,100}',name[0]) else code+'_'+str(index))
            result.append(dict(molecule_chembl_id=code,canonical_smiles=smiles,conformer_file=str(path.resolve()),conformer_index=index))
    return result


def score_input_records(selected, available, engine):
    """Scores define consensus inputs; visualization files are optional metadata."""
    allowed={Path(p).resolve() for p in available}
    rows=[]
    for path in map(Path,selected):
        if path.suffix.lower()=='.csv':
            records=read_compounds(path)
        else:
            code=path.name.removesuffix('_scored.mol2').removesuffix('.pdbqt').removesuffix('.lig')
            records=[dict(molecule_chembl_id=code,canonical_smiles=structure_smiles(path),
                          score=score(path,engine),conformer_file=str(path.resolve()))]
        for record in records:
            row=dict(record)
            if row.get('engine') and row['engine']!=engine:
                raise ValueError('Resultado de docking incompatível com o motor selecionado.')
            if not row.get('molecule_chembl_id'):raise ValueError('Código do composto ausente no resultado.')
            try:value=float(row['score'])
            except (KeyError,ValueError,TypeError):raise ValueError('Score ausente ou inválido no resultado: '+engine) from None
            if not math.isfinite(value):raise ValueError('Score não finito no resultado: '+engine)
            row.update(engine=engine,score=value)
            row.setdefault('canonical_smiles','');row.setdefault('receptor_id','')
            for field in ('conformer_file','pose_file','prepared_pdbqt','prepared_mol2','receptor_file','reference_file','footprint_file'):
                value=row.get(field)
                if not value:continue
                file=(Path(value) if Path(value).is_absolute() else path.parent/value).resolve()
                if file in allowed and file.is_file():row[field]=str(file)
                else:row.pop(field,None)
            rows.append(row)
    return rows


def copy_input_records(rows, destination):
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=True)
    result=[]
    for index,row in enumerate(rows):
        row=dict(row)
        for key in ('conformer_file','pose_file','prepared_pdbqt','prepared_mol2'):
            if not row.get(key):continue
            source=Path(row[key]);pose=destination/'poses'/f'{index}_{key}{source.suffix}'
            pose.parent.mkdir(parents=True,exist_ok=True);copy_out(source,pose)
            # Absolute project-scoped paths survive quality-input snapshots.
            row[key]=str(pose.resolve())
        result.append(row)
    fields=list(dict.fromkeys(k for row in result for k in row)) or [
        'molecule_chembl_id','canonical_smiles','receptor_id','engine','score','conformer_file']
    write_csv(destination/'compounds.csv',result,fields)
    return destination/'compounds.csv'


def score(path, engine):
    if engine=='gnina':
        # A GNINA pose file carries three metrics, and only one of them is
        # directionally and dimensionally comparable to what Vina and DOCK6
        # write: the empirical affinity, in kcal/mol, smaller being better. A
        # campaign that ranked by a CNN metric says so in its own table, which
        # names the metric it ranked; this function reads a bare pose file,
        # where no such statement exists, so it reads the comparable number
        # rather than guessing which network the reader had in mind.
        from .gnina_engine import pose_metrics
        values=[pose['minimizedAffinity'] for pose in pose_metrics(path) if 'minimizedAffinity' in pose]
        if not values:raise ValueError('Score ausente no resultado: minimizedAffinity')
        return min(values)
    label='REMARK VINA RESULT' if engine=='vina' else 'Grid_Score'
    match=re.search(re.escape(label)+r':\s*(\S+)',Path(path).read_text())
    if not match:raise ValueError('Score ausente no resultado: '+label)
    value=float(match.group(1))
    if not math.isfinite(value):raise ValueError('Score não finito no resultado: '+label)
    return value


def best_vina_model(path):
    """Return the lowest-energy model index, retaining its original coordinates."""
    best=None;index=0
    for line in Path(path).read_text().splitlines():
        if line.startswith('MODEL '):index+=1
        if line.startswith('REMARK VINA RESULT:'):
            try:value=float(line.split(':',1)[1].split()[0])
            except (ValueError,IndexError):raise ValueError('Score Vina inválido: '+str(path)) from None
            if not math.isfinite(value):raise ValueError('Score Vina não finito: '+str(path))
            if best is None or value<best[1]:best=(index or 1,value)
    if best is None:raise ValueError('A conformação Vina não contém um score: '+str(path))
    return best


def write_results(engine, poses, dataset, records, output, prepared=None):
    """Retain input SMILES/IDs and link to the actual docked pose, not a new conformer."""
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    compounds=read_compounds(dataset);rows=[]
    by_code={row['molecule_chembl_id']:row for row in compounds}
    for pose in sorted(map(Path,poses)):
        name=pose.name.removesuffix('_scored.mol2').removesuffix('.pdbqt').removesuffix('.lig')
        suffixes=[name]+[name[index+1:] for index,character in enumerate(name) if character=='_']
        candidates=[by_code[code] for code in suffixes if code in by_code]
        if not candidates:continue
        row=max(candidates,key=lambda r:len(r['molecule_chembl_id']))
        matches=[r for r in records if name.startswith(f'{r[0]}_{r[1]}_{r[2]}{r[3]}_') or name.startswith(f'{r[0]}_{r[3]}_')]
        record=matches[0] if matches else records[0] if len(records)==1 else None
        if record is None:raise ValueError('A pose não identifica um receptor único: '+pose.name)
        rows.append(dict(molecule_chembl_id=row['molecule_chembl_id'],canonical_smiles=row['canonical_smiles'],
                         receptor_id=f'{record[0]}_{record[3]}',engine=engine,score=score(pose,engine),
                         conformer_file=pose.resolve().relative_to(output.resolve()).as_posix()))
        if engine=='dock6' and row.get('engine')=='vina':
            rows[-1].update(vina_input_score=float(row['score']),
                            vina_input_model=int(row.get('conformer_index') or 1))
    if prepared is not None:
        attach_receptor_context(rows,records,prepared,output,engine)
    if not rows:raise ValueError('O docking não produziu conformações com scores válidos.')
    write_csv(output/RESULT_FILE,rows,list(dict.fromkeys(k for row in rows for k in row)))
    return rows


def attach_receptor_context(rows, records, prepared, output, engine):
    """Copy each row's receptor and native reference beside the results.

    One implementation for every engine: a result is only readable later if the
    receptor it was docked against travels with it, and a third engine that
    copied its own files would be one more place for that to drift.
    """
    prepared=Path(prepared);output=Path(output)
    context=output/'receptors';context.mkdir(parents=True,exist_ok=True)
    copied={}
    for row in rows:
        rid=row['receptor_id']
        source=next((prepared/(rid+suffix) for suffix in ('.noH.pdb','.dockprep.pdbqt','.dockprep.mol2') if (prepared/(rid+suffix)).is_file()),None)
        if source:
            target=context/source.name
            if source not in copied:copy_out(source,target);copied[source]=target
            row['receptor_file']=target.relative_to(output).as_posix()
        record=next(r for r in records if f'{r[0]}_{r[3]}'==rid)
        reference=prepared/f'{record[0]}_{record[1]}_{record[2]}{record[3]}.lig.pdb'
        if reference.is_file():
            target=context/reference.name
            if reference not in copied:copy_out(reference,target);copied[reference]=target
            row['reference_file']=target.relative_to(output).as_posix()
        if engine=='dock6':
            pdf=output/'Dock6/footprint/plots'/(row['molecule_chembl_id']+'.pdf')
            if pdf.is_file():
                row['footprint_file']=pdf.relative_to(output).as_posix()
                row['footprint_origin']='docked_pose'
    return rows


def write_csv(path, rows, fields=None):
    fields=fields or list(rows[0])
    with Path(path).open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader();writer.writerows(rows)


def read_results(directory, engine):
    directory=Path(directory);rows=[]
    tables=result_tables(directory.rglob(RESULT_FILE))
    for path in tables:
        for row in read_compounds(path):
            if row.get('engine') and row['engine']!=engine:continue
            row['engine']=engine
            if row.get('conformer_file'):
                pose=Path(row['conformer_file'])
                row['conformer_file']=str(pose if pose.is_absolute() else path.parent/pose)
            row.setdefault('canonical_smiles','');row.setdefault('receptor_id','')
            for field in ('receptor_file','reference_file','footprint_file'):
                if row.get(field):
                    target=Path(row[field]);row[field]=str(target if target.is_absolute() else path.parent/target)
            value=float(row['score'])
            if not math.isfinite(value):raise ValueError('Score não finito no resultado: '+engine)
            row['score']=value;rows.append(row)
    if tables:return rows
    # Compatibility with completed results supplied as individual pose files.
    pattern='*.pdbqt' if engine=='vina' else '*.lig.sdf' if engine=='gnina' else '*_scored.mol2'
    for path in sorted(directory.rglob(pattern)):
        code=path.name.removesuffix('_scored.mol2').removesuffix('.pdbqt').removesuffix('.sdf').removesuffix('.lig')
        rows.append(dict(molecule_chembl_id=code,canonical_smiles=structure_smiles(path),receptor_id='',engine=engine,
                         score=score(path,engine),conformer_file=str(path)))
    return rows


def consensus_rows(vina, dock6, weight=1.):
    def best(rows):
        result={}
        for row in rows:
            key=(row['receptor_id'],row['molecule_chembl_id'])
            if key not in result or row['score']<result[key]['score']:result[key]=row
        return result
    first,second=best(vina),best(dock6);rows=[]
    for key in sorted(first.keys() & second.keys()):
        a,b=first[key],second[key]
        if a['canonical_smiles'] and b['canonical_smiles']:
            from rdkit import Chem
            if Chem.MolToSmiles(mol_from_smiles(a['canonical_smiles']))!=Chem.MolToSmiles(mol_from_smiles(b['canonical_smiles'])):
                raise ValueError('O mesmo código molecular identifica estruturas diferentes: '+key[1])
        rows.append(dict(molecule_chembl_id=key[1],molecule=key[1],canonical_smiles=a['canonical_smiles'] or b['canonical_smiles'],
                         receptor_id=key[0],vina=a['score'],dock6=b['score']))
        for field,source in (('vina_pose',a),('dock6_pose',b)):
            if source.get('conformer_file'):rows[-1][field]=source['conformer_file']
        for engine,source in (('vina',a),('dock6',b)):
            for field in ('receptor_file','reference_file'):
                if source.get(field):rows[-1][engine+'_'+field]=source[field]
        for field in ('footprint_file','footprint_origin'):
            if b.get(field):rows[-1][field]=b[field]
    return rows
