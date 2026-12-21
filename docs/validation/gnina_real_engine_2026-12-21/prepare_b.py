"""A read-only Mode B subset: one receptor, a few compounds, from the live campaign."""
import csv, shutil, sys
from pathlib import Path
SRC = Path(sys.argv[1]); DST = Path(sys.argv[2]); N = int(sys.argv[3])
WANT = set(sys.argv[4].split(',')) if len(sys.argv) > 4 else set()
struct = DST/'base_input_path'/'Estruturas'; prepared = struct/'Prepared'
prepared.mkdir(parents=True, exist_ok=True); (DST/'base_selected_mols').mkdir(parents=True, exist_ok=True)
for name in ('2QMG_A.dockprep.pdbqt', '2QMG_A.dockprep.mol2', '2QMG_A.noH.pdb',
             '2QMG_A.complex.pdb', 'centers.csv'):
    shutil.copy2(SRC/'base_input_path'/'Estruturas'/'Prepared'/name, prepared/name)
rows = list(csv.DictReader((SRC/'base_input_path'/'Estruturas'/'pdb_codes.csv').open()))
keep = [r for r in rows if r['PDB_CODE'] == '2QMG']
with (struct/'pdb_codes.csv').open('w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(keep)
with (SRC/'base_selected_mols'/'compounds.csv').open() as fh:
    reader = csv.DictReader(fh); fields = list(reader.fieldnames)
    chosen = []
    for row in reader:
        if WANT and row['molecule_chembl_id'] not in WANT:
            continue
        if row.get('canonical_smiles'):
            chosen.append(row)
        if len(chosen) >= N:
            break
with (DST/'base_selected_mols'/'compounds.csv').open('w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(chosen)
print('receptor: 2QMG_A | compostos: %d' % len(chosen))
print('ids:', ', '.join(r['molecule_chembl_id'] for r in chosen))
