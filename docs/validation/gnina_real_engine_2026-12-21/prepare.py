"""Copy a real subset out of the campaign, read-only at the source."""
import csv, json, shutil, sys
from pathlib import Path

ARTIFACTS = Path(sys.argv[1])          # pasta de artefatos da campanha Vina
OUT = Path(sys.argv[2])                # destino no scratchpad
PER_TARGET = int(sys.argv[3])

rows = list(csv.DictReader((ARTIFACTS/'docking_results.csv').open(encoding='utf-8-sig', newline='')))
by_target = {}
for row in rows:
    by_target.setdefault(row['receptor_id'], []).append(row)

# Os melhores por alvo: são os que uma campanha de fato reavaliaria.
chosen = []
for target, items in sorted(by_target.items()):
    items.sort(key=lambda r: float(r['score']))
    chosen += items[:PER_TARGET]

poses = OUT/'poses'; receptors = OUT/'receptors'
poses.mkdir(parents=True, exist_ok=True); receptors.mkdir(parents=True, exist_ok=True)
records, missing = [], []
for index, row in enumerate(chosen):
    pose = ARTIFACTS/row['conformer_file']
    receptor = ARTIFACTS/row['receptor_file']
    if not pose.is_file() or not receptor.is_file():
        missing.append((row['molecule_chembl_id'], row['receptor_id'])); continue
    local_pose = poses/pose.name
    local_receptor = receptors/receptor.name
    if not local_pose.exists(): shutil.copy2(pose, local_pose)
    if not local_receptor.exists(): shutil.copy2(receptor, local_receptor)
    records.append({'pose': str(local_pose), 'receptor': str(local_receptor),
                    'pose_id': pose.stem, 'receptor_id': row['receptor_id'],
                    'compound_id': row['molecule_chembl_id'], 'ligand_id': 'LIG',
                    'engine': row['engine'], 'score': row['score'],
                    'table': str(ARTIFACTS/'docking_results.csv'), 'row': index,
                    'resolved_by': 'binding'})
(OUT/'pose_inputs.json').write_text(json.dumps(records, indent=1))
print('poses copiadas:', len(records), '| ausentes:', len(missing))
print('alvos:', sorted({r['receptor_id'] for r in records}))
print('tamanho do subconjunto:', round(sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file())/1e6, 1), 'MB')
