"""A three-engine consensus on real tables, through the platform's own wrapper."""
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from wrappers.docking import generate_consensus

OUT = Path(sys.argv[2]); VINA, DOCK6, GNINA = sys.argv[3], sys.argv[4], sys.argv[5]
answer = generate_consensus(None, str(OUT), 'Estruturas', repulsion_weight=1.0,
                            base_vina_path=VINA, base_dock6_path=DOCK6, base_gnina_path=GNINA,
                            pairing=sys.argv[6] if len(sys.argv) > 6 else 'all',
                            pose_order=sys.argv[7].split(',') if len(sys.argv) > 7 else None)
print(json.dumps(answer, ensure_ascii=False, indent=1) if isinstance(answer, dict) else answer)
report = OUT/'consensus_report.json'
print('relatorio:', report.read_text()[:500] if report.is_file() else '(nenhum)')
