"""Mode A against the real engine, through the platform's own wrapper."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, sys.argv[3] if len(sys.argv) > 3 else str(Path(__file__).resolve().parents[0]))
from wrappers.gnina import rescore_poses, REPORT, SUMMARY, HARDWARE

SUBSET = Path(sys.argv[1]); OUT = Path(sys.argv[2])
records = json.loads((SUBSET/'pose_inputs.json').read_text())
print('hardware declarado pelo wrapper:', HARDWARE)
started = time.time()
answer = rescore_poses(str(SUBSET), str(OUT), target='Alzheimer', pose_inputs=records,
                       ranking_metric='CNNaffinity', cnn_scoring='rescore')
elapsed = time.time()-started
print('tempo total: %.1f s para %d poses (%.2f s por pose)' % (elapsed, len(records), elapsed/len(records)))
print('retorno:', json.dumps(answer, indent=1, ensure_ascii=False)[:600] if isinstance(answer, dict) else answer)
