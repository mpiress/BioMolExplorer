"""Mode B against the real engine, through the platform's own wrapper."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from wrappers.gnina_docking import perform_docking_gnina

SUBSET = Path(sys.argv[2]); OUT = Path(sys.argv[3]); GPU = sys.argv[4] == 'gpu'
EXH = int(sys.argv[5]) if len(sys.argv) > 5 else 8
started = time.time()
answer = perform_docking_gnina(str(SUBSET/'base_input_path'), 'Estruturas', str(OUT),
                               str(SUBSET/'base_selected_mols'), 'compounds',
                               exhaustiveness=EXH, num_modes=5, seed=42,
                               use_gpu=GPU, cnn_scoring='rescore', ranking_metric='CNNaffinity')
elapsed = time.time()-started
print('DISPOSITIVO=%s EXAUSTIVIDADE=%d TEMPO=%.1f' % ('gpu' if GPU else 'cpu', EXH, elapsed))
print(json.dumps(answer, indent=1, ensure_ascii=False)[:1200] if isinstance(answer, dict) else answer)
