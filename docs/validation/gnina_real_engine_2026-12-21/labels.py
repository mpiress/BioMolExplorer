"""Item 2: the four metric labels, read from the engine and from the parser.

The labels in this project were taken from GNINA's source, never from an
observed run. This puts the two side by side on one real campaign pose.
"""
import json, subprocess, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from biomolexplorer.gnina_engine import readable_ligand, score_metrics, score_command, SCORE_LABELS, OPTIONAL

ENGINE, RECEPTOR, POSE = sys.argv[2], sys.argv[3], sys.argv[4]
import tempfile
with tempfile.TemporaryDirectory() as staging:
    ligand = readable_ligand(POSE, 1, staging)
    command = [str(part) for part in score_command(ENGINE, RECEPTOR, ligand, cnn_scoring='rescore')]
    print('comando:', ' '.join(command))
    raw = subprocess.run(command, capture_output=True, text=True, check=True).stdout
    print('=== saída bruta do motor ===')
    print(''.join(line+'\n' for line in raw.splitlines() if ':' in line and not line.startswith('Using')))
    print('=== o que o parser leu ===')
    print(json.dumps(score_metrics(raw), indent=1))
    print('=== rótulos que o projeto procura ===')
    print(json.dumps(SCORE_LABELS, indent=1), '| opcionais:', OPTIONAL)
