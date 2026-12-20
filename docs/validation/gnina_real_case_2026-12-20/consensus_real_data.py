"""Partial real-case check of the generalized consensus, read-only.

Takes the Vina and DOCK6 tables of a real campaign as arguments and compares
the published two-engine spelling with the general N-source function. Writes
nothing anywhere near the project.
"""
import csv
import json
import sys
import time
from pathlib import Path

# Run it as: python -I consensus_real_data.py VINA_TABLE DOCK6_TABLE [SRC_ROOT]
sys.path.insert(0, sys.argv[3] if len(sys.argv) > 3 else str(Path(__file__).resolve().parents[3]/'src'))
from biomolexplorer.consensus_model import (ASCENDING, DESCENDING, POSE_ORDER, Source,
                                            consensus_rows, ranked_consensus)


def read(path):
    with open(path, encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


vina_rows, dock6_rows = read(sys.argv[1]), read(sys.argv[2])
report = {'vina_rows': len(vina_rows), 'dock6_rows': len(dock6_rows),
          'vina_targets': sorted({r['receptor_id'] for r in vina_rows}),
          'dock6_targets': sorted({r['receptor_id'] for r in dock6_rows}),
          'vina_compounds': len({r['molecule_chembl_id'] for r in vina_rows}),
          'dock6_compounds': len({r['molecule_chembl_id'] for r in dock6_rows})}

start = time.monotonic()
published = consensus_rows(vina_rows, dock6_rows)
report['published_seconds'] = round(time.monotonic()-start, 2)
report['published_rows'] = len(published)

start = time.monotonic()
general = ranked_consensus([Source('vina', vina_rows), Source('dock6', dock6_rows)],
                           pose_order=POSE_ORDER)
report['general_seconds'] = round(time.monotonic()-start, 2)
report['identical_rows'] = published == general
report['identical_column_order'] = [list(r) for r in published] == [list(r) for r in general]

# With two sources, min(2, S) is 2, so any-two must be the same table as all.
any_two = ranked_consensus([Source('vina', vina_rows), Source('dock6', dock6_rows)],
                           pairing='any-two', pose_order=POSE_ORDER)
report['any_two_identical'] = any_two == published

# A descending source fed the negated scores must rank exactly as the ascending
# original: the same real numbers, read from the other end.
flipped = [dict(r, score=-float(r['score'])) for r in vina_rows]
descending = ranked_consensus([Source('vina', flipped, DESCENDING),
                              Source('dock6', dock6_rows)], pose_order=POSE_ORDER)
report['descending_factors_match'] = ([round(r['vina'], 12) for r in descending]
                                      == [round(r['vina'], 12) for r in published])
report['descending_consensus_match'] = ([round(r['consensus'], 12) for r in descending]
                                        == [round(r['consensus'], 12) for r in published])

# Three sources on real numbers. The third is the Vina score of the pose DOCK6
# started from, which this table already carries: it is NOT independent
# evidence of Vina, and the point here is only that the N-source path runs on
# real data and that a correlated source visibly shifts the ranking.
third = [dict(r, score=float(r['vina_input_score'])) for r in dock6_rows
         if r.get('vina_input_score') not in (None, '')]
report['third_source_rows'] = len(third)
if third:
    trio = ranked_consensus([Source('vina', vina_rows), Source('dock6', dock6_rows),
                             Source('vina_input', third, ASCENDING)], pose_order=POSE_ORDER)
    without_order = ranked_consensus([Source('vina', vina_rows), Source('dock6', dock6_rows)])
    report['footprint_moves_without_pose_order'] = sum(
        a.get('footprint_file') != b.get('footprint_file')
        for a, b in zip(published, without_order))
    report['trio_rows'] = len(trio)
    report['trio_columns'] = sorted(k for k in trio[0] if not k.endswith('_pose'))
    top_pair = [r['molecule_chembl_id'] for r in published[:10]]
    top_trio = [r['molecule_chembl_id'] for r in trio[:10]]
    report['top10_pair'] = top_pair
    report['top10_trio'] = top_trio
    report['top10_overlap'] = len(set(top_pair) & set(top_trio))
    report['pair_consensus_top'] = round(published[0]['consensus'], 10)
    report['trio_consensus_top'] = round(trio[0]['consensus'], 10)
    report['pair_coverage_top'] = [published[0]['vina_target_coverage'],
                                   published[0]['dock6_target_coverage']]

print(json.dumps(report, indent=1, ensure_ascii=False))
