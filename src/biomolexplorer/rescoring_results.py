"""Authorized reading of a GNINA rescoring report for the results view.

The block already publishes everything the view needs: ``gnina_rescoring.csv``
with one row per evaluated pose and ``gnina_rescoring.json`` with the counts,
the metric that ordered them and the engine that produced them.  This reader
turns both into the table the interface renders, and resolves each pose to the
copy the block published, so the complex can be opened without reaching into
the run directory of the docking block that produced it.

Two columns of this report decide what the view may promise.  ``source_engine``
and ``source_score`` carry the number the producing engine wrote, which this
block never replaces: the reader sees both readings on one line or the block's
purpose is lost.  ``conformer_index`` names which conformation of a multi-model
file was scored, and it travels with the pose into the 3D scene, so the
geometry on screen is the geometry the metrics beside it describe.
"""
import csv
import json
from pathlib import Path

from .result_files import ResultFiles
from .workspace import AccessDenied

REPORT = 'gnina_rescoring.csv'
SUMMARY = 'gnina_rescoring.json'
MAX_REPORT_BYTES = 64 * 1024 * 1024
MAX_ROWS = 20000
# The network's metrics, in the order the detail panel reads them. The unit is
# empty where the quantity has none: a CNN score is a probability-like number
# and saying 'kcal/mol' beside it would be a unit this engine never reported.
METRIC_FIELDS = ('CNNscore','CNNaffinity','minimizedAffinity','CNNvariance','intramolecular_energy')
NUMERIC = ('source_score','ranking_score')+METRIC_FIELDS
INTEGER = ('source_row','conformer_index','conformers_in_file')
TEXT = ('pose_id','receptor_id','ligand_id','compound_id','source_engine','source_table',
        'resolved_by','ranking_metric','ranking_direction','method','gnina_version',
        'cnn_scoring','cnn_model','hardware','pose_coordinates','status','error')


def number(value):
    try:
        result = float(value)
    except (TypeError,ValueError):
        return None
    return result if result == result and abs(result) != float('inf') else None


def integer(value):
    value = number(value)
    return int(value) if value is not None else None


class GninaRescoringResults:
    """Report of one GNINA rescoring block, read with the project's authorization."""

    def __init__(self, store):
        self.store = store
        self.results = ResultFiles(store)

    def stage(self, token, pid, rid, sid):
        stage = self.results.stage(token,pid,rid,sid)
        if stage['operation'] != 'gnina_rescoring':
            raise AccessDenied('Resultados de reavaliação com GNINA indisponíveis.')
        return stage

    def _published(self, stage):
        """Poses and receptors this block copied next to its report."""
        published = {}
        for name in stage.get('artifacts',[]):
            path = Path(name)
            if path.parent.name in ('poses','receptors'):
                published.setdefault((path.parent.name,path.name),str(path))
        return published

    def _locate(self, pid, published, kind, *candidates):
        """Prefer the copy this block published; keep the original otherwise."""
        names = [value for value in candidates if value]
        for candidate in [published.get((kind,Path(value).name)) for value in names]+names:
            if not candidate:
                continue
            try:
                path = self.store.scoped_path(pid,candidate)
            except Exception:                           # noqa: BLE001 - outside the project
                continue
            if path.is_file():
                return str(path)
        return None

    def report(self, token, pid, rid, sid):
        """Summary, rescored poses and the metric that ordered them."""
        stage = self.stage(token,pid,rid,sid)
        published = self._published(stage)
        summary, rows, truncated = {}, [], False
        for name in stage.get('artifacts',[]):
            path = self.store.scoped_path(pid,name)
            if path.name == SUMMARY:
                try:
                    summary = json.loads(self.store.read_file(token,pid,str(path),MAX_REPORT_BYTES).decode('utf-8'))
                except (ValueError,UnicodeDecodeError):
                    summary = {}
            elif path.name == REPORT:
                data = self.store.read_file(token,pid,str(path),MAX_REPORT_BYTES+1)
                truncated = len(data) > MAX_REPORT_BYTES
                for record in csv.DictReader(data[:MAX_REPORT_BYTES].decode('utf-8-sig',errors='replace').splitlines()):
                    if len(rows) >= MAX_ROWS:
                        truncated = True
                        break
                    rows.append(self._row(pid,published,record,len(rows)))
        if not isinstance(summary,dict):
            summary = {}
        # The wrapper already ordered the file by the ranking metric; failures
        # come first here for the same reason rejected poses do in the
        # validation table: they are the rows that need a decision.
        rows.sort(key=lambda row:(row['status'] != 'failed',row['order']))
        metrics = summary.get('metrics') if isinstance(summary.get('metrics'),dict) else {}
        return dict(summary=summary,rows=rows,truncated=truncated,metrics=metrics,
                    counts=dict(total=len(rows),
                                scored=sum(1 for row in rows if row['status'] == 'scored'),
                                failed=sum(1 for row in rows if row['status'] == 'failed'),
                                without_receptor=sum(1 for row in rows if not row['receptor_path'])))

    def _row(self, pid, published, record, order):
        row = {key:(record.get(key) or '').strip() for key in TEXT}
        row.update({key:number(record.get(key)) for key in NUMERIC})
        row.update({key:integer(record.get(key)) for key in INTEGER})
        row['order'] = order
        row['compound_id'] = row['compound_id'] or row['ligand_id']
        # The published copy is the one the block owns; the original is kept as
        # a fallback for a report read before the copy was made.
        row['pose_path'] = self._locate(pid,published,'poses',
                                        record.get('published_pose_file'),record.get('pose_file'))
        row['receptor_path'] = self._locate(pid,published,'receptors',record.get('receptor_file'))
        return row
