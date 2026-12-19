"""Scale-free ECR relevance with conservative therapeutic-target aggregation.

Raw energies are never compared across engines or receptors. The multi-target
geometric aggregation is a breadth policy, not a calibrated binding probability.

The model takes any number of ranking sources. A source is a named stream of
scored observations with a declared ranking direction; nothing here assumes how
many there are, which engine produced them, or that a score means energy. What
is assumed is that within one source a score orders candidates, which is why
only ranks cross the boundary between sources.

Two sources with ascending scores reproduce the published two-engine result
exactly, column by column: `consensus_rows(vina, dock6)` remains the spelling
for that case, and the generalization is a wider door to the same mathematics,
not a new formulation.
"""
import json
import math
from collections import defaultdict

MODEL = 'target-balanced-ecr-v1'
TAU = 0.1

# Lower score is better (docking energies), or higher score is better (a CNN
# score of pose quality). The direction belongs to the source, not to the model.
ASCENDING = 'ascending'
DESCENDING = 'descending'
DIRECTIONS = (ASCENDING, DESCENDING)

# How many sources must observe a compound for it to earn a row.
#
# 'all' is the published policy: a compound unobserved by any one source has no
# row at all. 'any-two' keeps a compound seen by at least two sources, so that
# an engine absent from part of a campaign does not erase the evidence of the
# others; its own factor is then the worst possible rather than an imputed one.
# No policy invents a score: absence is always penalized, never filled in.
PAIRINGS = ('all', 'any-two')

# Which source's pose speaks for a row, in order of precedence.
#
# A consensus row cites one pose, and until now that choice was implicit: the
# exporter wrote `dock6_pose or vina_pose` and the footprint silently followed
# DOCK6. With a third source there is no implicit answer left, so the order is
# declared. The published pair keeps its historical precedence.
POSE_ORDER = ('dock6', 'vina')


class Source:
    """One named stream of scored observations, with its ranking direction."""

    def __init__(self, name, records, direction=ASCENDING):
        if not isinstance(name, str) or not name:
            raise ValueError('Consenso: fonte de ranqueamento sem nome.')
        if direction not in DIRECTIONS:
            raise ValueError('Consenso: direção de ordenação desconhecida para '+name)
        self.name = name
        self.records = records
        self.direction = direction

    def orient(self, value):
        """Map this source's score onto a scale where smaller is better."""
        return value if self.direction == ASCENDING else -value


def declared_sources(sources):
    """Accept a mapping, a sequence of pairs, or Source objects, in order."""
    if hasattr(sources, 'items'):
        sources = list(sources.items())
    declared = []
    for item in sources:
        declared.append(item if isinstance(item, Source) else Source(*item))
    names = [source.name for source in declared]
    if len(set(names)) != len(names):
        raise ValueError('Consenso: duas fontes de ranqueamento com o mesmo nome.')
    if not declared:
        raise ValueError('Consenso: nenhuma fonte de ranqueamento.')
    return declared


def pose_names(names, pose_order=None):
    """The declared precedence, restricted to the sources actually present.

    An order that names a source nobody declared is a configuration mistake and
    says so; sources left out of the order keep their declaration order, behind
    the ones named, so a partial order is still a complete answer.
    """
    if pose_order is None:
        return tuple(names)
    unknown = [name for name in pose_order if name not in names]
    if unknown:
        raise ValueError('Consenso: ordem de pose cita fonte ausente: '+', '.join(unknown))
    return tuple(dict.fromkeys(list(pose_order)+list(names)))


def consensus_rows(vina, dock6, weight=1.):
    """The published two-engine spelling; weight remains a legacy no-op.

    Kept because stored tables, saved projects and the regression fixtures all
    speak it. It is `ranked_consensus` with two ascending sources.
    """
    return ranked_consensus([Source('vina', vina), Source('dock6', dock6)], weight,
                            pose_order=POSE_ORDER)


def ranked_consensus(sources, weight=1., *, pairing='all', pose_order=None):
    """One row per qualifying compound; weight remains a legacy no-op argument.

    Require the coverage the pairing policy asks for, retain partial coverage
    explicitly, and penalize absent observations rather than imputing scores.
    """
    from .molecular_parsing import mol_from_smiles
    from rdkit import Chem
    from .progress import report_progress

    sources = declared_sources(sources)
    if pairing not in PAIRINGS:
        raise ValueError('Consenso: política de pareamento desconhecida.')
    names = [source.name for source in sources]
    precedence = pose_names(names, pose_order)
    best = {name: {} for name in names}
    structures = {}
    canonical = {}
    parsed = {}
    targets = set()
    for source in sources:
        for original in source.records:
            row = dict(original)
            code = str(row.get('molecule_chembl_id') or '').strip()
            target = str(row.get('receptor_id') or '').strip()
            if not code:
                raise ValueError('Consenso: código molecular vazio.')
            value = float(row['score'])
            if not math.isfinite(value):
                raise ValueError('Consenso: score não finito para '+code)
            smiles = row.get('canonical_smiles') or ''
            if smiles:
                if smiles not in parsed:
                    parsed[smiles] = Chem.MolToSmiles(mol_from_smiles(smiles), isomericSmiles=True)
                identity = parsed[smiles]
                if code in structures and structures[code] != identity:
                    raise ValueError('O mesmo código molecular identifica estruturas diferentes: '+code)
                structures[code] = identity
                canonical[code] = identity
            targets.add(target)
            row.update(score=value, receptor_id=target, molecule_chembl_id=code)
            key = (target, code)
            current = best[source.name].get(key)
            # Ties select the same structural reference independently of input order.
            if current is None or (source.orient(value), str(row.get('conformer_file', ''))) < (
                    source.orient(current['score']), str(current.get('conformer_file', ''))):
                best[source.name][key] = row

    observations = defaultdict(set)
    for name in names:
        for key in best[name]:
            observations[key].add(name)
    required = len(names) if pairing == 'all' else min(2, len(names))
    paired = {key for key, seen in observations.items() if len(seen) >= required}
    codes = sorted({code for target, code in paired})
    if not codes:
        return []
    targets = sorted(targets)
    report_progress(key='consensus.normalizing')
    ranks = {name: {} for name in names}
    for source in sources:
        groups = defaultdict(list)
        for (target, code), row in best[source.name].items():
            groups[target].append((source.orient(row['score']), code))
        for target, values in groups.items():
            values.sort()
            size = len(values)
            start = 0
            while start < size:
                stop = start+1
                while stop < size and values[stop][0] == values[start][0]:
                    stop += 1
                # Zero-based mean tie rank divided by N-1: best=0, worst=1.
                quantile = ((start+stop-1)/2)/max(size-1, 1)
                for _, code in values[start:stop]:
                    ranks[source.name][target, code] = quantile
                start = stop

    def relevance(name, target, code):
        """Breadth-weighted relevance of one observation; absent counts as worst."""
        quantile = ranks[name].get((target, code))
        return math.exp(-(1. if quantile is None else quantile)/TAU)

    rows = []
    for index, code in enumerate(codes):
        if index % 100 == 0:
            report_progress(key='consensus.aggregating',completed=index,total=len(codes))
        details = []
        factors = {}
        for name in names:
            observed = [ranks[name].get((target, code)) for target in targets]
            coverage = sum(q is not None for q in observed)/len(targets)
            # Geometric mean of exp(-q/tau), in log space; absent ranks=worst.
            factors[name] = coverage*math.exp(-math.fsum(q if q is not None else 1. for q in observed)/(len(targets)*TAU))
        for target in targets:
            detail = {'receptor_id': target}
            for name in names:
                source = best[name].get((target, code))
                q = ranks[name].get((target, code))
                detail[name+'_raw'] = source['score'] if source else None
                detail[name+'_rank_fraction'] = q
                detail[name+'_relevance'] = math.exp(-q/TAU) if q is not None else None
            details.append(detail)
        candidates = [target for target in targets if (target, code) in paired]
        representative = min(candidates, key=lambda t: (
            -math.fsum(relevance(name, t, code) for name in names), t))
        # The row's own pose, receptor and context all come from this target, so
        # that a reader following one row never crosses receptors mid-sentence.
        chosen = {name: best[name].get((representative, code)) for name in names}
        consensus = math.fsum(factors[name] for name in names)/len(names)
        row = dict(molecule_chembl_id=code, molecule=code, canonical_smiles=canonical.get(code, ''),
                   receptor_id=representative)
        row.update({name: factors[name] for name in names})
        row.update(normalized_score=consensus, consensus=consensus, consensus_model=MODEL,
                   target_count=len(targets), paired_target_count=len(candidates))
        row.update({name+'_target_coverage':
                    sum((t, code) in best[name] for t in targets)/len(targets) for name in names})
        row.update({name+'_raw': chosen[name]['score'] if chosen[name] else None for name in names})
        row['target_scores'] = json.dumps(details, ensure_ascii=False, separators=(',', ':'), allow_nan=False)
        for name in names:
            source = chosen[name]
            if source is None:
                continue
            if source.get('conformer_file'):
                row[name+'_pose'] = source['conformer_file']
            for field in ('receptor_file', 'reference_file'):
                if source.get(field):
                    row[name+'_'+field] = source[field]
        # Footprints and their provenance describe one engine's pose, so they
        # come from the source that speaks for the row and from no other. There
        # is deliberately no fallback: a source without a footprint leaves the
        # row without one, rather than borrowing a neighbour's and presenting
        # another engine's geometry as this row's.
        speaker = next((name for name in precedence if chosen[name]), None)
        for field in ('footprint_file', 'footprint_origin'):
            if speaker and chosen[speaker].get(field):
                row[field] = chosen[speaker][field]
        rows.append(row)
    return sorted(rows, key=lambda row: (-row['consensus'], row['molecule_chembl_id']))
