"""Counts of one ADMET analysis, taken from the table that holds its denominator (#108).

The number shown beside the EGG plot has never been the denominator of the
report: a point of that plot is a row that carries finite TPSA and WLOGP, and
``visualizations.egg_view`` drops every other row without recording it.  This
module counts the rows instead, so that *table row*, *plottable point*,
*selected compound* and *row that could not be evaluated* stay four different
numbers.

Nothing here classifies, repairs or filters a compound.  It reads the records
of one CSV as they are, and an absent or unreadable field is reported as
unavailable -- never as a negative class, a zero or a rejection, which is the
one reading that would silently turn missing data into a scientific claim.

The functions take an iterable of records (``csv.DictReader`` is one), so a
large library is counted while it is read and never held in memory.
"""
import math
import unicodedata

from .admet_config import DESCRIPTORS

UNAVAILABLE = 'unavailable'
CLASSES = {'BBB': ('BBB+', 'BBB-'), 'HIA': ('HIA+', 'HIA-')}
# What opens a rejection reason in admet_config.selection_reasons. A fragment
# that does not start with one of these continues the previous reason, because
# the structural-alert reason embeds its own '; '-joined list of matches.
CRITERIA = {'BBB', 'HIA', 'Lipinski', 'Veber', 'Fragment', 'Alertas estruturais'} | set(DESCRIPTORS)
LEGACY_EXCLUSION = 'Legacy structural exclusion (not measured toxicity)'
# Compared without accents, so that a table written in either language reads the
# same and no presentation string lives in this module.
TRUE = {'true', '1', 'yes', 'y', 'sim', 'verdadeiro'}
FALSE = {'false', '0', 'no', 'n', 'nao', 'falso'}
# Columns whose distribution the summary reports, in the order of the catalog.
PROFILED = tuple(DESCRIPTORS)


def number(value):
    """The finite float of a CSV field, or None. '' and 'nan' are not zero."""
    if isinstance(value, bool) or value is None:
        return None
    if isinstance(value, (int, float)):
        return float(value) if math.isfinite(value) else None
    text = str(value).strip()
    if not text:
        return None
    try:
        parsed = float(text)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def flag(value):
    """True or False of a selection field, or None when absent or unreadable."""
    if isinstance(value, bool):
        return value
    text = str(value if value is not None else '').strip().casefold()
    text = ''.join(c for c in unicodedata.normalize('NFKD', text) if not unicodedata.combining(c))
    if text in TRUE:
        return True
    if text in FALSE:
        return False
    return None


def classification(record, endpoint):
    """The declared class of one endpoint, or ``unavailable``; never the negative."""
    value = str(record.get(endpoint, '') or '').strip()
    return value if value in CLASSES[endpoint] else UNAVAILABLE


def plottable(record):
    """Whether this row would become a point of the EGG plot."""
    return number(record.get('TPSA')) is not None and number(record.get('WLOGP')) is not None


def split_reasons(text):
    """The rejection criteria of one ``ADMET_reasons`` field.

    Reasons are joined with '; ' and each one reads '<criterion>: <detail>',
    but the structural-alert reason carries a '; '-joined list of matches, so
    splitting alone would report 'BRENK' as a rejection criterion of its own.
    """
    reasons = []
    for fragment in str(text or '').split('; '):
        fragment = fragment.strip()
        if not fragment:
            continue
        head = fragment.split(': ', 1)[0]
        if head in CRITERIA or fragment == LEGACY_EXCLUSION or not reasons:
            reasons.append(fragment)
        else:
            reasons[-1] += '; ' + fragment
    return reasons


def criterion(reason):
    """The criterion a reason belongs to, without its per-compound detail."""
    head = reason.split(': ', 1)[0]
    return head if head in CRITERIA else reason


def alert_entries(text):
    """The '<catalog>: <description>' matches of one ``StructuralAlerts`` field."""
    entries = []
    for fragment in str(text or '').split('; '):
        fragment = fragment.strip()
        if not fragment:
            continue
        catalog, _, description = fragment.partition(': ')
        entries.append((catalog, description or fragment))
    return entries


class Distribution:
    """Streaming count, range, mean and standard deviation of one column.

    Welford's method, so a library of any size is summarized in one pass. No
    median or quantile is reported: computing one would mean holding every
    value, and a figure this module cannot compute honestly is not reported.
    """

    def __init__(self):
        self.count = 0
        self.missing = 0
        self.minimum = None
        self.maximum = None
        self.mean = 0.0
        self._square = 0.0

    def add(self, value):
        value = number(value)
        if value is None:
            self.missing += 1
            return
        self.count += 1
        self.minimum = value if self.minimum is None else min(self.minimum, value)
        self.maximum = value if self.maximum is None else max(self.maximum, value)
        delta = value - self.mean
        self.mean += delta / self.count
        self._square += delta * (value - self.mean)

    def report(self):
        deviation = math.sqrt(self._square / (self.count - 1)) if self.count > 1 else None
        return {'count': self.count, 'missing': self.missing, 'minimum': self.minimum,
                'maximum': self.maximum, 'mean': self.mean if self.count else None,
                'deviation': deviation}


def ranked(counter, limit=None):
    """Counts as a list, most frequent first, ties by name, optionally capped."""
    items = [{'name': name, 'count': count} for name, count in
             sorted(counter.items(), key=lambda item: (-item[1], item[0]))]
    return items if limit is None else items[:limit]


def summarize(records, *, columns=None, limit=20):
    """Count one ADMET table in a single pass over its records.

    ``columns`` are the field names the table declares; pass them so that a
    column the file does not have is reported as absent instead of as a column
    in which every value is missing.
    """
    declared = set(columns) if columns is not None else None
    counts = {'rows': 0, 'plottable': 0, 'not_plottable': 0,
              'selected': 0, 'rejected': 0, 'selection_unavailable': 0}
    classes = {endpoint: dict.fromkeys(values + (UNAVAILABLE,), 0) for endpoint, values in CLASSES.items()}
    matrix = {}
    reasons, criteria, catalogs, descriptions = {}, {}, {}, {}
    alerted = 0
    profiled = [name for name in PROFILED if declared is None or name in declared]
    distributions = {name: Distribution() for name in profiled}
    for record in records:
        counts['rows'] += 1
        if plottable(record):
            counts['plottable'] += 1
        else:
            counts['not_plottable'] += 1
        selected = flag(record.get('ADMET_selected'))
        counts[{True: 'selected', False: 'rejected', None: 'selection_unavailable'}[selected]] += 1
        pair = tuple(classification(record, endpoint) for endpoint in ('BBB', 'HIA'))
        for endpoint, value in zip(('BBB', 'HIA'), pair):
            classes[endpoint][value] += 1
        matrix[pair] = matrix.get(pair, 0) + 1
        # Reasons are counted for every row that carries them, selected or not:
        # in annotate mode a selected compound has none, and in filter mode the
        # rejected rows live only in the evaluated table.
        for reason in split_reasons(record.get('ADMET_reasons')):
            reasons[reason] = reasons.get(reason, 0) + 1
            name = criterion(reason)
            criteria[name] = criteria.get(name, 0) + 1
        entries = alert_entries(record.get('StructuralAlerts'))
        if entries:
            alerted += 1
        for catalog, description in entries:
            catalogs[catalog] = catalogs.get(catalog, 0) + 1
            descriptions[catalog + ': ' + description] = descriptions.get(catalog + ': ' + description, 0) + 1
        for name in profiled:
            distributions[name].add(record.get(name))
    return {'counts': counts, 'classes': classes,
            'matrix': [{'BBB': bbb, 'HIA': hia, 'count': count} for (bbb, hia), count in
                       sorted(matrix.items(), key=lambda item: (-item[1], item[0]))],
            'descriptors': {name: distributions[name].report() for name in profiled},
            'absent_columns': sorted(set(PROFILED) - set(profiled)),
            'reasons': ranked(reasons, limit), 'criteria': ranked(criteria),
            'alerts': {'compounds': alerted, 'catalogs': ranked(catalogs),
                       'descriptions': ranked(descriptions, limit)},
            'truncated': {'reasons': max(0, len(reasons) - limit),
                          'descriptions': max(0, len(descriptions) - limit)}}
