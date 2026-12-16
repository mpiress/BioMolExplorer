"""Comparing the ADMET analyses of one composed EGG plot (#110).

A composition already refuses to merge records that two files disagree about:
``admet_composition.compose`` keeps each side as its own point.  What was
missing is the reading of that refusal.  The disagreements were on the plot and
nowhere else -- no list, no count, no way to see the two records side by side --
and the hypothesis of every included file had disappeared, because the
composition elected no report and the interface only offered the download when
one existed.  A reader could compare classes without being able to see the
configuration that produced them.

So this module names what the files disagree about, and separates it per file.
Three things it deliberately does not do:

* It never decides.  A disagreement is reported with every side named; no file
  is the winner and nothing is merged.
* It reports no global selection rate.  Two analyses can be two different
  hypotheses, and a single denominator over both of them would describe no
  analysis at all; each file keeps its own, as #108 counts it.
* The counts by kind overlap on purpose.  One compound can diverge in
  coordinate and in class at once, so the kinds are not a partition and are
  never summed.
"""
COORDINATE = 'coordinate'
CLASSES = ('BBB', 'HIA')
KINDS = (COORDINATE, *CLASSES)
# Where a compound is on the plot, to the precision `_signature` compares.
PLACES = 6
# Fields of the configuration that state the hypothesis one file applied.
HYPOTHESIS = ('admet_profile', 'admet_mode', 'prediction_backend', 'bbb_target',
              'hia_target', 'rule_set', 'max_rule_violations', 'alert_policy', 'alert_catalogs')


def classify(records):
    """What the files disagree about for one compound, in a fixed order.

    ``records`` are the sides of the disagreement, as ``compose`` recorded
    them.  A field the files report identically is not listed, and a field that
    only some of them carry counts as a disagreement: an absent class and a
    declared class are not the same statement.
    """
    kinds = []
    if len({(round(record['x'], PLACES), round(record['y'], PLACES)) for record in records}) > 1:
        kinds.append(COORDINATE)
    for field in CLASSES:
        if len({record.get(field) for record in records}) > 1:
            kinds.append(field)
    return tuple(kinds)


def hypothesis(report):
    """The configuration and provider one file recorded, or what is unknown."""
    report = report or {}
    configuration = report.get('configuration') or {}
    provider = report.get('provider')
    provider = provider if isinstance(provider, dict) else {}
    return {'available': bool(report),
            'configuration': {key: configuration[key] for key in HYPOTHESIS if key in configuration},
            'provider': provider.get('provider'), 'version': provider.get('version'),
            'evaluated': report.get('evaluated'), 'selected': report.get('selected'),
            'output': report.get('output'), 'schema_version': report.get('schema_version'),
            'methods': report.get('methods') or {},
            'limitations': list(report.get('limitations') or [])}


def differing(files):
    """The hypothesis fields on which the included files do not agree.

    This is what makes a comparison readable or misleading: comparing classes
    across files whose rule set or backend differ is comparing two questions,
    and the reader has to be told which ones those are.
    """
    known = [entry for entry in files if entry['hypothesis']['available']]
    fields = []
    for key in HYPOTHESIS:
        values = {repr(entry['hypothesis']['configuration'].get(key)) for entry in known}
        if len(values) > 1:
            fields.append(key)
    return {'fields': fields, 'unknown': [entry['label'] for entry in files
                                          if not entry['hypothesis']['available']]}


def comparison(composition, reports=None, *, limit=200):
    """What the included analyses share and where they disagree.

    ``composition`` is the membership ``compose`` returned; ``reports`` maps the
    path of each included file to its ``_admet_report.json``, or to None when
    the file has none.  Nothing here reads a file.
    """
    reports = reports or {}
    members = list(composition.get('members') or [])
    files = [{'path': member['path'], 'label': member['label'],
              'compounds': member.get('compounds'),
              'hypothesis': hypothesis(reports.get(member['path']))} for member in members]
    divergent = []
    counts = dict.fromkeys(KINDS, 0)
    counts.update(combined=0, divergent=0, agreed=len(composition.get('agreed') or []),
                  files=len(files))
    for entry in composition.get('divergent') or []:
        kinds = classify(entry['records'])
        counts['divergent'] += 1
        for kind in kinds:
            counts[kind] += 1
        if len(kinds) > 1:
            counts['combined'] += 1
        divergent.append({'id': entry['id'], 'kinds': list(kinds), 'records': entry['records']})
    # Most divergent first is not a ranking of importance; it puts the compounds
    # the files disagree about most, in the most ways, where they are seen.
    divergent.sort(key=lambda item: (-len(item['kinds']), -len(item['records']), str(item['id'])))
    agreed = sorted(composition.get('agreed') or [], key=str)
    return {'files': files, 'differing': differing(files),
            'agreed': agreed[:limit], 'divergent': divergent[:limit], 'counts': counts,
            'truncated': {'agreed': max(0, len(agreed) - limit),
                          'divergent': max(0, len(divergent) - limit)}}
