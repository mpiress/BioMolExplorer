"""The compound card of one ADMET row: value, unit, method, origin (#109).

The card that the results viewer shows today is a flat walk over
``properties.items()``: ``ESOL_logS``, ``ML_Pgp_Broccatelli`` and a column the
reader's own CSV happened to carry are printed side by side, at the same level,
with no statement of what each one *is*.  A regression refit on a few thousand
solubility measurements, a trained classifier, a local ellipse drawn by this
project and a number copied from the input file do not carry the same weight,
and a card that does not say which is which invites the one mistake this
project must not make: reading a screening hypothesis as a measurement.

So this module groups the row and, for every value it shows, answers four
questions: what the number is (label and unit), how it was obtained (method),
where it came from (origin), and whether it is there at all (availability).  An
absent field is ``not_available`` -- never zero, never the negative class.

Nothing here computes a property, classifies a compound or hides one.  It reads
the row and the analysis report as they are.  Where the row itself records a
method (``BBB_method``, ``HIA_method``, ``PGP_method``), that record wins over
any default of this module, because it was written by the run that produced the
number; those strings come from an artifact, so the caller renders them as
content and never translates them.
"""
from .admet_config import ALERT_CATALOGS, DESCRIPTORS
from .admet_summary import alert_entries, flag, number, split_reasons

NOT_AVAILABLE = 'not_available'
NOT_ASSESSED = 'not_assessed'
NOT_PROVIDED = 'not_provided'
# A value is one of: computed here from the structure, read from the submitted
# file, produced by a trained model, or recomputed only to draw the plot.
COMPUTED, INPUT, MODEL, DISPLAY, DECLARED = 'computed', 'input', 'model', 'display', 'declared'
DISPLAY_MARK = '(computed for display)'
SECTIONS = ('identity', 'physchem', 'barriers', 'criteria', 'alerts', 'ml', 'other')
# Units of the descriptor catalog. A descriptor the catalog carries but this map
# does not is dimensionless, which is stated rather than left blank: a count of
# hydrogen-bond donors has no unit, and that is not the same as an unknown one.
UNITS = {'MW': 'g/mol', 'TPSA': 'Å²', 'FormalCharge': 'e',
         'ESOL_logS': 'log10 mol/L', 'logKp': 'log10 cm/s'}
COUNTS = {'HBD', 'HBA', 'RB', 'HeavyAtoms', 'AromaticRings', 'Rings',
          'Lipinski_violations', 'Veber_violations', 'Fragment_violations'}
RATIOS = {'QED', 'FractionCSP3'}
# Columns of the evaluated table that are not descriptors, grouped by section.
IDENTITY = ('canonical_smiles', 'molecule_chembl_id', 'pref_name', 'name', 'smiles', 'inchikey')
BARRIERS = ('BBB', 'HIA', 'PGP')
CRITERIA = ('ADMET_selected', 'ADMET_reasons', 'ADMET_profile', 'Prediction_backend')
RULES = ('Lipinski_violations', 'Veber_violations', 'Fragment_violations')
ALERTS = ('StructuralAlert_count', 'StructuralAlerts')
# Columns that only carry the method of another column, shown with it instead.
METHOD_COLUMNS = {name + '_method': name for name in BARRIERS}
WARNINGS = 'ADMET_warnings'
# Portuguese is the source language of this project; the catalogs under
# resources/i18n carry every string below, and scripts/audit_localization.py
# fails the build when one of them is missing.
LABELS = {
    'canonical_smiles': 'SMILES canônico', 'molecule_chembl_id': 'Identificador ChEMBL',
    'pref_name': 'Nome preferencial', 'name': 'Nome', 'smiles': 'SMILES do arquivo',
    'inchikey': 'InChIKey',
    'BBB': 'Barreira hematoencefálica (heurística local)',
    'HIA': 'Absorção intestinal humana (heurística local)',
    'PGP': 'P-gp (heurística histórica)',
    'ADMET_selected': 'Atende à hipótese de triagem', 'ADMET_reasons': 'Critérios não atendidos',
    'ADMET_profile': 'Perfil de triagem', 'Prediction_backend': 'Origem das predições',
    'StructuralAlert_count': 'Alertas estruturais encontrados',
    'StructuralAlerts': 'Alertas estruturais por catálogo',
    WARNINGS: 'Avisos sobre a estrutura submetida',
}
METHODS = {
    'descriptor': 'Descritor calculado pelo RDKit a partir da estrutura submetida.',
    'BBB': 'Elipse legada do BioMolExplorer com penalidades; não é o BOILED-Egg publicado.',
    'HIA': 'Elipse local sobre TPSA e WLOGP; cobre apenas permeabilidade passiva.',
    'PGP': 'Heurística histórica por descritores; não é um modelo validado de substrato.',
    'ESOL_logS': 'Regressão de estilo ESOL reajustada por Pat Walters sobre descritores do RDKit.',
    'logKp': 'Regressão de estilo Potts–Guy com logP do RDKit no lugar do logP experimental.',
    'rules': 'Contagem de violações da regra declarada; limiar de triagem, não de eficácia.',
    'alerts': 'Correspondência de subestruturas dos catálogos do RDKit; não comprova toxicidade.',
    'selection': 'Resultado da hipótese de triagem configurada nesta análise.',
    'input': 'Valor copiado do arquivo submetido, sem recálculo.',
    'model': 'Saída bruta de modelo treinado, sem limiar aplicado.',
}
ORIGINS = {COMPUTED: 'Calculado nesta análise', INPUT: 'Arquivo submetido',
           MODEL: 'Modelo treinado', DISPLAY: 'Recalculado apenas para exibição',
           DECLARED: 'Declarado pela análise'}
# What the endpoint names of the trained backend do *not* mean. Both of these
# have been read as the thing they are not.
ENDPOINT_NOTES = {
    'Pgp_Broccatelli': 'Inibição de P-gp, não condição de substrato.',
    'BBB_Martins': 'Modelo treinado de penetração da barreira hematoencefálica; distinto da heurística BBB local desta análise.',
}
NOTICES = {
    'domain_not_assessed': 'Domínio de aplicação não avaliado: não há verificação de que este composto esteja na faixa química em que o modelo foi treinado.',
    'uncertainty_not_provided': 'Incerteza não fornecida: as saídas não trazem intervalo de predição nem probabilidade calibrada.',
    'report_absent': 'Relatório de métodos indisponível para este arquivo: unidades e versões vêm dos padrões do projeto, não da análise que gerou a tabela.',
    'display_method': 'Classes recalculadas apenas para exibição estão marcadas como tal e não substituem a análise original.',
}


def unit(key):
    """The unit of one column, or None when it has none that can be stated."""
    if key in UNITS:
        return UNITS[key]
    if key in COUNTS:
        return 'contagem'
    if key in RATIOS:
        return '0–1'
    return None


def label(key, report=None):
    """The label of one column.

    This project's own catalog comes first, because those strings are the ones
    the interface can translate; the label a past run recorded is used only for
    a column the current catalog no longer knows, and the caller shows such a
    label as written rather than translating it.
    """
    if key in LABELS:
        return LABELS[key]
    text = DESCRIPTORS.get(key) or ((report or {}).get('descriptors') or {}).get(key)
    if not text:
        return str(key)
    # The catalog labels carry their unit in parentheses; `unit` states it
    # separately, so it is not printed twice.
    head, _, tail = str(text).partition(' (')
    return head if tail and unit(key) else str(text)


def render(value):
    """One field as text, with None and the empty field kept distinguishable."""
    if value is None or (isinstance(value, str) and not value.strip()):
        return None
    if isinstance(value, bool):
        return 'true' if value else 'false'
    if isinstance(value, float):
        return f'{value:.5g}'
    if isinstance(value, (dict, list)):
        import json
        return json.dumps(value, ensure_ascii=False)
    numeric = number(value)
    if numeric is not None and not isinstance(value, int):
        return f'{numeric:.5g}'
    return str(value)


def entry(key, value, *, section, method=None, origin=COMPUTED, note=None,
          verbatim_method=False, report=None, text=None):
    """One line of the card, available or not, never silently defaulted."""
    rendered = render(value) if text is None else text
    # A label this project wrote is translated; a column name from the reader's
    # own file, or an endpoint name from the provider, is shown as written.
    own = key in LABELS or key in DESCRIPTORS
    return {'key': str(key), 'section': section, 'label': label(key, report),
            'verbatim_label': not own,
            'unit': unit(key), 'value': value, 'text': rendered,
            'available': rendered is not None, 'availability': NOT_AVAILABLE if rendered is None else 'available',
            'method': method, 'verbatim_method': bool(verbatim_method and method),
            'origin': origin, 'note': note}


def recorded_method(properties, key, report):
    """The method of a barrier column: the row's own record wins over defaults.

    Returns ``(text, verbatim, origin)``.  ``verbatim`` marks a string that came
    from the artifact rather than from this module, so the caller shows it as
    content.  ``origin`` is ``display`` when the row says the class was
    recomputed to draw the plot instead of produced by the original run.
    """
    text = str(properties.get(key + '_method', '') or '').strip()
    if text:
        return text, True, DISPLAY if text.endswith(DISPLAY_MARK) else COMPUTED
    declared = ((report or {}).get('methods') or {}).get(key)
    if declared:
        return str(declared), True, COMPUTED
    return METHODS.get(key), False, COMPUTED


def endpoint(key, report):
    """What a trained-model column is, from the metadata the run recorded.

    ``key`` is the column name (``ML_<id>``).  Without metadata the raw name is
    returned with ``defined`` false, so the card can say that the definition is
    unavailable rather than invent one.
    """
    identifier = key[3:] if key.startswith('ML_') else key
    provider = (report or {}).get('provider')
    definitions = (provider or {}).get('endpoint_definitions') or {} if isinstance(provider, dict) else {}
    definition = definitions.get(identifier) or {}
    values = {field: (str(definition.get(field) or '').strip() or None)
              for field in ('name', 'category', 'task_type', 'units', 'species', 'url')}
    return {'id': identifier, 'defined': bool(definition),
            'note': ENDPOINT_NOTES.get(identifier), **values}


def provider_summary(report):
    """Who produced the predictions, at which version, and what was not assessed."""
    provider = (report or {}).get('provider')
    provider = provider if isinstance(provider, dict) else {}
    return {'name': provider.get('provider') or NOT_AVAILABLE,
            'version': provider.get('version') or (report or {}).get('rdkit_version') or NOT_AVAILABLE,
            'domain_assessment': provider.get('domain_assessment') or NOT_ASSESSED,
            'uncertainty': provider.get('uncertainty') or NOT_PROVIDED,
            'source': provider.get('source'), 'interpretation': provider.get('interpretation')}


def ml_groups(properties, report):
    """Trained-model columns grouped by the category of their metadata."""
    groups = {}
    for key in properties:
        if not str(key).startswith('ML_'):
            continue
        definition = endpoint(str(key), report)
        category = definition['category'] or NOT_AVAILABLE
        line = entry(key, properties[key], section='ml', origin=MODEL,
                     method=METHODS['model'], note=definition['note'], report=report)
        # The endpoint's own metadata replaces the catalog label and unit: the
        # descriptor catalog knows nothing about a TDC endpoint.
        line['label'] = definition['name'] or definition['id']
        line['unit'] = definition['units']
        line['endpoint'] = definition
        groups.setdefault(category, []).append(line)
    return [{'category': category, 'entries': sorted(entries, key=lambda line: line['label'])}
            for category, entries in sorted(groups.items(), key=lambda item: (item[0] == NOT_AVAILABLE, item[0]))]


def card(properties, report=None):
    """Group one compound's row into the sections of the card.

    ``properties`` is the row as the viewer holds it; ``report`` is the
    ``_admet_report.json`` of the analysis, or None when the file has none.
    """
    properties = dict(properties or {})
    sections = {name: [] for name in SECTIONS}
    known = set()

    def take(key, **kwargs):
        known.add(key)
        if key in properties:
            sections[kwargs['section']].append(entry(key, properties[key], report=report, **kwargs))

    for key in IDENTITY:
        take(key, section='identity', origin=INPUT, method=METHODS['input'])
    for key in DESCRIPTORS:
        if key in RULES:
            continue
        take(key, section='physchem', origin=COMPUTED,
             method=METHODS.get(key, METHODS['descriptor']))
    for key in BARRIERS:
        method, verbatim, origin = recorded_method(properties, key, report)
        known.add(key + '_method')
        take(key, section='barriers', origin=origin, method=method, verbatim_method=verbatim)
    # The warnings bound the barrier heuristics, so they are shown with them and
    # not in a list of their own, which is where they would go unread.
    known.add(WARNINGS)
    warnings = [text.strip() for text in str(properties.get(WARNINGS, '') or '').split('; ') if text.strip()]
    for key in (*CRITERIA, *RULES):
        take(key, section='criteria', origin=DECLARED if key in CRITERIA else COMPUTED,
             method=METHODS['selection'] if key in CRITERIA else METHODS['rules'])
    reasons = split_reasons(properties.get('ADMET_reasons'))
    for key in ALERTS:
        take(key, section='alerts', origin=COMPUTED, method=METHODS['alerts'])
    for key in list(properties):
        if str(key).startswith('Alert_'):
            known.add(key)
    catalogs = {}
    for name, description in alert_entries(properties.get('StructuralAlerts')):
        catalogs.setdefault(name, []).append(description)
    for name in properties:
        if str(name).startswith('Alert_') and flag(properties[name]) and str(name)[6:] not in catalogs:
            catalogs.setdefault(str(name)[6:], [])
    alerts = [{'catalog': name, 'description': ALERT_CATALOGS.get(name), 'matches': matches}
              for name, matches in sorted(catalogs.items())]
    groups = ml_groups(properties, report)
    for group in groups:
        known.update(line['key'] for line in group['entries'])
    for key in properties:
        if key in known or str(key).startswith('ML_'):
            continue
        sections['other'].append(entry(key, properties[key], section='other',
                                       origin=INPUT, method=METHODS['input'], report=report))
    provider = provider_summary(report)
    notices = []
    if report is None:
        notices.append('report_absent')
    if provider['domain_assessment'] == NOT_ASSESSED:
        notices.append('domain_not_assessed')
    if provider['uncertainty'] == NOT_PROVIDED:
        notices.append('uncertainty_not_provided')
    if any(line['origin'] == DISPLAY for line in sections['barriers']):
        notices.append('display_method')
    return {'sections': sections, 'warnings': warnings, 'reasons': reasons,
            'alerts': alerts, 'ml': groups, 'provider': provider, 'notices': notices,
            'selected': flag(properties.get('ADMET_selected')),
            'limitations': list((report or {}).get('limitations') or []),
            'unavailable': list((report or {}).get('unavailable_without_trained_model') or [])}
