"""The compound card states unit, method, origin and availability (#109)."""
import unittest

from biomolexplorer.admet_card import (COMPUTED, DISPLAY, INPUT, MODEL, NOT_ASSESSED,
                                       NOT_AVAILABLE, NOT_PROVIDED, card, endpoint, label,
                                       provider_summary, recorded_method, render, unit)
from biomolexplorer.result_files import DISPLAY_METHODS

ROW = {'molecule_chembl_id': 'CHEMBL25', 'canonical_smiles': 'CC(=O)Oc1ccccc1C(=O)O',
       'MW': '180.16', 'TPSA': '63.6', 'WLOGP': '1.31', 'HBD': '1', 'HBA': '3', 'RB': '2',
       'QED': '0.55', 'FractionCSP3': '0.111', 'HeavyAtoms': '13', 'AromaticRings': '1',
       'Rings': '1', 'FormalCharge': '0', 'ESOL_logS': '-1.8', 'logKp': '-5.5',
       'Lipinski_violations': '0', 'Veber_violations': '0', 'Fragment_violations': '2',
       'BBB': 'BBB+', 'HIA': 'HIA+', 'PGP': 'not_evaluated',
       'BBB_method': 'BioMolExplorer legacy ellipse + penalties v1',
       'HIA_method': 'BioMolExplorer local ellipse v1',
       'StructuralAlert_count': '1', 'StructuralAlerts': 'BRENK: carboxylic acid',
       'Alert_BRENK': 'True', 'Alert_PAINS': 'False', 'ADMET_warnings': '',
       'ADMET_profile': 'oral', 'Prediction_backend': 'rdkit',
       'ADMET_selected': 'False', 'ADMET_reasons': 'Fragment: violações acima de 0',
       'activity_comment': 'Active'}
REPORT = {'descriptors': {'MW': 'Massa molecular (g/mol)'},
          'methods': {'BBB': 'Local legacy ellipse with penalties; not validated BOILED-Egg'},
          'provider': {'provider': 'RDKit', 'version': '2024.03.5', 'domain_assessment': 'not_assessed'},
          'rdkit_version': '2024.03.5',
          'limitations': ['Rules and thresholds are research hypotheses'],
          'unavailable_without_trained_model': ['hERG', 'AMES']}
TRAINED = {'provider': {'provider': 'ADMET-AI', 'version': '2.0.0',
                        'domain_assessment': 'not_assessed', 'uncertainty': 'not_provided',
                        'interpretation': 'Raw model endpoint outputs; no threshold applied.',
                        'endpoint_definitions': {
                            'Pgp_Broccatelli': {'name': 'P-glycoprotein inhibition', 'category': 'Absorption',
                                                'task_type': 'classification', 'units': 'probability',
                                                'species': 'Human', 'url': 'https://tdcommons.ai/pgp'},
                            'BBB_Martins': {'name': 'Blood-brain barrier penetration', 'category': 'Distribution',
                                            'task_type': 'classification', 'units': 'probability',
                                            'species': 'Human', 'url': 'https://tdcommons.ai/bbb'}}}}


def entries(model, section):
    return {item['key']: item for item in model['sections'][section]}


def texts(controls):
    """Every string a built control tree would show, flattened."""
    found = []
    stack = list(controls)
    while stack:
        control = stack.pop(0)
        value = getattr(control, 'value', None)
        if isinstance(value, str):
            found.append(value)
        for attribute in ('controls', 'content', 'title', 'subtitle'):
            child = getattr(control, attribute, None)
            if isinstance(child, list):
                stack.extend(child)
            elif child is not None and hasattr(child, '__dict__'):
                stack.append(child)
    return found


class FieldTests(unittest.TestCase):
    def test_units_are_stated_and_a_dimensionless_column_says_so(self):
        self.assertEqual(unit('MW'), 'g/mol')
        self.assertEqual(unit('TPSA'), 'Å²')
        self.assertEqual(unit('logKp'), 'log10 cm/s')
        self.assertEqual(unit('ESOL_logS'), 'log10 mol/L')
        self.assertEqual(unit('HBD'), 'contagem')
        self.assertEqual(unit('QED'), '0–1')
        self.assertIsNone(unit('WLOGP'))
        self.assertIsNone(unit('canonical_smiles'))

    def test_the_label_drops_the_unit_it_carries_so_it_is_not_printed_twice(self):
        self.assertEqual(label('MW'), 'Massa molecular')
        self.assertEqual(label('TPSA'), 'TPSA')
        # A parenthesis that is not a unit stays in the label.
        self.assertEqual(label('WLOGP'), 'WLOGP (Wildman–Crippen)')
        self.assertEqual(label('BBB'), 'Barreira hematoencefálica (heurística local)')
        self.assertEqual(label('unknown_column'), 'unknown_column')

    def test_an_absent_value_is_not_rendered_as_zero_or_as_a_dash(self):
        self.assertEqual(render('180.16'), '180.16')
        self.assertEqual(render(0), '0')
        self.assertEqual(render(0.0), '0')
        self.assertEqual(render(True), 'true')
        self.assertEqual(render('BBB+'), 'BBB+')
        for empty in (None, '', '   '):
            self.assertIsNone(render(empty), empty)


class MethodTests(unittest.TestCase):
    def test_the_row_s_own_method_wins_over_the_report_and_the_default(self):
        text, verbatim, origin = recorded_method(ROW, 'BBB', REPORT)
        self.assertEqual(text, 'BioMolExplorer legacy ellipse + penalties v1')
        self.assertTrue(verbatim)
        self.assertEqual(origin, COMPUTED)

    def test_a_class_recomputed_for_the_plot_is_marked_as_such(self):
        row = {'BBB': 'BBB+', 'BBB_method': DISPLAY_METHODS['BBB']}
        text, verbatim, origin = recorded_method(row, 'BBB', REPORT)
        self.assertEqual(text, DISPLAY_METHODS['BBB'])
        self.assertEqual(origin, DISPLAY)
        model = card(row, REPORT)
        self.assertIn('display_method', model['notices'])

    def test_without_a_row_record_the_report_is_used_then_the_local_default(self):
        text, verbatim, _ = recorded_method({'BBB': 'BBB+'}, 'BBB', REPORT)
        self.assertEqual(text, REPORT['methods']['BBB'])
        self.assertTrue(verbatim)
        text, verbatim, _ = recorded_method({'HIA': 'HIA+'}, 'HIA', REPORT)
        self.assertIn('Elipse local', text)
        self.assertFalse(verbatim)


class EndpointTests(unittest.TestCase):
    def test_a_trained_endpoint_carries_name_task_species_and_unit(self):
        definition = endpoint('ML_Pgp_Broccatelli', TRAINED)
        self.assertTrue(definition['defined'])
        self.assertEqual(definition['name'], 'P-glycoprotein inhibition')
        self.assertEqual(definition['category'], 'Absorption')
        self.assertEqual(definition['task_type'], 'classification')
        self.assertEqual(definition['species'], 'Human')
        self.assertEqual(definition['units'], 'probability')

    def test_the_two_endpoints_that_are_read_as_what_they_are_not_are_labelled(self):
        self.assertIn('não condição de substrato', endpoint('ML_Pgp_Broccatelli', TRAINED)['note'])
        note = endpoint('ML_BBB_Martins', TRAINED)['note']
        self.assertIn('distinto da heurística BBB local', note)

    def test_without_metadata_the_raw_name_is_kept_and_the_definition_declared_missing(self):
        definition = endpoint('ML_Half_Life_Obach', REPORT)
        self.assertFalse(definition['defined'])
        self.assertEqual(definition['id'], 'Half_Life_Obach')
        for field in ('name', 'category', 'task_type', 'units', 'species', 'url'):
            self.assertIsNone(definition[field], field)

    def test_the_provider_summary_states_what_was_not_assessed(self):
        summary = provider_summary(REPORT)
        self.assertEqual(summary['name'], 'RDKit')
        self.assertEqual(summary['version'], '2024.03.5')
        self.assertEqual(summary['domain_assessment'], NOT_ASSESSED)
        self.assertEqual(summary['uncertainty'], NOT_PROVIDED)
        empty = provider_summary(None)
        self.assertEqual(empty['name'], NOT_AVAILABLE)
        self.assertEqual(empty['domain_assessment'], NOT_ASSESSED)
        self.assertEqual(empty['uncertainty'], NOT_PROVIDED)


class CardTests(unittest.TestCase):
    def test_the_row_is_grouped_and_no_column_is_lost(self):
        model = card(ROW, REPORT)
        self.assertIn('molecule_chembl_id', entries(model, 'identity'))
        self.assertIn('MW', entries(model, 'physchem'))
        self.assertIn('BBB', entries(model, 'barriers'))
        self.assertIn('ADMET_selected', entries(model, 'criteria'))
        self.assertIn('Fragment_violations', entries(model, 'criteria'))
        self.assertIn('StructuralAlert_count', entries(model, 'alerts'))
        # A column of the submitted file is kept, and marked as copied.
        other = entries(model, 'other')
        self.assertEqual(other['activity_comment']['origin'], INPUT)
        shown = {item['key'] for section in model['sections'].values() for item in section}
        methods = {key + '_method' for key in ('BBB', 'HIA', 'PGP')}
        accounted = shown | methods | {'ADMET_warnings', 'Alert_BRENK', 'Alert_PAINS'}
        self.assertEqual(set(ROW) - accounted, set())

    def test_an_absent_column_is_not_available_rather_than_zero(self):
        model = card({'canonical_smiles': 'CCO', 'MW': '', 'TPSA': '20'}, REPORT)
        physchem = entries(model, 'physchem')
        self.assertFalse(physchem['MW']['available'])
        self.assertEqual(physchem['MW']['availability'], NOT_AVAILABLE)
        self.assertIsNone(physchem['MW']['text'])
        self.assertTrue(physchem['TPSA']['available'])
        # A column the file does not have is not invented as an empty line.
        self.assertNotIn('logKp', physchem)
        self.assertIsNone(model['selected'])

    def test_the_warnings_travel_with_the_heuristics_they_bound(self):
        row = dict(ROW, ADMET_warnings='Charged structure: pH-dependent permeability is not modeled; '
                                      'Large/polar structure: particular caution')
        model = card(row, REPORT)
        self.assertEqual(len(model['warnings']), 2)
        self.assertIn('Charged structure', model['warnings'][0])
        rendered = texts(__import__('biomolexplorer.ui.admet_card', fromlist=['controls'])
                         .controls(row, REPORT))
        self.assertIn('Charged structure: pH-dependent permeability is not modeled',
                      ' '.join(rendered))

    def test_alerts_are_grouped_by_catalog_with_the_catalog_s_own_description(self):
        model = card(ROW, REPORT)
        self.assertEqual([alert['catalog'] for alert in model['alerts']], ['BRENK'])
        self.assertIn('indesejáveis', model['alerts'][0]['description'])
        self.assertEqual(model['alerts'][0]['matches'], ['carboxylic acid'])

    def test_a_catalog_flagged_without_a_recorded_match_is_still_listed(self):
        model = card({'Alert_PAINS': 'True', 'StructuralAlerts': ''}, REPORT)
        self.assertEqual([alert['catalog'] for alert in model['alerts']], ['PAINS'])
        self.assertEqual(model['alerts'][0]['matches'], [])

    def test_the_reasons_keep_the_alert_list_as_one_criterion(self):
        row = dict(ROW, ADMET_reasons='BBB: requer BBB+; Alertas estruturais: PAINS: a; BRENK: b')
        model = card(row, REPORT)
        self.assertEqual(model['reasons'],
                         ['BBB: requer BBB+', 'Alertas estruturais: PAINS: a; BRENK: b'])

    def test_trained_endpoints_are_grouped_by_their_declared_category(self):
        row = dict(ROW, ML_Pgp_Broccatelli=0.81, ML_BBB_Martins=0.44, ML_Unknown_Model=0.5)
        model = card(row, TRAINED)
        categories = [group['category'] for group in model['ml']]
        self.assertEqual(categories, ['Absorption', 'Distribution', NOT_AVAILABLE])
        absorption = model['ml'][0]['entries'][0]
        self.assertEqual(absorption['label'], 'P-glycoprotein inhibition')
        self.assertEqual(absorption['unit'], 'probability')
        self.assertEqual(absorption['origin'], MODEL)
        self.assertEqual(absorption['text'], '0.81')
        undefined = model['ml'][2]['entries'][0]
        self.assertEqual(undefined['label'], 'Unknown_Model')
        self.assertFalse(undefined['endpoint']['defined'])

    def test_a_backend_without_trained_columns_reports_no_endpoints(self):
        self.assertEqual(card(ROW, REPORT)['ml'], [])

    def test_a_legacy_file_without_a_report_says_so_and_still_builds(self):
        model = card(ROW, None)
        self.assertIn('report_absent', model['notices'])
        self.assertIn('domain_not_assessed', model['notices'])
        self.assertIn('uncertainty_not_provided', model['notices'])
        self.assertEqual(model['limitations'], [])
        self.assertEqual(entries(model, 'physchem')['MW']['unit'], 'g/mol')

    def test_an_empty_row_builds_an_empty_card_instead_of_failing(self):
        model = card({}, None)
        self.assertEqual([item for section in model['sections'].values() for item in section], [])
        self.assertEqual(model['alerts'], [])
        self.assertEqual(model['ml'], [])
        self.assertIsNone(model['selected'])


class RenderedCardTests(unittest.TestCase):
    def controls(self, properties, report=None):
        from biomolexplorer.ui.admet_card import controls
        return texts(controls(properties, report))

    def test_the_card_shows_unit_method_origin_and_the_help_that_separates_them(self):
        rendered = self.controls(ROW, REPORT)
        # Label and unit are separate labels so each is translated on its own.
        self.assertIn('Massa molecular', rendered)
        self.assertIn('g/mol', rendered)
        rendered = ' '.join(rendered)
        self.assertIn('Calculado nesta análise', rendered)
        self.assertIn('BioMolExplorer legacy ellipse + penalties v1', rendered)
        self.assertIn('O que cada origem significa', rendered)
        self.assertIn('Evidência experimental', rendered)
        self.assertIn('Domínio de aplicação: não avaliado', rendered)
        self.assertIn('Incerteza: não fornecido', rendered)

    def test_no_output_is_presented_as_clinical_risk_or_confirmed_toxicity(self):
        row = dict(ROW, ML_Pgp_Broccatelli=0.95, ML_BBB_Martins=0.91)
        rendered = ' '.join(self.controls(row, TRAINED)).casefold()
        for forbidden in ('tóxico', 'toxicidade confirmada', 'risco clínico', 'seguro',
                          'penetra o cérebro', 'exposição cerebral livre', 'aprovado'):
            self.assertNotIn(forbidden, rendered, forbidden)
        self.assertIn('não comprova toxicidade', rendered)

    def test_an_absent_value_reads_as_not_provided(self):
        rendered = ' '.join(self.controls({'MW': '', 'canonical_smiles': 'CCO'}, REPORT))
        self.assertIn('não fornecido', rendered)

    def test_the_raw_endpoint_value_is_shown_without_a_generic_threshold(self):
        row = dict(ROW, ML_Pgp_Broccatelli=0.4812)
        rendered = self.controls(row, TRAINED)
        self.assertIn('0.4812', rendered)
        self.assertIn('P-glycoprotein inhibition', rendered)
        self.assertIn('probability', rendered)
        rendered = ' '.join(rendered)
        self.assertIn('Inibição de P-gp, não condição de substrato.', rendered)
        for forbidden in ('0,5', 'acima do limiar', 'abaixo do limiar', 'positivo', 'negativo'):
            self.assertNotIn(forbidden, rendered, forbidden)

    def test_the_rdkit_backend_states_that_there_are_no_trained_columns(self):
        rendered = ' '.join(self.controls(ROW, REPORT))
        self.assertIn('não traz colunas de modelos treinados', rendered)

    def test_a_file_with_no_report_and_no_admet_columns_still_renders(self):
        rendered = self.controls({'canonical_smiles': 'CCO', 'TPSA': '20.2', 'WLOGP': '-0.3'}, None)
        self.assertIn('TPSA', rendered)
        self.assertIn('Å²', rendered)
        self.assertIn('Relatório de métodos indisponível para este arquivo: unidades e versões vêm dos '
                      'padrões do projeto, não da análise que gerou a tabela.', rendered)


class LocalizationTests(unittest.TestCase):
    """Every string the card composes at run time reaches the catalogs.

    ``scripts/audit_localization.py`` reads the literals of each file, so it
    cannot see a label that ``label()`` derives from the descriptor catalog or a
    unit that ``unit()`` returns.  Without this test an English reader would be
    shown a Portuguese label and nothing would fail.
    """

    def composed(self):
        from biomolexplorer.admet_card import LABELS, METHODS, NOTICES, ORIGINS
        from biomolexplorer.admet_config import DESCRIPTORS
        from biomolexplorer.ui.admet_card import DOMAIN, HELP, MISSING, STATES, TITLES
        strings = {MISSING, *TITLES.values(), *STATES.values(), *DOMAIN.values(),
                   *ORIGINS.values(), *METHODS.values(), *NOTICES.values()}
        strings.update(name for name, _ in HELP)
        strings.update(text for _, text in HELP)
        for key in (*LABELS, *DESCRIPTORS):
            strings.add(label(key))
            if unit(key):
                strings.add(unit(key))
        return {text for text in strings if text}

    def test_every_composed_label_unit_and_method_is_in_the_english_catalog(self):
        from biomolexplorer.i18n import dictionary
        english = dictionary('en')
        missing = sorted(text for text in self.composed() if text not in english)
        self.assertEqual(missing, [], 'absent from en.json')

    def test_the_portuguese_catalog_maps_the_english_string_back(self):
        from biomolexplorer.i18n import dictionary
        english, portuguese = dictionary('en'), dictionary('pt')
        missing = sorted(english[text] for text in self.composed()
                         if text in english and english[text] != text and english[text] not in portuguese)
        self.assertEqual(missing, [], 'absent from pt.json')


    def test_a_whole_card_renders_in_english_with_no_portuguese_left(self):
        from biomolexplorer.ui.admet_card import controls
        from biomolexplorer.ui.localization import Translator
        english = Translator('en')
        accents = set('ãõçáéíóúâêôà')
        row = dict(ROW, ML_Pgp_Broccatelli=0.48, ML_BBB_Martins=0.61,
                   ADMET_warnings='Charged structure: pH-dependent permeability is not modeled')
        shown = texts(controls(row, TRAINED))
        remaining = [text for text in shown if accents & set(text) and accents & set(english(text))]
        self.assertEqual(remaining, [])


class ViewerTests(unittest.TestCase):
    """The viewer builds the card for an EGG result and the flat list for a graph."""

    def test_the_egg_card_replaces_the_flat_column_list(self):
        import inspect
        from biomolexplorer.ui import results_viewer
        source = inspect.getsource(results_viewer.ResultsViewer.select)
        self.assertIn("if self.data['kind']=='egg':", source)
        self.assertIn('admet_controls', source)
        # The graph viewer keeps its own labels; the card is ADMET-only.
        self.assertIn('registrado no Full Graph', source)


if __name__ == '__main__':
    unittest.main()
