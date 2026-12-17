"""Comparing the analyses of a composed EGG, file by file, without electing one (#110)."""
import asyncio
import json
import unittest
from types import SimpleNamespace

from biomolexplorer.admet_comparison import (COORDINATE, HYPOTHESIS, KINDS, classify,
                                             comparison, differing, hypothesis)
from biomolexplorer.admet_composition import compose
import test_results_display as fixtures

REPORT_A = {'configuration': {'admet_profile': 'oral', 'admet_mode': 'filter', 'prediction_backend': 'rdkit',
                              'rule_set': 'oral', 'max_rule_violations': 1, 'alert_policy': 'annotate',
                              'alert_catalogs': ['PAINS', 'BRENK'], 'bbb_target': 'any', 'hia_target': 'HIA+'},
            'provider': {'provider': 'RDKit', 'version': '2024.03.5'},
            'evaluated': 300, 'selected': 42, 'output': 42, 'schema_version': 3,
            'methods': {'BBB': 'Local legacy ellipse'}, 'limitations': ['Hypotheses, not certification']}
REPORT_B = {'configuration': dict(REPORT_A['configuration'], admet_profile='cns', rule_set='none',
                                  bbb_target='BBB+', hia_target='any'),
            'provider': {'provider': 'ADMET-AI', 'version': '2.0.0'},
            'evaluated': 180, 'selected': 97, 'output': 180, 'schema_version': 3}


def part(label, rows):
    """One included file: id, coordinates and classes, as compose expects."""
    return {'path': '/' + label + '.csv', 'label': label,
            'nodes': [{'id': identifier, 'x': x, 'y': y,
                       'properties': {'molecule_chembl_id': identifier, 'BBB': bbb, 'HIA': hia}}
                      for identifier, x, y, bbb, hia in rows]}


class ClassificationTests(unittest.TestCase):
    def record(self, x=10.0, y=1.0, bbb='BBB+', hia='HIA+', node='N'):
        return {'node': node, 'sets': ['f'], 'paths': ['/f.csv'], 'x': x, 'y': y, 'BBB': bbb, 'HIA': hia}

    def test_a_coordinate_disagreement_is_named_as_one(self):
        self.assertEqual(classify([self.record(x=10.0), self.record(x=99.0)]), (COORDINATE,))

    def test_each_class_is_named_separately_and_a_combination_lists_both(self):
        self.assertEqual(classify([self.record(bbb='BBB+'), self.record(bbb='BBB-')]), ('BBB',))
        self.assertEqual(classify([self.record(hia='HIA+'), self.record(hia='HIA-')]), ('HIA',))
        self.assertEqual(classify([self.record(x=10.0, bbb='BBB+', hia='HIA+'),
                                   self.record(x=99.0, bbb='BBB-', hia='HIA-')]),
                         (COORDINATE, 'BBB', 'HIA'))

    def test_an_absent_class_is_a_disagreement_with_a_declared_one(self):
        self.assertEqual(classify([self.record(bbb='BBB+'), self.record(bbb=None)]), ('BBB',))

    def test_records_that_agree_produce_no_kind(self):
        self.assertEqual(classify([self.record(), self.record(node='M')]), ())
        # Rounding matches what the composition compares, so equal points agree.
        self.assertEqual(classify([self.record(x=10.0000000001), self.record(x=10.0)]), ())


class HypothesisTests(unittest.TestCase):
    def test_the_hypothesis_of_one_file_comes_from_its_own_report(self):
        result = hypothesis(REPORT_A)
        self.assertTrue(result['available'])
        self.assertEqual(result['configuration']['admet_profile'], 'oral')
        self.assertEqual(result['provider'], 'RDKit')
        self.assertEqual(result['version'], '2024.03.5')
        self.assertEqual((result['evaluated'], result['selected'], result['output']), (300, 42, 42))

    def test_a_file_without_a_report_declares_the_hypothesis_unknown(self):
        for empty in (None, {}):
            result = hypothesis(empty)
            self.assertFalse(result['available'])
            self.assertEqual(result['configuration'], {})
            self.assertIsNone(result['provider'])
            self.assertIsNone(result['evaluated'])

    def test_the_fields_the_files_disagree_on_are_named(self):
        files = [{'label': 'A', 'hypothesis': hypothesis(REPORT_A)},
                 {'label': 'B', 'hypothesis': hypothesis(REPORT_B)}]
        result = differing(files)
        self.assertEqual(set(result['fields']), {'admet_profile', 'rule_set', 'bbb_target', 'hia_target'})
        self.assertEqual(result['unknown'], [])

    def test_a_file_with_no_report_is_listed_apart_and_not_compared(self):
        files = [{'label': 'A', 'hypothesis': hypothesis(REPORT_A)},
                 {'label': 'B', 'hypothesis': hypothesis(None)}]
        result = differing(files)
        self.assertEqual(result['fields'], [])
        self.assertEqual(result['unknown'], ['B'])


class ComparisonTests(unittest.TestCase):
    def composed(self):
        return compose([part('um', [('A', 20.0, 1.0, 'BBB+', 'HIA+'), ('B', 10.0, 4.0, 'BBB-', 'HIA+'),
                                    ('C', 150.0, 0.0, 'BBB-', 'HIA-')]),
                        part('dois', [('A', 20.0, 1.0, 'BBB+', 'HIA+'), ('B', 99.0, 2.0, 'BBB+', 'HIA+'),
                                      ('D', 60.0, 3.0, 'BBB+', 'HIA+')])])

    def test_the_composition_keeps_both_sides_of_every_disagreement(self):
        composed = self.composed()
        self.assertEqual(composed['agreed'], ['A'])
        self.assertEqual([entry['id'] for entry in composed['divergent']], ['B'])
        records = composed['divergent'][0]['records']
        self.assertEqual(len(records), 2)
        self.assertEqual([record['sets'] for record in records], [['um'], ['dois']])
        self.assertEqual(sorted(record['x'] for record in records), [10.0, 99.0])
        # Each point of the divergent compound carries the whole disagreement.
        points = {node['id']: node for node in composed['nodes']}
        for name in ('B · um', 'B · dois'):
            self.assertIs(points[name]['divergence'], composed['divergent'][0])
        self.assertNotIn('divergence', points['A'])
        self.assertEqual({record['node'] for record in records}, {'B · um', 'B · dois'})

    def test_the_comparison_counts_each_kind_and_says_they_overlap(self):
        result = comparison(self.composed(), {'/um.csv': REPORT_A, '/dois.csv': REPORT_B})
        counts = result['counts']
        self.assertEqual(counts['files'], 2)
        self.assertEqual(counts['agreed'], 1)
        self.assertEqual(counts['divergent'], 1)
        self.assertEqual(counts[COORDINATE], 1)
        self.assertEqual(counts['BBB'], 1)
        self.assertEqual(counts['HIA'], 0)
        self.assertEqual(counts['combined'], 1)
        # The kinds are not a partition: their sum exceeds the compound count.
        self.assertGreater(sum(counts[kind] for kind in KINDS), counts['divergent'])

    def test_each_file_keeps_its_own_hypothesis_and_none_is_elected(self):
        result = comparison(self.composed(), {'/um.csv': REPORT_A, '/dois.csv': REPORT_B})
        self.assertEqual([entry['label'] for entry in result['files']], ['um', 'dois'])
        self.assertEqual(result['files'][0]['hypothesis']['configuration']['admet_profile'], 'oral')
        self.assertEqual(result['files'][1]['hypothesis']['configuration']['admet_profile'], 'cns')
        self.assertIn('admet_profile', result['differing']['fields'])
        # No aggregate of the two analyses is reported.
        for forbidden in ('selected', 'evaluated', 'rate', 'selection'):
            self.assertNotIn(forbidden, result['counts'], forbidden)

    def test_a_missing_report_does_not_remove_the_file_from_the_comparison(self):
        result = comparison(self.composed(), {'/um.csv': REPORT_A})
        self.assertEqual(len(result['files']), 2)
        self.assertFalse(result['files'][1]['hypothesis']['available'])
        self.assertEqual(result['differing']['unknown'], ['dois'])

    def test_the_longest_lists_are_capped_and_the_remainder_is_declared(self):
        rows = [(f'M{index}', float(index), 1.0, 'BBB+', 'HIA+') for index in range(5)]
        moved = [(name, x + 1, y, 'BBB-', hia) for name, x, y, _, hia in rows]
        composed = compose([part('um', rows), part('dois', moved)])
        result = comparison(composed, {}, limit=2)
        self.assertEqual(len(result['divergent']), 2)
        self.assertEqual(result['truncated']['divergent'], 3)
        self.assertEqual(result['counts']['divergent'], 5)

    def test_one_file_alone_has_nothing_to_compare(self):
        composed = compose([part('um', [('A', 20.0, 1.0, 'BBB+', 'HIA+')])])
        result = comparison(composed, {'/um.csv': REPORT_A})
        self.assertEqual(result['counts']['agreed'], 0)
        self.assertEqual(result['counts']['divergent'], 0)
        self.assertEqual(result['differing']['fields'], [])
        self.assertEqual(len(result['files']), 1)


class ComparisonServiceTests(unittest.TestCase):
    setUp = fixtures.ResultsDisplayTests.setUp
    tearDown = fixtures.ResultsDisplayTests.tearDown
    second_admet_file = fixtures.ResultsDisplayTests.second_admet_file

    def args(self):
        return (self.token, self.pid, self.rid, self.admet['id'])

    def test_every_included_file_keeps_its_report_and_none_is_elected(self):
        other = self.second_admet_file()
        model = self.service.admet_composition(*self.args(), [str(self.admet_csv), other], 'all')
        self.assertIsNone(model['admet_report'])
        self.assertEqual([entry['path'] for entry in model['admet_reports']],
                         [str(self.admet_csv), other])
        # A single file keeps its own report and gains the list of one.
        single = self.service.admet_composition(*self.args(), [str(self.admet_csv)], 'all')
        self.assertEqual(len(single['admet_reports']), 1)
        self.assertEqual(single['admet_reports'][0]['report'], single['admet_report'])

    def test_the_service_reports_the_divergence_of_the_two_fixtures(self):
        other = self.second_admet_file()
        result = self.service.admet_comparison(*self.args(), [str(self.admet_csv), other], 'all')
        self.assertEqual(result['counts']['agreed'], 1)
        self.assertEqual([entry['id'] for entry in result['divergent']], ['B'])
        # B is at (10,4) BBB- in one file and (99,2) BBB+ in the other.
        self.assertEqual(result['divergent'][0]['kinds'], [COORDINATE, 'BBB'])
        self.assertEqual(result['counts']['combined'], 1)
        self.assertEqual(result['counts']['HIA'], 0)
        self.assertEqual(result['subset'], 'all')
        self.assertEqual(result['points'], len(
            self.service.admet_composition(*self.args(), [str(self.admet_csv), other], 'all')['nodes']))

    def test_the_comparison_honours_the_displayed_filter(self):
        other = self.second_admet_file()
        result = self.service.admet_comparison(*self.args(), [str(self.admet_csv), other], 'BBB+')
        # With BBB+ on screen only one side of B remains, so it no longer
        # diverges: the comparison describes what is displayed.
        self.assertEqual(result['subset'], 'BBB+')
        self.assertEqual([entry['id'] for entry in result['divergent']], [])
        self.assertEqual(result['counts']['agreed'], 1)

    def test_an_unauthorized_file_and_an_invalid_limit_are_refused(self):
        from biomolexplorer.workspace import AccessDenied
        other = self.second_admet_file()
        with self.assertRaises(AccessDenied):
            self.service.admet_comparison(*self.args(), [str(self.admet_csv), '/etc/passwd'], 'all')
        for limit in (0, -1, 1001, 1.5, True, '20'):
            with self.assertRaises(ValueError, msg=limit):
                self.service.admet_comparison(*self.args(), [str(self.admet_csv), other], 'all', limit=limit)


@unittest.skipIf(fixtures.StageResults is None, 'Install ui extra')
class ComparisonPanelTests(unittest.TestCase):
    setUp = fixtures.ResultsDisplayTests.setUp
    tearDown = fixtures.ResultsDisplayTests.tearDown
    ui = fixtures.ResultsDisplayTests.ui
    second_admet_file = fixtures.ResultsDisplayTests.second_admet_file

    def composed_results(self, language=None):
        from biomolexplorer.ui.stage_results import StageResults
        other = self.second_admet_file()
        interface = self.ui()
        if language is not None:
            # The app puts a localizing page between the panel and Flet. The
            # panel asks it for the language when it composes a sentence, and
            # the page translates the controls it is about to show.
            from biomolexplorer.ui.localization import LocalizedPage
            interface.page = LocalizedPage(interface.page, language)
        stage = self.store.get_run(self.token, self.rid)['stages'][1]
        results = StageResults(interface, self.pid, self.rid, stage, True)
        asyncio.run(results.load())
        results.dataset.value = other
        asyncio.run(results.select_dataset(None))
        asyncio.run(results.include_dataset(SimpleNamespace()))
        return results, other

    def texts(self, controls):
        found = []
        stack = list(controls)
        while stack:
            control = stack.pop(0)
            value = getattr(control, 'value', None)
            if isinstance(value, str):
                found.append(value)
            content = getattr(control, 'content', None)
            if isinstance(content, str):
                found.append(content)
            for attribute in ('controls', 'content', 'title', 'subtitle', 'rows', 'cells', 'columns'):
                child = getattr(control, attribute, None)
                if isinstance(child, list):
                    stack.extend(child)
                elif child is not None and hasattr(child, '__dict__'):
                    stack.append(child)
        return found

    def test_a_composition_shows_one_summary_per_file_and_one_comparison(self):
        results, other = self.composed_results()
        self.assertEqual(len(results.summary_panels), 2)
        self.assertEqual([panel.filename for panel in results.summary_panels],
                         [str(self.admet_csv), other])
        self.assertIsNotNone(results.comparison_panel)
        # Plot, comparison, then one summary per included file.
        self.assertIs(results.graph.controls[1], results.comparison_panel.tile)
        self.assertIs(results.graph.controls[2], results.summary_panels[0].tile)
        self.assertIs(results.graph.controls[3], results.summary_panels[1].tile)
        # Each panel counts its own file, so each is valid on its own.
        self.assertTrue(all(panel.valid() for panel in results.summary_panels))

    def test_one_file_keeps_the_layout_and_the_single_report_button(self):
        import flet as ft
        from biomolexplorer.ui.stage_results import StageResults
        interface = self.ui()
        stage = self.store.get_run(self.token, self.rid)['stages'][1]
        results = StageResults(interface, self.pid, self.rid, stage, True)
        asyncio.run(results.load())
        self.assertIsNone(results.comparison_panel)
        self.assertEqual(len(results.graph.controls), 2)
        self.assertIs(results.graph.controls[1], results.summary_panel.tile)
        labels = [button.content for button in results.child.actions if isinstance(button, ft.Button)]
        self.assertNotIn('Baixar critérios e métodos de cada arquivo', labels)

    def test_the_footer_of_a_composition_carries_no_global_class_count(self):
        results, _ = self.composed_results()
        footer = results.child.summary.value
        self.assertIn('2 análises incluídas', footer)
        self.assertIn('em comum: 1', footer)
        self.assertIn('discordantes: 1', footer)
        for forbidden in ('BBB+:', 'BBB−:', 'compostos ·'):
            self.assertNotIn(forbidden, footer, forbidden)

    def test_the_comparison_waits_for_the_reader_and_then_lists_the_divergence(self):
        results, _ = self.composed_results()
        panel = results.comparison_panel
        self.assertIsNone(panel.comparison)
        self.assertEqual(panel.body.controls, [])
        asyncio.run(panel.toggle(SimpleNamespace(data='false')))
        self.assertIsNone(panel.comparison)
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        self.assertIsNotNone(panel.comparison)
        rendered = ' '.join(self.texts(panel.body.controls))
        self.assertIn('Hipótese de cada arquivo incluído', rendered)
        self.assertIn('Coordenada (TPSA/WLOGP)', rendered)
        self.assertIn('Classe BBB', rendered)
        self.assertIn('B', rendered)
        self.assertIn('Nenhum arquivo é eleito', rendered)
        # A second expansion does not recompute.
        computed = panel.comparison
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        self.assertIs(panel.comparison, computed)

    def test_the_panel_navigates_from_a_divergent_record_to_its_point(self):
        import flet as ft
        results, _ = self.composed_results()
        panel = results.comparison_panel
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        found = []
        stack = list(panel.body.controls)
        while stack:
            control = stack.pop(0)
            if isinstance(control, ft.TextButton):
                found.append(control)
            for attribute in ('controls', 'content'):
                child = getattr(control, attribute, None)
                if isinstance(child, list):
                    stack.extend(child)
                elif child is not None and hasattr(child, '__dict__'):
                    stack.append(child)
        self.assertTrue(found)
        target = next(button for button in found if str(button.content).startswith('B · '))
        asyncio.run(target.on_click(SimpleNamespace()))
        self.assertEqual(results.child.selected, str(target.content))

    def test_the_card_of_a_divergent_point_shows_every_side(self):
        results, _ = self.composed_results()
        viewer = results.child
        point = next(name for name in viewer.nodes if name.startswith('B · '))
        asyncio.run(viewer.select(point, show_popup=False))
        rendered = ' '.join(self.texts(viewer.details.controls))
        self.assertIn('Este composto recebeu registros discordantes', rendered)
        self.assertIn('Nenhum arquivo é eleito', rendered)
        # Both coordinates appear, so neither side is presented as the record.
        self.assertIn('10', rendered)
        self.assertIn('99', rendered)
        # A compound the files agree on carries no such block.
        asyncio.run(viewer.select('A', show_popup=False))
        self.assertNotIn('registros discordantes', ' '.join(self.texts(viewer.details.controls)))

    def reports(self, *stems):
        """Give the fixture files the `_admet_report.json` a real run writes."""
        from biomolexplorer.stage_cache import artifact_manifest
        run = self.store.get_run(self.token, self.rid)
        stage = run['stages'][1]
        for stem, report in zip(stems, (REPORT_A, REPORT_B)):
            path = self.admet_csv.parent / (stem + '_admet_report.json')
            path.write_text(json.dumps(report, ensure_ascii=False))
            stage['artifacts'].append(str(path))
        stage['artifact_manifest'] = artifact_manifest(stage['artifacts'])
        with self.store.connect() as db:
            db.execute('UPDATE runs SET stages=? WHERE id=?', (json.dumps(run['stages']), self.rid))

    def test_the_methods_download_of_a_composition_carries_every_report(self):
        import flet as ft
        self.reports('admet', 'admet_pubchem')
        results, other = self.composed_results()
        reported = [entry for entry in results.child.data['admet_reports'] if entry['report']]
        self.assertEqual(len(reported), 2)
        self.assertIsNone(results.child.data['admet_report'])
        button = next(b for b in results.child.actions if isinstance(b, ft.Button)
                      and b.content == 'Baixar critérios e métodos de cada arquivo')
        asyncio.run(button.on_click(SimpleNamespace()))
        payload = json.loads(results.ui.saved[-1]['src_bytes'].decode())
        self.assertEqual([entry['path'] for entry in payload['files']], [str(self.admet_csv), other])

    def test_the_whole_comparison_renders_in_english(self):
        """The audit reads literals; a sentence composed at run time needs this.

        Every line of the panel but the file names, the compound identifiers and
        the recorded configuration values is this project's own text, so none of
        it may reach an English reader in Portuguese.
        """
        from biomolexplorer.ui.localization import Translator
        self.reports('admet', 'admet_pubchem')
        results, _ = self.composed_results()
        panel = results.comparison_panel
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        english = Translator('en')
        accents = set('ãõçáéíóúâêôà')
        shown = self.texts(panel.body.controls)
        remaining = [text for text in shown if accents & set(text) and accents & set(english(text))]
        self.assertEqual(remaining, [])

    def test_no_label_of_this_panel_reaches_an_english_reader_in_portuguese(self):
        """The audit reads literals, and only those an accent gives away.

        Two of this panel's labels escaped it: one carries no accent, so the
        audit never looked at it, and the other sits in a table cell marked
        verbatim, which protects data from translation and was protecting our
        own vocabulary with it. The check therefore renders the panel through
        the page that localizes it, and names the vocabulary itself rather
        than looking for accents.
        """
        from biomolexplorer.result_files import FILTERS
        from biomolexplorer.ui.admet_comparison import FIELD_LABELS, KIND_LABELS, UNKNOWN
        self.reports('admet', 'admet_pubchem')
        results, other = self.composed_results('en')
        panel = results.comparison_panel
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        results.ui.page.localize(panel.body.controls)
        shown = self.texts(panel.body.controls)
        vocabulary = (set(FIELD_LABELS.values()) | set(KIND_LABELS.values())
                      | set(FILTERS.values()) | {UNKNOWN, 'Sim', 'Não'})
        self.assertEqual(sorted(term for term in vocabulary
                                if any(term in text for text in shown)), [])
        # The data the panel compares is not translated with its labels: the
        # name of every included file and the id of every compound stand.
        self.assertTrue(all(any(entry['label'] in text for text in shown)
                            for entry in panel.comparison['files']))
        self.assertIn('B', shown)

    def test_the_comparison_export_names_the_files_and_the_filter(self):
        results, _ = self.composed_results()
        panel = results.comparison_panel
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        export = panel.export()
        asyncio.run(export.on_click(SimpleNamespace()))
        saved = results.ui.saved[-1]
        from biomolexplorer.artifact_naming import parse_filename
        parsed = parse_filename(saved['file_name'])
        self.assertEqual(parsed['extension'], 'json')
        payload = json.loads(saved['src_bytes'].decode())
        self.assertEqual(len(payload['files']), 2)
        self.assertEqual(payload['subset'], 'all')
        self.assertEqual([entry['id'] for entry in payload['divergent']], ['B'])


if __name__ == '__main__':
    unittest.main()
