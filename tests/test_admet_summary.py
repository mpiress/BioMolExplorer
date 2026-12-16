"""Counts of an ADMET analysis read from its own rows, not from the plot (#108)."""
import csv
import json
import unittest
from pathlib import Path

from biomolexplorer.admet_summary import (UNAVAILABLE, Distribution, alert_entries, classification,
                                          criterion, flag, number, plottable, split_reasons, summarize)
from biomolexplorer.result_files import DISPLAY_METHODS
from biomolexplorer.workspace import AccessDenied
import test_results_display as fixtures

HEADER = ('molecule_chembl_id,canonical_smiles,TPSA,WLOGP,MW,BBB,HIA,'
          'ADMET_selected,ADMET_reasons,StructuralAlerts\n')


class FieldReadingTests(unittest.TestCase):
    def test_absent_and_unreadable_numbers_are_not_zero(self):
        self.assertEqual(number('20.5'), 20.5)
        self.assertEqual(number(0), 0.0)
        for empty in ('', '   ', None, 'nan', 'NaN', 'inf', '-inf', 'n/a', float('nan'), float('inf'), True):
            self.assertIsNone(number(empty), empty)

    def test_selection_flag_reads_both_spellings_and_refuses_to_guess(self):
        for value in ('True', 'true', '1', 'sim', True):
            self.assertIs(flag(value), True, value)
        for value in ('False', 'false', '0', 'nao', False):
            self.assertIs(flag(value), False, value)
        for value in ('', None, 'maybe', '2'):
            self.assertIsNone(flag(value), value)

    def test_a_missing_class_is_unavailable_and_never_the_negative(self):
        self.assertEqual(classification({'BBB': 'BBB+'}, 'BBB'), 'BBB+')
        self.assertEqual(classification({'BBB': 'BBB-'}, 'BBB'), 'BBB-')
        for record in ({}, {'BBB': ''}, {'BBB': 'unknown'}, {'BBB': None}, {'BBB': 'HIA+'}):
            self.assertEqual(classification(record, 'BBB'), UNAVAILABLE, record)

    def test_a_point_of_the_plot_needs_both_finite_coordinates(self):
        self.assertTrue(plottable({'TPSA': '20', 'WLOGP': '-1.5'}))
        for record in ({'TPSA': '20'}, {'WLOGP': '1'}, {'TPSA': '', 'WLOGP': '1'}, {'TPSA': 'nan', 'WLOGP': '1'}):
            self.assertFalse(plottable(record), record)


class ReasonSplittingTests(unittest.TestCase):
    def test_the_alert_reason_keeps_its_own_list_of_matches(self):
        text = 'BBB: requer BBB+; Alertas estruturais: PAINS: quinone_A; BRENK: nitro_group; Lipinski: violações acima de 0'
        self.assertEqual(split_reasons(text), [
            'BBB: requer BBB+',
            'Alertas estruturais: PAINS: quinone_A; BRENK: nitro_group',
            'Lipinski: violações acima de 0'])
        self.assertEqual([criterion(r) for r in split_reasons(text)],
                         ['BBB', 'Alertas estruturais', 'Lipinski'])

    def test_legacy_and_property_limit_reasons_are_their_own_criteria(self):
        text = 'Legacy structural exclusion (not measured toxicity); MW: fora do intervalo; QED: valor indisponível'
        self.assertEqual(len(split_reasons(text)), 3)
        self.assertEqual([criterion(r) for r in split_reasons(text)],
                         ['Legacy structural exclusion (not measured toxicity)', 'MW', 'QED'])

    def test_empty_reasons_produce_no_criterion(self):
        for text in ('', None, '; ', '  '):
            self.assertEqual(split_reasons(text), [], text)

    def test_alert_entries_separate_catalog_from_description(self):
        self.assertEqual(alert_entries('PAINS: quinone_A; BRENK: nitro_group'),
                         [('PAINS', 'quinone_A'), ('BRENK', 'nitro_group')])
        self.assertEqual(alert_entries(''), [])


class DistributionTests(unittest.TestCase):
    def test_streaming_range_mean_and_deviation_ignore_missing_values(self):
        distribution = Distribution()
        for value in ('2', '4', '4', '4', '5', '5', '7', '9', '', 'nan'):
            distribution.add(value)
        report = distribution.report()
        self.assertEqual((report['count'], report['missing']), (8, 2))
        self.assertEqual((report['minimum'], report['maximum']), (2.0, 9.0))
        self.assertAlmostEqual(report['mean'], 5.0)
        self.assertAlmostEqual(report['deviation'], 2.138089935299395)

    def test_a_column_with_no_value_reports_no_mean_instead_of_zero(self):
        distribution = Distribution()
        distribution.add('')
        report = distribution.report()
        self.assertEqual((report['count'], report['missing']), (0, 1))
        self.assertIsNone(report['mean'])
        self.assertIsNone(report['minimum'])
        self.assertIsNone(report['deviation'])


class SummaryTests(unittest.TestCase):
    def records(self):
        return [
            dict(molecule_chembl_id='A', TPSA='20', WLOGP='1', MW='180', BBB='BBB+', HIA='HIA+',
                 ADMET_selected='True', ADMET_reasons='', StructuralAlerts=''),
            dict(molecule_chembl_id='B', TPSA='10', WLOGP='4', MW='300', BBB='BBB-', HIA='HIA+',
                 ADMET_selected='False', ADMET_reasons='BBB: requer BBB+', StructuralAlerts=''),
            dict(molecule_chembl_id='C', TPSA='150', WLOGP='0', MW='520', BBB='BBB-', HIA='HIA-',
                 ADMET_selected='False', ADMET_reasons='BBB: requer BBB+; Lipinski: violações acima de 0',
                 StructuralAlerts='BRENK: nitro_group'),
            # No coordinates: a row of the table that never becomes a point.
            dict(molecule_chembl_id='D', TPSA='', WLOGP='', MW='', BBB='', HIA='',
                 ADMET_selected='', ADMET_reasons='', StructuralAlerts=''),
        ]

    def test_rows_points_selection_and_classes_are_four_different_counts(self):
        summary = summarize(self.records())
        self.assertEqual(summary['counts'], {'rows': 4, 'plottable': 3, 'not_plottable': 1,
                                             'selected': 1, 'rejected': 2, 'selection_unavailable': 1})
        self.assertEqual(summary['classes']['BBB'], {'BBB+': 1, 'BBB-': 2, UNAVAILABLE: 1})
        self.assertEqual(summary['classes']['HIA'], {'HIA+': 2, 'HIA-': 1, UNAVAILABLE: 1})

    def test_the_matrix_keeps_unavailable_apart_and_sums_to_the_rows(self):
        summary = summarize(self.records())
        cells = {(c['BBB'], c['HIA']): c['count'] for c in summary['matrix']}
        self.assertEqual(cells, {('BBB+', 'HIA+'): 1, ('BBB-', 'HIA+'): 1,
                                 ('BBB-', 'HIA-'): 1, (UNAVAILABLE, UNAVAILABLE): 1})
        self.assertEqual(sum(cells.values()), summary['counts']['rows'])

    def test_criteria_and_alerts_are_counted_per_compound(self):
        summary = summarize(self.records())
        self.assertEqual({item['name']: item['count'] for item in summary['criteria']},
                         {'BBB': 2, 'Lipinski': 1})
        self.assertEqual(summary['alerts']['compounds'], 1)
        self.assertEqual(summary['alerts']['catalogs'], [{'name': 'BRENK', 'count': 1}])
        self.assertEqual(summary['alerts']['descriptions'], [{'name': 'BRENK: nitro_group', 'count': 1}])

    def test_a_column_the_file_lacks_is_absent_not_fully_missing(self):
        columns = ['molecule_chembl_id', 'TPSA', 'WLOGP', 'BBB', 'HIA']
        summary = summarize(self.records(), columns=columns)
        self.assertNotIn('MW', summary['descriptors'])
        self.assertIn('MW', summary['absent_columns'])
        self.assertIn('QED', summary['absent_columns'])
        self.assertEqual(summary['descriptors']['TPSA']['count'], 3)
        self.assertEqual(summary['descriptors']['TPSA']['missing'], 1)

    def test_an_empty_table_counts_nothing_and_claims_nothing(self):
        summary = summarize([], columns=list(HEADER.strip().split(',')))
        self.assertEqual(summary['counts'], {'rows': 0, 'plottable': 0, 'not_plottable': 0,
                                             'selected': 0, 'rejected': 0, 'selection_unavailable': 0})
        self.assertEqual(summary['matrix'], [])
        self.assertEqual(summary['criteria'], [])
        self.assertIsNone(summary['descriptors']['TPSA']['mean'])

    def test_reasons_are_capped_and_the_remainder_is_declared(self):
        records = [dict(ADMET_reasons='MW: fora do intervalo') for _ in range(3)]
        records += [dict(ADMET_reasons='QED: valor indisponível')]
        summary = summarize(records, limit=1)
        self.assertEqual(summary['reasons'], [{'name': 'MW: fora do intervalo', 'count': 3}])
        self.assertEqual(summary['truncated']['reasons'], 1)
        # The criteria list is never capped: it is bounded by the criteria.
        self.assertEqual(len(summary['criteria']), 2)


class SummaryServiceTests(unittest.TestCase):
    setUp = fixtures.ResultsDisplayTests.setUp
    tearDown = fixtures.ResultsDisplayTests.tearDown

    def add(self, name, body):
        path = Path(self.admet_csv).with_name(name)
        path.write_text(body)
        with self.store.connect() as db:
            run = self.store.get_run(self.token, self.rid)
            run['stages'][1]['artifacts'].append(str(path))
            db.execute('UPDATE runs SET stages=? WHERE id=?', (json.dumps(run['stages']), self.rid))
        return path

    def batch(self):
        """A filtered main table and the evaluated table of the same batch.

        These are the names the worker writes (``<stem>`` and
        ``<stem>_evaluated``); a published artifact resolves to the same stem
        through its recorded legacy name.
        """
        selected = self.add('mol.csv', HEADER +
            'A,CCO,20,1,180,BBB+,HIA+,True,,\n')
        evaluated = self.add('mol_evaluated.csv', HEADER +
            'A,CCO,20,1,180,BBB+,HIA+,True,,\n'
            'B,CCC,10,4,300,BBB-,HIA+,False,BBB: requer BBB+,\n'
            'C,O,,,520,BBB-,HIA-,False,Lipinski: violações acima de 0,BRENK: nitro_group\n')
        return selected, evaluated

    def test_the_summary_counts_the_evaluated_table_not_the_open_file(self):
        selected, evaluated = self.batch()
        summary = self.service.admet_summary(self.token, self.pid, self.rid, self.admet['id'], str(selected))
        self.assertEqual(summary['source']['path'], str(evaluated))
        self.assertTrue(summary['source']['evaluated'])
        self.assertTrue(summary['source']['whole_batch'])
        self.assertEqual(summary['source']['requested'], str(selected))
        # Three rows of the batch, two of which the hypothesis rejected, and one
        # row that the EGG plot never shows.
        self.assertEqual(summary['counts']['rows'], 3)
        self.assertEqual(summary['counts']['selected'], 1)
        self.assertEqual(summary['counts']['rejected'], 2)
        self.assertEqual(summary['counts']['not_plottable'], 1)

    def test_without_an_evaluated_table_the_summary_declares_its_own_denominator(self):
        summary = self.service.admet_summary(self.token, self.pid, self.rid, self.admet['id'], str(self.admet_csv))
        self.assertEqual(summary['source']['path'], str(self.admet_csv))
        self.assertFalse(summary['source']['evaluated'])
        self.assertFalse(summary['source']['whole_batch'])
        self.assertEqual(summary['counts']['rows'], 3)
        # The fixture declares no selection column at all.
        self.assertEqual(summary['counts']['selection_unavailable'], 3)
        self.assertEqual(summary['classes']['BBB'], {'BBB+': 1, 'BBB-': 2, UNAVAILABLE: 0})

    def test_the_batch_is_the_same_directory_and_stem_only(self):
        selected, evaluated = self.batch()
        other = self.add('other_evaluated.csv', HEADER + 'Z,CCO,20,1,180,BBB+,HIA+,True,,\n')
        summary = self.service.admet_summary(self.token, self.pid, self.rid, self.admet['id'], str(selected))
        self.assertEqual(summary['source']['path'], str(evaluated))
        self.assertNotEqual(summary['source']['path'], str(other))

    def test_a_published_batch_resolves_through_its_recorded_legacy_name(self):
        """What a real project holds: canonical names plus a publication manifest."""
        from biomolexplorer.artifact_naming import assign_block_ids, publish, publication_metadata
        selected, evaluated = self.batch()
        root = Path(self.admet_csv).parent
        stage = dict(self.admet)
        assign_block_ids([stage])
        published = publish(stage, [str(selected), str(evaluated)], root)
        names = {Path(path).name for path in published}
        self.assertEqual(names, {'B01__admet__compounds.csv', 'B01__admet__evaluated.csv'})
        self.assertEqual(publication_metadata(root / 'B01__admet__evaluated.csv')['legacy_name'],
                         'mol_evaluated.csv')
        with self.store.connect() as db:
            run = self.store.get_run(self.token, self.rid)
            run['stages'][1]['artifacts'] = [str(self.admet_csv)] + [str(p) for p in published]
            db.execute('UPDATE runs SET stages=? WHERE id=?', (json.dumps(run['stages']), self.rid))
        summary = self.service.admet_summary(self.token, self.pid, self.rid, self.admet['id'],
                                             str(root / 'B01__admet__compounds.csv'))
        self.assertEqual(Path(summary['source']['path']).name, 'B01__admet__evaluated.csv')
        self.assertTrue(summary['source']['whole_batch'])
        self.assertEqual(summary['counts']['rows'], 3)

    def test_authorization_and_limits(self):
        args = (self.token, self.pid, self.rid, self.admet['id'], str(self.admet_csv))
        with self.assertRaises(AccessDenied):
            self.service.admet_summary(self.guest, self.pid, self.rid, self.admet['id'], str(self.admet_csv))
        with self.assertRaises(AccessDenied):
            self.service.admet_summary(*args[:-1], str(self.compounds))
        for bad in (0, 101, '20', 1.5, True):
            with self.assertRaises(ValueError):
                self.service.admet_summary(*args, limit=bad)

    def test_a_class_computed_for_display_records_its_method(self):
        path = self.add('imported.csv',
            'molecule_chembl_id,canonical_smiles,TPSA,WLOGP\nA,CCO,20,1\n')
        model = self.service.admet_model(self.token, self.pid, self.rid, self.admet['id'], str(path))
        properties = model['nodes'][0]['properties']
        self.assertEqual(properties['HIA_method'], DISPLAY_METHODS['HIA'])
        self.assertEqual(properties['BBB_method'], DISPLAY_METHODS['BBB'])
        self.assertIn('(computed for display)', properties['BBB_method'])
        # A file that states its own method keeps it.
        stated = self.add('stated.csv',
            'molecule_chembl_id,canonical_smiles,TPSA,WLOGP,BBB,HIA,BBB_method,HIA_method\n'
            'A,CCO,20,1,BBB+,HIA+,worker method,worker method\n')
        model = self.service.admet_model(self.token, self.pid, self.rid, self.admet['id'], str(stated))
        self.assertEqual(model['nodes'][0]['properties']['BBB_method'], 'worker method')


class SummaryPanelTests(unittest.TestCase):
    setUp = fixtures.ResultsDisplayTests.setUp
    tearDown = fixtures.ResultsDisplayTests.tearDown
    ui = fixtures.ResultsDisplayTests.ui

    def results(self):
        import asyncio
        from biomolexplorer.ui.stage_results import StageResults
        interface = self.ui()
        stage = self.store.get_run(self.token, self.rid)['stages'][1]
        results = StageResults(interface, self.pid, self.rid, stage, True)
        asyncio.run(results.load())
        return results

    def test_the_panel_waits_for_the_reader_and_never_delays_the_plot(self):
        import asyncio
        from types import SimpleNamespace
        results = self.results()
        panel = results.summary_panel
        self.assertIsNotNone(panel)
        # The plot is built; the counts are not, until the tile is expanded.
        self.assertIs(results.graph.controls[1], panel.tile)
        self.assertIsNone(panel.summary)
        self.assertEqual(panel.body.controls, [])
        asyncio.run(panel.toggle(SimpleNamespace(data='false')))
        self.assertIsNone(panel.summary)
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        self.assertIsNotNone(panel.summary)
        self.assertEqual(panel.summary['counts']['rows'], 3)
        rendered = ' '.join(getattr(c, 'value', '') or '' for c in panel.body.controls)
        self.assertIn('Linhas da tabela: 3', rendered)
        # A second expansion does not count the file again.
        counted = panel.summary
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        self.assertIs(panel.summary, counted)

    def test_changing_the_displayed_subset_rebuilds_the_panel_for_that_filter(self):
        import asyncio
        results = self.results()
        first = results.summary_panel
        results.subset.value = 'BBB+'
        asyncio.run(results.change_admet(None))
        self.assertIsNot(results.summary_panel, first)
        self.assertFalse(first.valid())
        self.assertEqual(results.summary_panel.subset_label, 'Apenas BBB+')

    def test_the_download_carries_the_counts_methods_and_the_displayed_filter(self):
        import asyncio
        from types import SimpleNamespace
        results = self.results()
        panel = results.summary_panel
        asyncio.run(panel.toggle(SimpleNamespace(data='true')))
        asyncio.run(panel.download(None))
        saved = results.ui.saved[-1]
        payload = json.loads(saved['src_bytes'].decode())
        self.assertEqual(payload['counts'], panel.summary['counts'])
        self.assertEqual(payload['source']['path'], str(self.admet_csv))
        self.assertEqual(payload['displayed_filter'], 'Todos os compostos da tabela')
        self.assertIn('admet_report', payload)
        self.assertTrue(saved['file_name'].endswith('.json'))
        from biomolexplorer.artifact_naming import parse_filename
        self.assertEqual(parse_filename(saved['file_name'])['result_type'], 'Summary')


if __name__ == '__main__':
    unittest.main()
