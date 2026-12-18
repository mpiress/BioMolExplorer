"""The published BOILED-Egg model, and what it costs to feed it our descriptors (#111).

Three things are checked here, in order of what they settle:

1. that the implementation reproduces the two published classifications exactly,
   which is the only evidence that the geometry is the authors' geometry;
2. that the two published parameter sets - normalized foci and denormalized
   ellipse - describe the same ellipse, which is what licenses using either;
3. what happens to that classification when the authors' own descriptors are
   replaced by the ones this project can compute. That last one is a
   measurement, and it is asserted at the value measured so a change in RDKit,
   in OpenBabel or in our own code cannot pass unnoticed.
"""
import math
import unittest

from biomolexplorer.boiled_egg import (BBB, CLASSES, ELLIPSE, FOCI, HIA, METHOD,
                                       NORMALIZATION, PUBLISHED, classify, inside,
                                       margin, performance, reference, trace)

try:
    from biomolexplorer.ui import results_viewer as viewer_module
except ImportError:  # pragma: no cover - the ui extra is optional
    viewer_module = None

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, rdMolDescriptors
    RDLogger.DisableLog('rdApp.*')
except ImportError:  # pragma: no cover - the suite skips what it cannot compute
    Chem = None


class ReferenceTests(unittest.TestCase):
    """The reference sets are the ones the article published."""

    def test_each_dataset_has_the_size_the_article_reports(self):
        self.assertEqual(len(reference(HIA)), 660)
        self.assertEqual(len(reference(BBB)), 260)

    def test_each_dataset_has_the_class_balance_the_article_reports(self):
        for name, positive, negative in ((HIA, 567, 93), (BBB, 156, 104)):
            rows = reference(name)
            self.assertEqual(sum(1 for row in rows if row['class'] == '+'), positive, name)
            self.assertEqual(sum(1 for row in rows if row['class'] == '-'), negative, name)

    def test_every_molecule_carries_a_name_a_smiles_and_both_descriptors(self):
        for name in CLASSES:
            for row in reference(name):
                self.assertTrue(row['name'], name)
                self.assertTrue(row['smiles'], row['name'])
                self.assertIsInstance(row['tpsa'], float)
                self.assertIsInstance(row['wlogp'], float)
                self.assertIn(row['class'], ('+', '-'))

    @unittest.skipIf(Chem is None, 'RDKit is not installed')
    def test_every_published_smiles_is_readable(self):
        unreadable = [row['name'] for name in CLASSES for row in reference(name)
                      if Chem.MolFromSmiles(row['smiles']) is None]
        self.assertEqual(unreadable, [])


class GeometryTests(unittest.TestCase):
    """The two published parameter sets describe one ellipse each."""

    def normalized_from_figure(self, name):
        """The denormalized ellipse of Figure S1/S2, carried into the normalized plane."""
        (centre_x, centre_y), major, minor, degrees = ELLIPSE[name]
        scale_x, scale_y = NORMALIZATION[name]
        angle = math.radians(degrees)
        cos, sin = math.cos(angle), math.sin(angle)
        semi_major, semi_minor = major / 2, minor / 2
        # The conic of the figure's ellipse, rescaled by the normalization.
        a = (cos / semi_major) ** 2 + (sin / semi_minor) ** 2
        b = (sin / semi_major) ** 2 + (cos / semi_minor) ** 2
        c = 2 * cos * sin * (1 / semi_major ** 2 - 1 / semi_minor ** 2)
        a, b, c = a * scale_x ** 2, b * scale_y ** 2, c * scale_x * scale_y
        # Eigenvalues of [[a, c/2], [c/2, b]] give the normalized semi-axes.
        mean, spread = (a + b) / 2, math.hypot((a - b) / 2, c / 2)
        low, high = mean - spread, mean + spread
        new_major, new_minor = 1 / math.sqrt(low), 1 / math.sqrt(high)
        direction = math.atan2(c / 2, low - b)
        focal = math.sqrt(new_major ** 2 - new_minor ** 2)
        centre = (centre_x / scale_x, centre_y / scale_y)
        offset = (focal * math.cos(direction), focal * math.sin(direction))
        return ((centre[0] + offset[0], centre[1] + offset[1]),
                (centre[0] - offset[0], centre[1] - offset[1]), 2 * new_major)

    def test_the_figure_ellipse_and_the_published_foci_agree_within_their_rounding(self):
        for name in CLASSES:
            first, second, diameter = self.normalized_from_figure(name)
            published_first, published_second, published_diameter = FOCI[name]
            pairs = [(first, published_first), (second, published_second)]
            if math.dist(first, published_first) > math.dist(first, published_second):
                pairs = [(first, published_second), (second, published_first)]
            for got, want in pairs:
                self.assertAlmostEqual(got[0], want[0], delta=0.01, msg=name)
                self.assertAlmostEqual(got[1], want[1], delta=0.01, msg=name)
            self.assertAlmostEqual(diameter, published_diameter, delta=0.01, msg=name)

    #: tPSA and WLOGP range each caption of Figure S1 and S2 states for its ellipse.
    EXTENT = {HIA: ((0.0, 142.1), (-2.3, 6.8)), BBB: ((-2.9, 79.1), (0.4, 6.0))}

    @staticmethod
    def extent(outline):
        return ((min(x for x, _ in outline), max(x for x, _ in outline)),
                (min(y for _, y in outline), max(y for _, y in outline)))

    def test_the_figure_parameters_reproduce_the_extent_their_own_caption_states(self):
        """Checks the transcription of ``ELLIPSE`` against the prose beside it."""
        for name in CLASSES:
            (centre_x, centre_y), major, minor, degrees = ELLIPSE[name]
            angle = math.radians(degrees)
            cos, sin = math.cos(angle), math.sin(angle)
            semi_major, semi_minor = major / 2, minor / 2
            reach_x = math.hypot(semi_major * cos, semi_minor * sin)
            reach_y = math.hypot(semi_major * sin, semi_minor * cos)
            (low_x, high_x), (low_y, high_y) = self.EXTENT[name]
            # The captions print one decimal, so this is as tight as it can be.
            self.assertAlmostEqual(centre_x - reach_x, low_x, delta=0.05, msg=name)
            self.assertAlmostEqual(centre_x + reach_x, high_x, delta=0.05, msg=name)
            self.assertAlmostEqual(centre_y - reach_y, low_y, delta=0.05, msg=name)
            self.assertAlmostEqual(centre_y + reach_y, high_y, delta=0.05, msg=name)

    def test_the_drawn_trace_matches_that_extent_within_the_rounding_between_the_sets(self):
        """Looser on purpose: the trace follows the foci, the caption the figure.

        The gap measured here, up to 0.24 on tPSA and 0.05 on WLOGP, is the whole
        visible cost of drawing the boundary that classifies rather than the one
        the figure prints, and it is far below the width of a plotted marker.
        """
        for name in CLASSES:
            (low, high), (floor, ceiling) = self.extent(trace(name, points=4000))
            (low_x, high_x), (low_y, high_y) = self.EXTENT[name]
            self.assertAlmostEqual(low, low_x, delta=0.3, msg=name)
            self.assertAlmostEqual(high, high_x, delta=0.3, msg=name)
            self.assertAlmostEqual(floor, low_y, delta=0.06, msg=name)
            self.assertAlmostEqual(ceiling, high_y, delta=0.06, msg=name)

    def test_every_vertex_of_the_trace_sits_on_the_boundary_the_classifier_uses(self):
        for name in CLASSES:
            offsets = [abs(margin(name, x, y)) for x, y in trace(name, points=360)]
            self.assertLess(max(offsets), 0.01, name)

    def test_the_centre_is_inside_and_a_far_point_is_outside(self):
        for name in CLASSES:
            (centre_x, centre_y), _, _, _ = ELLIPSE[name]
            self.assertTrue(inside(name, centre_x, centre_y), name)
            self.assertFalse(inside(name, 400.0, 12.0), name)

    def test_classify_reports_both_classes_with_their_method(self):
        verdict = classify(63.6, 1.31)
        self.assertEqual(set(verdict), set(CLASSES))
        self.assertTrue(verdict[HIA]['inside'])
        self.assertTrue(verdict[BBB]['inside'])
        for name in CLASSES:
            self.assertEqual(verdict[name]['method'], METHOD)
            self.assertEqual(verdict[name]['inside'], verdict[name]['margin'] < 0)


class PublishedClassificationTests(unittest.TestCase):
    """The implementation reproduces Data S1 and Data S2 exactly."""

    def scored(self, name, x='tpsa', y='wlogp', rows=None):
        rows = rows if rows is not None else reference(name)
        return performance((inside(name, row[x], row[y]), row['class'] == '+')
                           for row in rows)

    def test_it_reproduces_the_published_counts_for_both_datasets(self):
        for name in CLASSES:
            counts = self.scored(name)
            expected = PUBLISHED[name]
            self.assertEqual({key: counts[key] for key in ('TP', 'TN', 'FP', 'FN')},
                             {key: expected[key] for key in ('TP', 'TN', 'FP', 'FN')},
                             name)

    def test_it_reproduces_the_published_scores_for_both_datasets(self):
        for name in CLASSES:
            counts = self.scored(name)
            self.assertAlmostEqual(counts['MCC'], PUBLISHED[name]['MCC'], places=4, msg=name)
            self.assertAlmostEqual(counts['ACC'], PUBLISHED[name]['ACC'], places=4, msg=name)

    def test_performance_scores_a_perfect_and_an_inverted_classification(self):
        self.assertEqual(performance([(True, True), (False, False)])['MCC'], 1.0)
        self.assertEqual(performance([(False, True), (True, False)])['MCC'], -1.0)
        self.assertEqual(performance([])['ACC'], 0.0)

    def test_the_published_counts_rest_on_a_handful_of_borderline_molecules(self):
        """Why no descriptor substitution can be waved through as equivalent.

        Three of the 920 training molecules sit within 0.004 normalized units of
        a trace. The published counts are therefore not robust to a descriptor
        change of any size, and the comparison below has to be made per molecule
        rather than inferred from the scores.
        """
        closest = sorted(abs(margin(name, row['tpsa'], row['wlogp']))
                         for name in CLASSES for row in reference(name))
        self.assertLess(closest[0], 0.001)
        self.assertLess(closest[2], 0.004)


@unittest.skipIf(Chem is None, 'RDKit is not installed')
class DescriptorCompatibilityTests(unittest.TestCase):
    """What the authors' descriptors cost to replace, measured over their own sets.

    Methods S9 asks for tPSA under the strict definition including sulfur and
    phosphorus, and for WLOGP rather than any other log P. Both instructions are
    checked here against the published values, and the second one does not
    survive: no implementation available to this project reproduces the authors'
    WLOGP, so the published performance cannot be claimed for a result computed
    from our descriptors.
    """

    @classmethod
    def setUpClass(cls):
        cls.rows = {}
        for name in CLASSES:
            rows = reference(name)
            for row in rows:
                molecule = Chem.MolFromSmiles(row['smiles'])
                row['tpsa_plain'] = rdMolDescriptors.CalcTPSA(molecule)
                row['tpsa_sp'] = rdMolDescriptors.CalcTPSA(molecule, includeSandP=True)
                row['logp_crippen'] = Crippen.MolLogP(molecule)
            cls.rows[name] = rows

    @staticmethod
    def median(values):
        ordered = sorted(values)
        middle = len(ordered) // 2
        if len(ordered) % 2:
            return ordered[middle]
        return (ordered[middle - 1] + ordered[middle]) / 2

    def test_rdkit_tpsa_must_include_sulfur_and_phosphorus_to_match_the_article(self):
        for name in CLASSES:
            rows = self.rows[name]
            plain = self.median([abs(row['tpsa_plain'] - row['tpsa']) for row in rows])
            including = self.median([abs(row['tpsa_sp'] - row['tpsa']) for row in rows])
            bias = sum(row['tpsa_plain'] - row['tpsa'] for row in rows) / len(rows)
            self.assertLess(bias, -5.0, name)          # excluding S and P underestimates
            self.assertLessEqual(including, plain, name)
            self.assertLess(including, 0.05, name)     # and including them is faithful

    def test_that_tpsa_substitution_leaves_the_published_counts_untouched(self):
        for name in CLASSES:
            counts = performance((inside(name, row['tpsa_sp'], row['wlogp']),
                                  row['class'] == '+') for row in self.rows[name])
            self.assertEqual({key: counts[key] for key in ('TP', 'TN', 'FP', 'FN')},
                             {key: PUBLISHED[name][key] for key in ('TP', 'TN', 'FP', 'FN')},
                             name)

    def test_rdkit_crippen_is_not_the_article_wlogp(self):
        """Both are Wildman-Crippen, and they still disagree by most of a log unit."""
        measured = {name: self.median([abs(row['logp_crippen'] - row['wlogp'])
                                       for row in self.rows[name]]) for name in CLASSES}
        self.assertAlmostEqual(measured[HIA], 0.813, delta=0.02)
        self.assertAlmostEqual(measured[BBB], 0.379, delta=0.02)
        agreeing = sum(1 for name in CLASSES for row in self.rows[name]
                       if abs(row['logp_crippen'] - row['wlogp']) < 0.005)
        self.assertLess(agreeing, 150)   # 127 of 920 at the time of writing

    def test_what_our_descriptors_cost_on_the_article_own_training_sets(self):
        """The number that decides how a result built on them may be described."""
        expected = {HIA: {'TP': 545, 'TN': 67, 'FP': 26, 'FN': 22, 'moved': 14},
                    BBB: {'TP': 142, 'TN': 77, 'FP': 27, 'FN': 14, 'moved': 14}}
        for name in CLASSES:
            rows = self.rows[name]
            counts = performance((inside(name, row['tpsa_sp'], row['logp_crippen']),
                                  row['class'] == '+') for row in rows)
            moved = sum(1 for row in rows
                        if inside(name, row['tpsa_sp'], row['logp_crippen'])
                        != inside(name, row['tpsa'], row['wlogp']))
            self.assertEqual({key: counts[key] for key in ('TP', 'TN', 'FP', 'FN')},
                             {key: expected[name][key] for key in ('TP', 'TN', 'FP', 'FN')},
                             name)
            self.assertEqual(moved, expected[name]['moved'], name)
            self.assertLess(counts['MCC'], PUBLISHED[name]['MCC'], name)

    def test_the_loss_is_small_for_absorption_and_large_for_the_brain_barrier(self):
        """Stated separately because the two classes are not equally affected."""
        loss = {}
        for name in CLASSES:
            counts = performance((inside(name, row['tpsa_sp'], row['logp_crippen']),
                                  row['class'] == '+') for row in self.rows[name])
            loss[name] = PUBLISHED[name]['MCC'] - counts['MCC']
        self.assertLess(loss[HIA], 0.02)
        self.assertGreater(loss[BBB], 0.10)


@unittest.skipIf(Chem is None, 'RDKit is not installed')
class LocalPathUnchangedTests(unittest.TestCase):
    """Adding a model must not disturb the one that produced every stored result.

    This is the claim the audited alias in ``processing_compatibility.json``
    rests on, so it is asserted rather than argued: with the default model the
    descriptors are the same dictionary and the figure is the same bytes.
    """

    #: sha256 of the single-file EGG figure, rendered before #111 touched it.
    FIGURE = '6123bfb4cfb6dff40b62d0882b57ad3c1677b9b6cc325f4219e67f77c717c175'
    MODEL = {'title': 'EGG · BioMolExplorer', 'nodes': [
        {'id': 'A', 'x': 63.6, 'y': 1.31, 'properties': {'BBB': 'BBB+'}},
        {'id': 'B', 'x': 180.0, 'y': -1.5, 'properties': {'BBB': 'BBB-'}},
        {'id': 'C', 'x': 40.0, 'y': 3.0, 'properties': {}}]}
    SAMPLE = ('CC(=O)Oc1ccccc1C(=O)O', 'CN1C=NC2=C1C(=O)N(C)C(=O)N2C',
              'CC(C)Cc1ccc(cc1)C(C)C(O)=O', 'NS(=O)(=O)Cc1noc2ccccc12',
              'CCCCNC(=S)Nc1ccccc1')

    def setUp(self):
        from caad.admet import MoleculeEvaluator
        self.evaluator = MoleculeEvaluator()

    def descriptors(self, barrier):
        from biomolexplorer.admet_descriptors import calculate
        return [calculate(self.evaluator, ['PAINS', 'BRENK'], True, smiles, barrier)
                for smiles in self.SAMPLE]

    def test_the_default_model_is_the_local_heuristic(self):
        from biomolexplorer.admet_config import DEFAULTS, OPTIONS
        self.assertEqual(DEFAULTS['barrier_model'], 'local')
        self.assertEqual(OPTIONS['barrier_model'], ['local', 'boiled_egg'])

    def test_the_local_model_adds_no_column_and_changes_no_value(self):
        default = self.descriptors('local')
        for row in default:
            self.assertNotIn('TPSA_SandP', row)
            self.assertNotIn('BBB_margin', row)
        # The classes still come from the legacy formulas, penalties included.
        for row, smiles in zip(default, self.SAMPLE):
            molecule = Chem.MolFromSmiles(smiles)
            properties = self.evaluator.calculate_properties(smiles)
            self.assertEqual(row['BBB'], self.evaluator.classify_bbb(
                properties['TPSA'], properties['WLOGP'], properties['MW'],
                properties['HBD'], properties['RB']), smiles)
            self.assertEqual(row['HIA'], self.evaluator.classify_hia(
                properties['TPSA'], properties['WLOGP']), smiles)
            self.assertIsNotNone(molecule)

    def test_the_legacy_figure_is_unchanged_byte_for_byte(self):
        import hashlib
        from biomolexplorer.egg_plot import egg_png
        self.assertEqual(hashlib.sha256(egg_png(self.MODEL)).hexdigest(), self.FIGURE)

    def test_a_view_that_declares_nothing_is_drawn_as_the_local_heuristic(self):
        import hashlib
        from biomolexplorer.egg_plot import egg_png
        declared = egg_png(dict(self.MODEL, barrier_model='local'))
        self.assertEqual(hashlib.sha256(declared).hexdigest(), self.FIGURE)

    def test_the_published_model_draws_a_different_figure(self):
        import hashlib
        from biomolexplorer.egg_plot import egg_png
        published = hashlib.sha256(egg_png(dict(self.MODEL, barrier_model='boiled_egg'))).hexdigest()
        self.assertNotEqual(published, self.FIGURE)

    def test_the_superseded_implementation_recorded_is_the_one_that_was_replaced(self):
        """The alias claims old per-molecule entries are still valid; this is the pair."""
        from biomolexplorer import admet_descriptors
        self.assertEqual(admet_descriptors.SUPERSEDED_IMPLEMENTATIONS,
                         (('8de6fae7588bcaa1a08a1f8305ae244032d720cc7c96988b03c90970485ead70',
                           'b6ebfef2ddaf2621a8cbe8d3b9b40ada1e1cdbfa8d41458bc425094db1531711'),))


@unittest.skipIf(Chem is None, 'RDKit is not installed')
class PublishedPathTests(unittest.TestCase):
    """What the published model writes on a row, and what it refuses to reuse."""

    def setUp(self):
        from caad.admet import MoleculeEvaluator
        self.evaluator = MoleculeEvaluator()

    def test_it_records_the_contours_and_the_descriptor_source_in_one_label(self):
        from biomolexplorer.boiled_egg import LABEL
        verdict = self.evaluator.classify_barriers_published(
            Chem.MolFromSmiles('CC(=O)Oc1ccccc1C(=O)O'))
        self.assertEqual(verdict['BBB_method'], LABEL)
        self.assertEqual(verdict['HIA_method'], LABEL)
        # A label that named only the contours would claim the published
        # accuracy, which the measurement above shows this does not reach.
        self.assertIn('Daina-Zoete 2016', LABEL)
        self.assertIn('RDKit', LABEL)

    def test_it_uses_the_tpsa_the_article_asks_for(self):
        """Methods S9 wants sulfur and phosphorus counted; the legacy column does not."""
        for smiles, published in (('NS(=O)(=O)Cc1noc2ccccc12', 94.57),
                                  ('CCCCNC(=S)Nc1ccccc1', 56.15)):
            molecule = Chem.MolFromSmiles(smiles)
            verdict = self.evaluator.classify_barriers_published(molecule)
            self.assertAlmostEqual(verdict['TPSA_SandP'], published, places=2, msg=smiles)
            legacy = self.evaluator.calculate_properties(smiles)['TPSA']
            self.assertLess(legacy, published - 1, smiles)

    def test_it_carries_no_penalty_term_from_the_local_classifier(self):
        """A point inside the published BBB contour is BBB+, penalties or not.

        The local classifier would reject some of these on its penalty count;
        reusing that term would have produced a third, unvalidated model.
        """
        from biomolexplorer.boiled_egg import BBB, inside
        inconsistent = []
        for row in reference(BBB):
            molecule = Chem.MolFromSmiles(row['smiles'])
            verdict = self.evaluator.classify_barriers_published(molecule)
            expected = inside(BBB, verdict['TPSA_SandP'],
                              Chem.Descriptors.MolLogP(molecule))
            if (verdict['BBB'] == 'BBB+') != expected:
                inconsistent.append(row['name'])
        self.assertEqual(inconsistent, [])

    def test_the_two_models_never_share_a_cache_entry(self):
        from biomolexplorer.admet_descriptors import DescriptorCache
        import tempfile
        with tempfile.TemporaryDirectory() as folder:
            local = DescriptorCache(folder, self.evaluator, ['PAINS'], False, 'local')
            published = DescriptorCache(folder, self.evaluator, ['PAINS'], False, 'boiled_egg')
            self.assertNotEqual(local.components, published.components)
            # And the default keeps the key it has always had, which is what
            # lets existing entries be adopted rather than recomputed.
            self.assertNotIn('barrier', local.components['parameters'])
            self.assertEqual(published.components['parameters']['barrier'], 'boiled_egg')
            self.assertTrue(local.superseded)
            self.assertFalse(published.superseded)


class InteractiveViewerTests(unittest.TestCase):
    """What the on-screen EGG says and draws must come from the result's model.

    The exported figure already honoured the model; the interactive viewer did
    not, and no test caught it because the defect is text and geometry in the
    UI. A real run through ``biomolexplorer-ui --web`` found it: points
    classified by the published contours were drawn over the local ellipses,
    under a caption calling them a local heuristic.
    """

    LOCAL_CAPTION = ('EGG local: aproximação heurística de permeação passiva; não é uma predição '
                     'SwissADME validada. A cor indica BBB, não P-gp. Pontos fora das regiões '
                     'continuam visíveis. Clique para inspecionar propriedades e motivos da seleção.')

    def setUp(self):
        if viewer_module is None:
            self.skipTest('Install the ui extra to test Flet controls')
        import pandas as pd
        self.compounds = pd.DataFrame([
            {'molecule_chembl_id': 'A', 'canonical_smiles': 'CCO', 'source': 'Imported',
             'TPSA': 20.23, 'WLOGP': 1.4, 'BBB': 'BBB+'},
            {'molecule_chembl_id': 'B', 'canonical_smiles': 'CCC', 'source': 'ChEMBL',
             'TPSA': 110.0, 'WLOGP': 0.5, 'BBB': 'BBB-'}])

    def viewer(self, model=None):
        import asyncio
        from types import SimpleNamespace
        from biomolexplorer.visualizations import egg_view
        async def call(function, *args): return function(*args)
        async def guard(action): await action()
        ui = SimpleNamespace(page=SimpleNamespace(update=lambda: None), token='test-token',
                             call=call, guard=guard, store=SimpleNamespace(project=lambda token, pid: None))
        view = egg_view(self.compounds, 'EGG')
        if model is not None:
            view = dict(view, barrier_model=model)
        built = viewer_module.ResultsViewer(ui, 'project', view)
        built.build()
        del asyncio
        return built

    @staticmethod
    def outline(shape):
        """The vertices of a drawn region, in screen coordinates."""
        return [(element.x, element.y) for element in shape.elements
                if hasattr(element, 'x') and hasattr(element, 'y')]

    @staticmethod
    def encloses(polygon, point):
        """Ray casting: is the projected point inside the drawn region?"""
        x, y = point
        inside_polygon = False
        for index in range(len(polygon)):
            x1, y1 = polygon[index - 1]
            x2, y2 = polygon[index]
            if (y1 > y) != (y2 > y) and x < x1 + (y - y1) / (y2 - y1) * (x2 - x1):
                inside_polygon = not inside_polygon
        return inside_polygon

    def test_the_regions_drawn_are_the_ones_that_classified_these_points(self):
        """The decisive one: a point the classifier calls inside is drawn inside.

        With the local ellipses under published classifications this fails for
        BBB, which is exactly what the screen showed.
        """
        import flet.canvas as canvas
        built = self.viewer('boiled_egg')
        regions = built.egg_regions()
        self.assertTrue(all(isinstance(shape, canvas.Path) for shape in regions))
        outlines = {HIA: self.outline(regions[0]), BBB: self.outline(regions[2])}
        for name, polygon in outlines.items():
            for tpsa, wlogp in ((20.23, 1.4), (110.0, 0.5), (38.0, 3.2), (300.0, 8.0)):
                with self.subTest(region=name, tpsa=tpsa, wlogp=wlogp):
                    self.assertEqual(self.encloses(polygon, built.project(tpsa, wlogp)),
                                     inside(name, tpsa, wlogp))

    def test_the_analysis_line_names_the_objective_in_the_reader_language(self):
        """The research objective is ours; the counts beside it are not.

        The line was built as one sentence with the objective in its first
        slot, and a slot is preserved as written, so an English reader was
        told "Exploração ampla · 4 / 5 compounds meet the hypothesis…". A run
        of the published model through the app is what showed it. Written in
        parts, the label is translated and the counts are left alone.
        """
        from biomolexplorer.ui.localization import render_message
        built = self.viewer('boiled_egg')
        built.data = dict(built.data, admet_report={
            'configuration': {'admet_profile': 'exploratory'}, 'selected': 4, 'evaluated': 5})
        parts = None
        for control in self.texts(built.build()):
            carried = getattr(control, '_biomol_runtime', None)
            for attribute, candidate in (carried or {}).items():
                if any('atendem' in piece for piece in candidate if isinstance(piece, str)):
                    parts = candidate
        self.assertIsNotNone(parts, 'the analysis line is not carried as parts')
        self.assertEqual(render_message(parts, 'en'),
                         'Broad exploration · 4 / 5 compounds meet the hypothesis '
                         'in the original evaluation.')
        self.assertEqual(render_message(parts, 'pt'),
                         'Exploração ampla · 4 / 5 compostos atendem à hipótese '
                         'na avaliação original.')

    @classmethod
    def texts(cls, control):
        """Every control under this one, the control itself included."""
        yield control
        for name in ('controls', 'content', 'elements'):
            child = getattr(control, name, None)
            for item in (child if isinstance(child, list) else [child] if child is not None else []):
                if hasattr(item, '__dict__'):
                    yield from cls.texts(item)

    def test_the_local_model_still_draws_its_own_ellipses(self):
        import flet.canvas as canvas
        from biomolexplorer.egg_plot import REGIONS
        regions = self.viewer('local').egg_regions()
        self.assertTrue(all(isinstance(shape, canvas.Oval) for shape in regions))
        self.assertEqual(len(regions), 2 * len(REGIONS))

    def test_a_view_written_before_the_choice_existed_reads_as_local(self):
        """Those results were produced by the heuristic, and must say so."""
        import flet.canvas as canvas
        built = self.viewer()
        self.assertEqual(built.barrier_model, 'local')
        self.assertTrue(all(isinstance(shape, canvas.Oval) for shape in built.egg_regions()))
        self.assertEqual(viewer_module.EGG_CAPTIONS[built.barrier_model], self.LOCAL_CAPTION)

    def test_an_unknown_model_is_not_guessed_at(self):
        self.assertEqual(self.viewer('swissadme').barrier_model, 'local')

    def test_each_model_is_named_in_its_caption_and_legend(self):
        local, published = viewer_module.EGG_CAPTIONS['local'], viewer_module.EGG_CAPTIONS['boiled_egg']
        self.assertNotEqual(local, published)
        self.assertIn('Daina & Zoete', published)
        self.assertIn('não se aplica', published)
        self.assertNotIn('Daina', local)
        self.assertIn('Daina & Zoete', viewer_module.EGG_LEGENDS['boiled_egg'])
        self.assertNotIn('Daina', viewer_module.EGG_LEGENDS['local'])

    def test_no_caption_claims_the_published_performance(self):
        for text in (*viewer_module.EGG_CAPTIONS.values(), *viewer_module.EGG_LEGENDS.values()):
            for claim in ('0,70', '0,78', '93%', '89%', 'validado', 'acurácia'):
                with self.subTest(text=text[:40], claim=claim):
                    self.assertNotIn(claim, text)

    def test_every_viewer_string_is_translated_in_both_catalogs(self):
        """A literal the audit accepts can still render Portuguese in English."""
        from biomolexplorer.i18n import dictionary
        english, portuguese = dictionary('en'), dictionary('pt')
        for text in (*viewer_module.EGG_CAPTIONS.values(), *viewer_module.EGG_LEGENDS.values()):
            with self.subTest(text=text[:40]):
                self.assertIn(text, english)
                self.assertIn(english[text], portuguese)
                self.assertEqual(portuguese[english[text]], text)


if __name__ == '__main__':
    unittest.main()
