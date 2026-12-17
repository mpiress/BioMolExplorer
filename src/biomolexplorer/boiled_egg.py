"""The published BOILED-Egg model of Daina and Zoete.

Reference
---------
Daina A, Zoete V. A BOILED-Egg To Predict Gastrointestinal Absorption and Brain
Penetration of Small Molecules. ChemMedChem 2016;11(11):1117-1121.
doi:10.1002/cmdc.201600182 - open access as PMC5089604.

This module holds the published model and nothing of this project's own. It does
not replace the legacy heuristic in ``caad.admet``: the two answer the same
question by different means and must stay distinguishable in every result.

The model
---------
Each class is an ellipse in the plane of tPSA against WLOGP. Methods S5 defines
membership in the *normalized* plane, where each axis is divided by the standard
deviation of its dataset: a point is inside when the sum of its distances to the
two foci is smaller than the major axis ``d``. Data S1 and Data S2 publish the
foci and ``d``; Figures S1 and S2 publish the same two ellipses denormalized, as
a centre, two axis lengths and an angle.

The authors publish the normalization only implicitly. ``NORMALIZATION`` below
was recovered by fitting the two published parameter sets against each other -
the denormalized ellipse of Figure S1/S2, rescaled by (sd_tpsa, sd_wlogp), must
be the normalized ellipse of Data S1/S2. The two sets agree to 0.006 in
normalized units, which is the rounding of their printed decimals, and the
recovered constants reproduce both published classifications exactly. See
``tests/test_boiled_egg.py``.

Descriptors
-----------
The ellipses were trained on the authors' own descriptors: tPSA computed with
OpenBabel under the strict Ertl definition **including sulfur and phosphorus**
polar atoms, and WLOGP from their own implementation of the Wildman-Crippen
fragments over the OpenBabel SMARTS engine (Methods S3 and S9). Those are not
interchangeable with other implementations, and the cost of substituting them is
measured, not assumed - ``tests/test_boiled_egg.py`` carries the measurement and
``docs/admet_research.md`` reports it. Feeding this model descriptors from
another source gives a different classifier, and the result must say so.
"""

import json
import math
from pathlib import Path

RESOURCES = Path(__file__).resolve().parent / 'resources' / 'boiled_egg'

CITATION = 'Daina & Zoete, ChemMedChem 2016, 11:1117-1121, doi:10.1002/cmdc.201600182'
METHOD = 'BOILED-Egg (Daina-Zoete 2016)'
VERSION = '2016.1'

#: What this platform computes in place of the authors' descriptors.
DESCRIPTORS = 'RDKit TPSA(S,P) + Crippen MolLogP'

#: The method recorded on a row classified here. It names the contours *and*
#: the descriptors, because they are not the ones the contours were trained on
#: and the measured cost of the substitution is not negligible - see
#: ``PUBLISHED`` against the figures in ``docs/admet_research.md``. Calling this
#: "BOILED-Egg de Daina-Zoete" without qualification would claim a performance
#: this platform does not reach.
LABEL = 'BOILED-Egg contours (Daina-Zoete 2016) + ' + DESCRIPTORS + ' v1'

HIA, BBB = 'HIA', 'BBB'
CLASSES = (HIA, BBB)

#: Foci and major axis in the normalized plane, as published in Data S1 and S2.
FOCI = {
    HIA: ((0.711, 2.736), (1.405, -0.720), 4.052),
    BBB: ((0.978, 3.261), (1.098, 0.664), 3.428),
}

#: Standard deviations that carry the actual plane into the normalized one.
#: Recovered from the two published parameter sets; see the module docstring.
NORMALIZATION = {
    HIA: (67.0525, 2.2792),
    BBB: (36.6787, 1.6225),
}

#: The same two ellipses as published denormalized in Figures S1 and S2:
#: centre, length of the major axis, length of the minor axis, angle in degrees.
#: Carried for drawing and for the consistency check; membership uses ``FOCI``.
ELLIPSE = {
    HIA: ((71.051, 2.292), 142.081, 8.740, -1.031325),
    BBB: ((38.117, 3.177), 82.061, 5.557, -0.171887),
}

#: Classification published for each training set, by Data S1 and Data S2.
PUBLISHED = {
    HIA: {'TP': 547, 'TN': 67, 'FP': 26, 'FN': 20, 'MCC': 0.7047, 'ACC': 0.9303},
    BBB: {'TP': 151, 'TN': 82, 'FP': 22, 'FN': 5, 'MCC': 0.7853, 'ACC': 0.8962},
}

#: What a positive and a negative mean for each class, in the authors' terms.
MEANING = {
    HIA: ('well absorbed by the gastrointestinal tract', 'poorly absorbed'),
    BBB: ('brain permeant', 'brain non-permeant'),
}


def margin(name, tpsa, wlogp):
    """Signed distance surplus in the normalized plane.

    Negative inside the ellipse, zero on its trace, positive outside. The sign
    alone decides the class; the magnitude says how far a molecule sits from the
    boundary, which matters because the published classification is decided by
    less than 0.001 for a few of its own training molecules.
    """
    (x1, y1), (x2, y2), diameter = FOCI[name]
    scale_x, scale_y = NORMALIZATION[name]
    x, y = tpsa / scale_x, wlogp / scale_y
    return math.hypot(x - x1, y - y1) + math.hypot(x - x2, y - y2) - diameter


def inside(name, tpsa, wlogp):
    """Whether a point falls inside the ellipse, by the rule of Methods S5."""
    return margin(name, tpsa, wlogp) < 0


def classify(tpsa, wlogp):
    """Both classes for one molecule, with the margin that produced each."""
    return {name: {'inside': inside(name, tpsa, wlogp),
                   'margin': margin(name, tpsa, wlogp),
                   'method': METHOD, 'version': VERSION}
            for name in CLASSES}


def trace(name, points=100):
    """The ellipse's outline in the actual tPSA/WLOGP plane, for drawing.

    Built from ``FOCI``, not from ``ELLIPSE``, so that the curve drawn is the
    curve ``inside`` tests. The two published parameter sets round to three
    decimals and disagree by up to 0.014 normalized units, which is enough to
    draw a molecule on the wrong side of its own classification - a plot that
    contradicts the table it illustrates is worse than no plot.
    """
    (x1, y1), (x2, y2), diameter = FOCI[name]
    scale_x, scale_y = NORMALIZATION[name]
    centre_x, centre_y = (x1 + x2) / 2, (y1 + y2) / 2
    semi_major = diameter / 2
    focal = math.dist((x1, y1), (x2, y2)) / 2
    semi_minor = math.sqrt(max(semi_major ** 2 - focal ** 2, 0.0))
    angle = math.atan2(y2 - y1, x2 - x1)
    cos, sin = math.cos(angle), math.sin(angle)
    outline = []
    for index in range(points):
        step = 2 * math.pi * index / points
        u, v = semi_major * math.cos(step), semi_minor * math.sin(step)
        x = centre_x + u * cos - v * sin
        y = centre_y + u * sin + v * cos
        outline.append((x * scale_x, y * scale_y))
    return outline


def reference(name):
    """The published training set for one class, as read from the resources."""
    data = json.loads((RESOURCES / 'reference.json').read_text(encoding='utf-8'))
    dataset = data['datasets'][name]
    columns = dataset['columns']
    return [dict(zip(columns, row)) for row in dataset['molecules']]


def performance(outcomes):
    """Count a classification and score it as Methods S7 does.

    ``outcomes`` are ``(predicted_inside, is_positive)`` pairs.
    """
    counts = {'TP': 0, 'TN': 0, 'FP': 0, 'FN': 0}
    for predicted, positive in outcomes:
        if positive:
            counts['TP' if predicted else 'FN'] += 1
        else:
            counts['FP' if predicted else 'TN'] += 1
    true_positive, true_negative = counts['TP'], counts['TN']
    false_positive, false_negative = counts['FP'], counts['FN']
    total = sum(counts.values())
    product = ((true_positive + false_positive) * (true_positive + false_negative)
               * (true_negative + false_positive) * (true_negative + false_negative))
    counts['MCC'] = ((true_positive * true_negative - false_positive * false_negative)
                     / math.sqrt(product)) if product else 0.0
    counts['ACC'] = (true_positive + true_negative) / total if total else 0.0
    return counts
