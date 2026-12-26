"""Direct hand-function versus grip comparisons, Ogura et al. 2017, pp.44–46.

Use the Japanese Results for absolute scores. Check increments against the
vector graphic in Fig. 2 and separately inspect the English abstract. The
four hands belong to two people, not four independent participants.
"""

import re

import numpy as np
import pymupdf

from junction.sources import require


def read_text(document):
    pages = ["".join(page.get_text().split()) for page in document]
    alltext = pages[1] + pages[2]
    require("評価が施行できなかった残りの3例" in alltext, "Selection context missing")
    parts = re.split(r"ケース[①②]：edaravone点滴1クール目", alltext)
    require(len(parts) == 3, "Two narrative comparisons expected")
    stef, grip, pinch, scale = [], [], [], []
    for s in parts[1:]:
        before_after = re.findall(r"STEF結果：右上肢(\d+)点．左上肢(\d+)点", s)
        require(len(before_after) == 2, "Missing right/left STEF pair")
        stef.extend(np.array(before_after, int).T)
        force = s.split("握力は治療開始前には", 1)[1].split("筋萎縮", 1)[0]
        # The second post value in case 1 has no explicit left marker.
        # Its order follows the other pairs. The two pre grip values are equal.
        pairs = re.findall(r"右([\d.]+)kg，左?([\d.]+)kg", force)
        require(len(pairs) == 4 + len(scale), "Force pairs changed")
        grip.extend(np.array([pairs[0], pairs[2]], float).T)
        pinch.extend(np.array([pairs[1], pairs[-1]], float).T)
        scale.append(re.findall(r"合計[がも](\d+)点", s)[:2])
    abstract = re.search(
        r"improvedto(\d+)/(\d+)andcase2wasamelioratedto(\d+)/(\d+)", pages[3]
    )
    require(abstract is not None, "English summary missing")
    return (
        np.array(stef),
        np.array(grip),
        np.array(pinch),
        np.array(scale, int),
        np.array(abstract.groups(), int),
    )


def vector_endpoints(page):
    drawings = page.get_drawings()
    zero = drawings[0]["rect"].y0
    tens = drawings[1]["rect"].y0
    step = (zero - tens) / 10
    require(abs(step - 5.36) < 0.02, "Fig. 2 axis changed")
    paths = drawings[5:9]
    require(
        [len(g["items"]) for g in paths] == [7, 11, 11, 11],
        "Fig. 2 line counts changed",
    )
    # The legend distinguishes four line styles. The shorter first path
    # has no explicit vertex at every observation. Never fill in missing knots.
    require(len({g["dashes"] for g in paths}) == 4, "Ambiguous line styles")
    periods = [q["rect"] for q in drawings[9:15]]
    require(all(q.y0 > 250 and q.width > 22 for q in periods), "Period markers absent")
    phase_x = np.array([[q.x0, q.x1] for q in periods]).ravel()
    changes = []
    dense = []
    for g in paths:
        knots = [g["items"][0][1]] + [x[2] for x in g["items"]]
        require(np.all(np.diff([k.x for k in knots]) > 0), "Path order")
        require(abs(knots[0].y - zero) < 0.1, "Initial change must be zero")
        values = (zero - np.array([k.y for k in knots])) / step
        changes.append(values[-1])
        if len(knots) == 12:
            require(
                np.max(np.abs(phase_x - np.array([k.x for k in knots]))) < 1.2,
                "Marker mismatch",
            )
            dense.append(values)
    require(
        np.max(np.abs(np.array(changes) - np.rint(changes))) < 0.06,
        "Endpoint off scale",
    )
    # Both grey paths have all twelve vertices and near-integer values.
    pair = np.array(dense[-2:])
    require(np.max(np.abs(pair - np.rint(pair))) < 0.06, "Check case 2 vector points")
    return np.rint(changes).astype(int), np.rint(pair).astype(int)


def analyze(path):
    with pymupdf.open(path) as document:
        stef, grip, pinch, scale, abstract = read_text(document)
        graphic, complete = vector_endpoints(document[2])

    def delta(x):
        return np.round(x[:, 1] - x[:, 0], 4)

    sf, gr, pi = delta(stef), delta(grip), delta(pinch)
    require(np.array_equal(sf, graphic), "Graphic increments disagree with text")
    require(
        np.array_equal(complete[:, -1], sf[2:]), "Complete paths disagree with text"
    )
    before, after = complete[:, ::2], complete[:, 1::2]
    during = after - before
    between = before[:, 1:] - after[:, :-1]
    require(np.array_equal(during.sum(1) + between.sum(1), sf[2:]), "Not telescoping")

    def change_summary(x):
        return {
            "up": int((x > 0).sum()),
            "same": int((x == 0).sum()),
            "down": int((x < 0).sum()),
            "range": [float(x.min()), float(x.max())],
        }

    def phase_summary(x):
        return {
            "positive_steps": int((x > 0).sum()),
            "negative_steps": int((x < 0).sum()),
            "ties": int((x == 0).sum()),
            "sum_by_hand_sorted": sorted(x.sum(1).tolist()),
        }

    return {
        "people_in_report": 5,
        # Bound each individual reading at both visits independently. These
        # are illustrative tolerances, not validated clinical error margins.
        "direction_sensitivity": [
            {
                "points_per_reading": ds,
                "kg_per_reading": dg,
                "up_task": int((sf > 2 * ds).sum()),
                "down_grip": int((gr < -2 * dg).sum()),
                "up_pinch": int((pi > 2 * dg).sum()),
                "down_pinch": int((pi < -2 * dg).sum()),
                "both": int(((sf > 2 * ds) & (gr < -2 * dg)).sum()),
                "both_upper": int(((sf > -2 * ds) & (gr < 2 * dg)).sum()),
            }
            for ds in (0, 1, 2, 3, 4, 5, 7, 8)
            for dg in (0, 0.1, 0.2, 0.5, 0.7, 0.9, 1, 1.2)
        ],
        "people_with_serial_task": 2,
        "people_unchanged_alsfrs": int((delta(scale) == 0).sum()),
        "hands": len(sf),
        "stef_change_points": change_summary(sf),
        "grip_change_kg": change_summary(gr),
        "pinch_change_kg": change_summary(pi),
        "hands_stef_up_grip_down": int(((sf > 0) & (gr < 0)).sum()),
        "hands_stef_up_both_forces_down": int(((sf > 0) & (gr < 0) & (pi < 0)).sum()),
        "hands_stef_up_grip_down_if_abstract": int(
            ((abstract > stef[:, 0]) & (gr < 0)).sum()
        ),
        "endpoints_matching_english": int((abstract == stef[:, 1]).sum()),
        "endpoints_matching_figure_increment": int((sf == graphic).sum()),
        "stef_case_2_both_hands": {
            "vector_knots_per_hand": int(complete.shape[1]),
            "change_inside_six_marked_periods": phase_summary(during),
            "change_between_periods": phase_summary(between),
            "final_gain_with_nonpositive_sum_inside": int(
                ((during.sum(1) <= 0) & (sf[2:] > 0)).sum()
            ),
            "hands_with_a_dip_below_start_and_last_two_above": int(
                ((complete.min(1) < 0) & (complete[:, -2:] > 0).all(1)).sum()
            ),
        },
    }
