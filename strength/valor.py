"""Bounds on overlaps of estimated marginal percentages, never on individual patient data."""

from itertools import product

import numpy as np
from scipy.optimize import linprog

from junction.sources import require

# Miller et al., JAMA Neurology, 10.1001/jamaneurol.2025.4946.
# Narrow factual inputs transcribed from Table 2 and eTable 4. Order in each
# tuple: original randomized n, HHD improved %, ALSFRS-R improved %, ALSFRS-R
# stable or improved %. Use the supplementary definition (>0 vs >=0).
# The lower-NfL delayed group's ALSFRS-R reads 21.1 there vs 21.0 in Table 2.
DATA = {
    "early": {
        "overall": (72, 27.3, 21.0, None),
        "lower": (34, 50.0, 26.5, 39.0),
        "higher": (38, 6.9, 16.2, 16.2),
    },
    "delayed": {
        "overall": (36, 10.7, 17.3, None),
        "lower": (20, 13.1, 21.1, 31.1),
        "higher": (16, 7.7, 12.5, 12.5),
    },
}


def overlap(a, b):
    require(0 <= a <= 100 and 0 <= b <= 100, "Percentages required")
    return [max(0, a + b - 100), min(a, b)]


def direct(data):
    n, h, f, _ = data["overall"]
    require(
        n == sum(data[k][0] for k in ("lower", "higher")),
        "Strata do not partition group",
    )
    joint = np.zeros(2)
    scores = {}
    for label in ("lower", "higher"):
        count, a, b, c = data[label]
        lo, hi = overlap(a, b)
        joint += count * np.array([lo, hi]) / n
        scores[label] = {
            "both_higher": [lo, hi],
            "hhd_gain_without_alsfrs_gain_floor": max(0, a - b),
            "hhd_gain_outside_alsfrs_stable_or_better_floor": max(0, a - c),
        }
    return {
        "overall_only": overlap(h, f),
        "by_stratum": scores,
        "weighted_from_strata": joint.tolist(),
    }


def solve(data, slack):
    """Sharp bounds for a fractional table, assuming probability coherence.

    Each stratum has six cells, HHD response (0/1) x ALSFRS-R response
    (neither/stable/improved). Nonresponders may include death or withdrawal.
    Row masses are fixed to the randomization weights. Use all reported
    margins simultaneously within +/- slack percentage points.
    """
    groups = ("lower", "higher")
    states = list(product(groups, [False, True], range(3)))

    def mask(fn):
        return np.array([float(fn(*s)) for s in states])

    h = mask(lambda k, u, t: u)
    a = mask(lambda k, u, t: t == 2)
    stable = mask(lambda k, u, t: t >= 1)
    n = data["overall"][0]
    A = []
    b = []
    C = []
    d = []
    for key, (m, *observed) in data.items():
        sel = mask(lambda k, u, t, key=key: key in (k, "overall"))
        mass = m / n
        if key != "overall":
            C.append(sel)
            d.append(100 * mass)
        for obs, col in zip(observed, [h, a, stable]):
            if obs is None:
                continue
            A.extend([sel * col, -sel * col])
            b.extend([(obs + slack) * mass, (slack - obs) * mass])

    def interval(c):
        ends = []
        for sign in (1, -1):
            res = linprog(
                sign * c,
                A_ub=A,
                b_ub=b,
                A_eq=C,
                b_eq=d,
                bounds=(0, None),
                method="highs",
            )
            require(res.success, "Incoherent percentages or failed linear program")
            require(np.max(np.dot(A, res.x) - b) < 1e-7, "Infeasible solution")
            ends.append(round(float(c @ res.x), 7))
        return ends

    lower = mask(lambda k, u, t: k == "lower")
    den = data["lower"][0] / n
    return {
        "overlap": interval(h * a),
        "hhd_gain_outside_alsfrs_gain": interval(h * (1 - a)),
        "lower_nfl_hhd_gain_outside_alsfrs_stable_or_better": interval(
            lower * h * (1 - stable) / den
        ),
    }


def analyze():
    out = {}
    for key, row in DATA.items():
        out[key] = {
            "plug_in": direct(row),
            "by_margin_allowance_pp": {
                str(s): solve(row, s) for s in [0.05, 0.15, 2, 5, 10]
            },
        }
    one = out["early"]["by_margin_allowance_pp"]["0.05"]["overlap"]
    two = out["delayed"]["by_margin_allowance_pp"]["0.05"]["overlap"]
    return {
        "source": "Miller et al. Table 2 and eTable 4, week 148, SOD1 ALS. Units in percent.",
        "arms": out,
        "possible_difference_in_overlap_pp": [one[0] - two[1], one[1] - two[0]],
        "caution": "Logical ranges conditional on coherent estimated marginals. Not confidence intervals, counts, or probabilities of treatment response.",
    }
