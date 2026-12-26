"""Compare isolated input, total evoked force and opposite limb without mixing denominators."""

import re
from xml.etree import ElementTree as ET

import numpy as np
from scipy.stats import t

from junction.sources import Workbook, require

from . import CATALOG

GROUPS = {"untrained": list(range(24, 35)), "trained": list(range(42, 49))}
COLS = ["MNOPQ", "RSTUV", ["AR", "AS", "AT", "AU", "AV"]]
LABELS = ["Twitch", "10Hz", "20Hz", "40Hz", "80Hz"]


def describe(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return {
        "n": len(x),
        "mean": float(x.mean()),
        "median": float(np.median(x)),
        "min": float(x.min()),
        "max": float(x.max()),
        "sem": float(x.std(ddof=1) / np.sqrt(len(x))),
    }


def contrast(a, b):
    """Trained minus untrained. Each finite row contributes exactly once."""
    a, b = (x[np.isfinite(x)] for x in (a, b))
    d = float(b.mean() - a.mean())
    v, w = (np.var(x, ddof=1) / len(x) for x in (a, b))
    df = (v + w) ** 2 / (v**2 / (len(a) - 1) + w**2 / (len(b) - 1))
    width = float(np.sqrt(v + w) * t.ppf(0.975, df))
    deletions = [float(b.mean() - np.delete(a, i).mean()) for i in range(len(a))]
    deletions += [float(np.delete(b, i).mean() - a.mean()) for i in range(len(b))]
    return {
        "untrained": describe(a),
        "trained": describe(b),
        "difference": d,
        "welch95_descriptive": [d - width, d + width],
        "leave_one_row_out": [min(deletions), max(deletions)],
        "cross_pairs": len(a) * len(b),
        "trained_strictly_higher": int((b[:, None] > a).sum()),
        "equal": int((b[:, None] == a).sum()),
    }


def table(path):
    doc = ET.parse(path)
    tables = {t.get("ID"): t for t in doc.findall(".//{*}Table") if len(t) > 1}

    def column(table_id, j, n):
        t = tables[f"Table{table_id}"]
        y = t.findall("{*}YColumn")[j]
        cells = y.findall("{*}Subcolumn")
        v = np.array(
            [[float(d.text or "nan") for d in cell.findall("{*}d")] for cell in cells]
        )
        require(np.isnan(v[n:]).all(), "Unexpected additional nonempty Prism rows")
        return v[:n]

    return column


def read_force(book, prism):
    sheet = Workbook(book).read("Sheet1")
    for cols in COLS:
        require([sheet[3][c].strip() for c in cols] == LABELS, "Changed setting order")
    require(
        not any(c in sheet[35] for cols in COLS for c in cols), "Unassigned force row"
    )
    for j in [*range(24, 36), *range(42, 49)]:
        name = CATALOG[f"record_{j}"]["animal"]
        require(
            re.sub("[.-]", "", sheet[j]["B"]) == name.replace("-", ""),
            f"File mismatch at row {j}",
        )
    prism_col = table(prism)
    groups = []
    discrepancies = []
    for k, (_label, rows) in enumerate(GROUPS.items()):
        require(
            all((sheet[j].get("J") == "OST") == bool(k) for j in rows), "Changed group"
        )
        n = len(rows)
        data = np.array(
            [[[sheet[j].get(c, np.nan) for c in cols] for j in rows] for cols in COLS],
            float,
        )
        o, e, _c = data
        require(np.isfinite(data[:2, :, :4]).all(), "Missing force in common settings")
        require(
            np.nanmin(e - o) > 0 and np.nanmin(data) > 0,
            "Unexpected force sign or denominator",
        )
        if k == 0:
            combined = prism_col(10, 1, n)
            check = np.stack([combined[:, i : i + 5] for i in (0, 6, 12)])
        else:
            check = np.stack([prism_col(11, i, n) for i in range(3)])
            np.testing.assert_allclose(
                data[:2],
                np.stack([prism_col(14, i, n) for i in range(2)]),
                rtol=0,
                atol=1e-8,
            )
        np.testing.assert_allclose(data, check, rtol=0, atol=1e-8)
        np.testing.assert_allclose(o, prism_col(0, k, n), rtol=0, atol=1e-8)
        expected = 100 * o / (e - o)
        supplied = prism_col(19, k, n)
        np.testing.assert_allclose(expected, supplied, rtol=0, atol=5.1e-6)
        discrepancies.append(float(np.nanmax(abs(expected - supplied))))
        # Cached worksheet percentages are calculated from group means at 20 Hz.
        ratio = 100 * o[:, 2].mean() / (e[:, 2].mean() - o[:, 2].mean())
        require(
            np.isclose(ratio, sheet[[37, 50][k]]["O"]), "Cached percentage mismatch"
        )
        groups.append(data)
    return groups, discrepancies


def ratios(o, e):
    return {
        "mean_individual_O_over_E_pct": describe(100 * o / e),
        "mean_individual_O_over_E_minus_O_pct": describe(100 * o / (e - o)),
        "mean_O_over_mean_E_minus_mean_O_pct": float(
            100 * o.mean() / (e.mean() - o.mean())
        ),
        "mean_O_over_mean_E_pct": float(100 * o.mean() / e.mean()),
    }


def analyze(book, prism):
    (a, b), delta = read_force(book, prism)
    comparisons = {}
    for j, s in enumerate(LABELS):
        o, e, c = [contrast(x[:, j], y[:, j]) for x, y in zip(a, b)]
        comparisons[s] = {
            "isolated": o,
            "combined": e,
            "opposite": c,
            "isolated_ratio_means": b[0, :, j].mean() / a[0, :, j].mean(),
            "paired_combined_minus_opposite": contrast(
                a[1, :, j] - a[2, :, j], b[1, :, j] - b[2, :, j]
            ),
        }
    focus = {}
    for label, (o, e, c) in zip(GROUPS, (a, b)):
        side = e[:, 2] - c[:, 2]
        x = int((side < 0).sum())
        focus[label] = {
            "ratios": ratios(o[:, 2], e[:, 2]),
            "paired_lower_count": x,
            "paired_total": int(np.isfinite(side).sum()),
            "possible_lower_if_missing_assigned_either_way": [
                x,
                x + int(np.isnan(side).sum()),
            ],
            "paired_mean_combined": describe(e[np.isfinite(side), 2]),
            "paired_mean_opposite": describe(c[np.isfinite(side), 2]),
        }
    # Leave out whole identifier prefixes as a sensitivity analysis only.
    # These are neither verified litters nor guaranteed acquisition batches.
    prefixes = [
        [CATALOG[f"record_{i}"]["animal"].split("-")[0] for i in rows]
        for rows in GROUPS.values()
    ]
    by_prefix = {}
    for field, left, right in zip(["isolated", "combined"], a[:2], b[:2]):
        d = []
        for p in sorted({item for group in prefixes for item in group}):
            u, v = [
                x[np.array(group) != p, 2] for x, group in zip([left, right], prefixes)
            ]
            d.append(float(v.mean() - u.mean()))
        by_prefix[field] = [min(d), max(d)]
    side_bounds = [
        x["possible_lower_if_missing_assigned_either_way"] for x in focus.values()
    ]
    diff = [
        100
        * (
            side_bounds[1][0] / len(GROUPS["trained"])
            - side_bounds[0][1] / len(GROUPS["untrained"])
        ),
        100
        * (
            side_bounds[1][1] / len(GROUPS["trained"])
            - side_bounds[0][0] / len(GROUPS["untrained"])
        ),
    ]
    maximum = {}
    for field, x, y in zip(["isolated", "combined"], a[:2], b[:2]):
        maximum[field] = {
            "common_10_20_40": contrast(x[:, 1:4].max(1), y[:, 1:4].max(1)),
            "all_available_tetanic": contrast(
                np.nanmax(x[:, 1:], 1), np.nanmax(y[:, 1:], 1)
            ),
        }
    return {
        "source": "Bryson et al. UCL v1. Forces in recorded g. Observations are endpoint rows.",
        "workbook_nonempty_numeric_cells_compared": int(
            np.isfinite(a).sum() + np.isfinite(b).sum()
        ),
        "max_percentage_discrepancy_prism": max(delta),
        "by_setting": comparisons,
        "at_20Hz": focus,
        "possible_side_deficit_fraction_difference_pp": diff,
        "remove_one_id_prefix_20Hz": by_prefix,
        "animal_maxima": maximum,
        "isolated_median_across_four": contrast(
            np.median(a[0, :, 1:], 1), np.median(b[0, :, 1:], 1)
        ),
        "unit": "g on the recorded scale, not an object weight",
    }
