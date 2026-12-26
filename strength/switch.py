"""Caligari et al. 2019, tables 1–2. Aggregate Kendall strength and Click-Test-30.

Table 2 reports the purpose of use. It need not equal the article's ROC
endpoint. Do not infer subject-level survival or future use from this table.
"""

from xml.etree import ElementTree as ET

import numpy as np
from scipy.stats import spearmanr

from junction.sources import require


def _table(node):
    rows = [
        [" ".join("".join(cell.itertext()).split()) for cell in row]
        for row in node.findall(".//tr")
    ]
    seen = {int(r[0]): r for r in rows if r[0].isdigit()}
    require(
        len(seen) == 20 and len(seen) == sum(r[0].isdigit() for r in rows),
        "Unexpected table rows",
    )
    return seen


def concordance(values, uses):
    """Descriptive fraction of positive/negative pairs ordered, ties worth half."""
    v = np.asarray(values)
    u = np.asarray(uses, bool)
    require(
        v.ndim == u.ndim == 1 and len(v) == len(u) and 0 < u.sum() < len(u),
        "Need both groups",
    )
    d = v[u, None] - v[~u]
    return float(np.mean((d > 0) + 0.5 * (d == 0)))


def analyze(path):
    root = ET.parse(path).getroot()
    a, b = map(_table, root.findall(".//table-wrap"))
    require(a.keys() == b.keys(), "Mismatched study tables")
    grades = np.array([int(a[j][6]) for j in a])
    clicks = np.array([int(b[j][2]) for j in a])
    purpose = [b[j][4] for j in a]
    require(
        set(purpose) == {"Bell", "Scanning", "Scanning+bell"}, "Purpose labels changed"
    )
    u = np.array(["Scanning" in k for k in purpose])
    ii, jj = np.triu_indices(len(clicks), k=1)
    same_grade = grades[ii] == grades[jj]
    gap = np.abs(clicks[ii] - clicks[jj])[same_grade]
    require(len(gap) > 0, "Expected multiple people in the same strength category")

    def describe(z):
        return {
            "n": len(z),
            "mean": round(float(z.mean()), 3),
            "sample_sd": round(float(z.std(ddof=1)), 3),
        }

    return {
        "baseline_table_clicks": describe(clicks),
        "with_scanning_listed": int(u.sum()),
        "bell_only": int((~u).sum()),
        "kendall_strength_and_clicks_spearman": round(
            float(spearmanr(grades, clicks).statistic), 5
        ),
        "same_kendall_grade_pairs": len(gap),
        "pairs_with_different_counts": int((gap > 0).sum()),
        "same_grade_pair_gap_median": float(np.median(gap)),
        "same_grade_pair_gap_max": int(gap.max()),
        "grade_groups_with_distinct_counts": sum(
            int(len(np.unique(clicks[grades == g])) > 1) for g in np.unique(grades)
        ),
        "cross_purpose_pairs": int(u.sum() * (~u).sum()),
        "cross_purpose_ordered_clicks": concordance(clicks, u),
        "cross_purpose_ordered_strength": concordance(grades, u),
    }
