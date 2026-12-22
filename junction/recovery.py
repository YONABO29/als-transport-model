"""Viteri et al. (2026), Supplement 2, Tables S2.25-34. Published group summaries."""

import re
from decimal import Decimal
from math import sqrt
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from .sources import require

NS = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
NAMES = (
    "Cranial MEP",
    "Cervical MEP",
    "CMAP",
    "SMUP",
    "MUNE",
    "Twitch",
    "Tetanic",
    "RNS",
    "Grip strength",
    "Rotarod",
)
GROUPS = ("Control-Vehicle", "TDP43-Vehicle", "TDP43-Senolytic")
BASE, MID, FINAL = "Baseline", "Mid-time point", "Final time point"


def plain(node):
    return "".join(x.text or "" for x in node.iter(NS + "t")).strip()


def read_tables(path):
    with ZipFile(path) as src:
        body = ET.fromstring(src.read("word/document.xml")).find(NS + "body")
    current = None
    panels = {}
    for obj in body:
        if obj.tag == NS + "p" and plain(obj).startswith("Table "):
            current = None
            match = re.fullmatch(r"Table S2\.(\d+)\. Fig\. 2\. ([\w ]+)\.", plain(obj))
            if match and 25 <= int(match[1]) <= 34:
                number = int(match[1])
                require(match[2] == NAMES[number - 25], "Outcome label mismatch")
                current = panels[number] = []
        elif obj.tag == NS + "tbl" and current is not None:
            current.append(
                [[plain(cell) for cell in row.findall(NS + "tc")] for row in obj.findall(NS + "tr")]
            )
    require(list(panels) == list(range(25, 35)), "Missing motor endpoints")
    return panels


def describe(number, tables):
    rows, model, pairs = tables[0], tables[1], tables[-1]
    require(
        rows[0][:3] == ["Timepoint", "Group", "N"] and " x " in model[-1][0], "Unexpected model rows"
    )
    require(pairs[0] == ["Timepoint", "Comparison", "Adjusted P Value"], "Unexpected p header")
    times = [BASE, MID, FINAL] if number in [33, 34] else [BASE, FINAL]
    stats = {k: {} for k in times}
    for t, arm, n, value, sd in rows[1:]:
        require(arm in GROUPS and arm not in stats[t], "Missing or duplicate arm")
        stats[t][arm] = {"n": int(n), "value": value, "sd": sd}
    pvalues = {t: p for t, name, p in pairs[1:] if name == GROUPS[1] + " vs. " + GROUPS[2]}
    require(set(pvalues) == set(times), "Missing contrast")

    def value(t, a):
        return Decimal(stats[t][a]["value"])

    return {
        "name": NAMES[number - 25],
        "statistic": rows[0][3],
        "summary": stats,
        "final_minus_baseline": {g: float(value(FINAL, g) - value(BASE, g)) for g in GROUPS},
        "treated_minus_disease": {
            t: float(value(t, GROUPS[2]) - value(t, GROUPS[1])) for t in times
        },
        "reported_adjusted_p_for_pair": pvalues,
        "reported_omnibus_interaction_p": model[-1][-1],
    }


def bounds(n, m, base, sd, later, radius=0.005, ddof=1):
    """Outer interval for the change in the mean of any retained subset of m out of n.

    Its mean at baseline differs from the full baseline mean by d. The between-
    subset sum of squares m*n*d^2/(n-m) cannot exceed (n-ddof)*sd^2. If m=n,
    d is zero. The rounding allowance is applied to both means and the SD.
    """
    require(0 < m <= n and sd >= 0 and radius >= 0 and ddof in (0, 1), "Invalid subset")
    spread = (sd + radius) * sqrt((n - ddof) * (n - m) / (m * n))
    delta = later - base
    half = 2 * radius + spread
    return [delta - half, delta + half]


def sensitivity(panel, ddof):
    require(
        panel["name"] == "Rotarod" and panel["statistic"] == "Mean",
        "Subset bound requires an unadjusted mean",
    )
    stats = panel["summary"]
    out = {}
    for t in (MID, FINAL):
        ranges = {}
        for group in GROUPS[1:]:
            a, b = stats[BASE][group], stats[t][group]
            ranges[group] = bounds(
                a["n"], b["n"], float(a["value"]), float(a["sd"]), float(b["value"]), ddof=ddof
            )
        control, treated = (ranges[k] for k in GROUPS[1:])
        ranges["difference_of_changes"] = [treated[0] - control[1], treated[1] - control[0]]
        out[t] = ranges
    return out


def analyze(path):
    results = {str(n): describe(n, tables) for n, tables in read_tables(path).items()}
    return {
        "source": "motor",
        "panels": results,
        "subset_assumption": "ordinary means, retained subsets, +/- 0.005 rounding, s/g",
        "rotarod_sample_SD": sensitivity(results["34"], 1),
        "rotarod_population_SD": sensitivity(results["34"], 0),
    }
