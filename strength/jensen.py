"""Jensen et al. (2017), doi:10.1155/2017/1436519, pp. 3–6.

Changes to CC BY material: independently count *within-panel* paths in
Fig. 2b,d,g,h and bound intersections. Never align different panels by
drawing order. Observe 12 weeks before and 12 weeks during training.
Change signs refer to the plotted percentages, not clinical thresholds.
"""

import re
import unicodedata
from collections import Counter

import pymupdf

from junction.sources import require

# Panel selector (x of y-axis, y of zero, positive tick, connected paths).
PANELS = {
    "chair": (335, 163, 50, 4),
    "knee": (335, 280, 40, 5),
    "leg_power": (154, 593, 50, 5),
    "activation": (337, 593, 5, 5),
}


def read_means(doc):
    def plain(index):
        return "".join(unicodedata.normalize("NFKC", doc[index].get_text()).split())

    require("Subject6leftthestudy" in plain(2), "Check withdrawal")
    require("unabletoperformchairriseatPreandPost" in plain(4), "Check exclusion")
    require("n=5BaselinePrePost" in plain(5), "Check Table 2")
    out = {}
    # p. 4 sections 3.2 and 3.3, p. 6 Table 2 in the downloadable PDF.
    for name, page, label in (
        ("chair", 3, "Themeannumberofchairriseswas"),
        ("knee_Nm", 5, "KneeextensorstrengthNm"),
        ("leg_power_W", 5, "LegpowerW"),
        ("activation_pct", 3, "Voluntarymuscleactivationwas"),
    ):
        text = plain(page)
        require(text.count(label) == 1, "Check outcome label")
        post = text.split(label)[1]
        if page == 3:
            post = post.split("Post")[0]
            post = re.sub("atbaseline,|atPre,and|%versus", " ", post)
        # In Table 2 the pasted text has no spaces between cells.
        pairs = re.findall(r"(\d+\.\d)±(\d+\.\d)", post)[:3]
        require(len(pairs) == 3, "Check summary statistics")
        out[name] = {
            "means": [float(a) for a, _ in pairs],
            "sd": [float(b) for _, b in pairs],
        }
    return out


def panel(paths, spec):
    x, y, step, n = spec

    def near_axis(g):
        box = g["rect"]
        return (
            abs(box.x0 - x) < 1
            and abs(box.y0 - y) < 1
            and box.width > 140
            and box.height < 0.01
        )

    axes = [g["rect"].y0 for g in paths if near_axis(g)]
    require(len(axes) == 1, "Zero row changed")
    zero = axes[0]
    ticks = [
        g["rect"].y0
        for g in paths
        if abs(g["rect"].x1 - x) < 1
        and 2.9 < g["rect"].width < 3.1
        and g["rect"].height < 0.01
        and 20 < zero - g["rect"].y0 < 35
    ]
    require(len(ticks) == 1, "Positive tick changed")
    pts_per_percent = (zero - ticks[0]) / step

    # Match both ends to marker centres, retaining duplicates at the same position.
    def key(a, b):
        return round(a * 10), round(b * 10)

    markers = []
    pairs = []
    ends = []
    for g in paths:
        r = g["rect"]
        if not (
            x + 31 < r.x0 and r.x1 < x + 110 and r.y0 > zero - 68 and r.y1 < zero + 66
        ):
            continue
        if g["type"] == "f" and 4.13 < r.width < 4.15 and 4.13 < r.height < 4.15:
            markers.append(key((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        if g["type"] != "s" or len(g["items"]) != 1 or not (70.7 < r.width < 70.9):
            continue
        command, a, b = g["items"][0]
        require(command == "l", "Expected connected line")
        left, right = sorted([a, b], key=lambda p: p.x)
        pairs.append((zero - left.y, zero - right.y))
        ends.extend((key(left.x, left.y), key(right.x, right.y)))
    require(
        len(pairs) == n and len(markers) == 2 * n and Counter(markers) == Counter(ends),
        "Check marker alignment",
    )
    return pairs, pts_per_percent


def directions(pairs, width_pt, scale):
    """Sharp inclusive counts under independent endpoint error vs printed zero."""
    require(width_pt >= 0 and scale > 0 and pairs, "Invalid endpoint tolerance")

    def count(certain, possible):
        return [
            sum(certain(a, b) for a, b in pairs),
            sum(possible(a, b) for a, b in pairs),
        ]

    e = width_pt
    return {
        "before_down": count(lambda a, b: a < -e, lambda a, b: a < e),
        "during_down": count(lambda a, b: b < -e, lambda a, b: b < e),
        "during_up": count(lambda a, b: b > e, lambda a, b: b > -e),
        "down_then_down": count(
            lambda a, b: a < -e and b < -e, lambda a, b: a < e and b < e
        ),
        "down_then_up": count(
            lambda a, b: a < -e and b > e, lambda a, b: a < e and b > -e
        ),
        # Only for percentages taken relative to the start of each period.
        "down_then_above_initial_if_compound": count(
            lambda a, b: (
                a < -e
                and b > e
                and (100 + (a - e) / scale) * (100 + (b - e) / scale) > 10000
            ),
            lambda a, b: (
                a < e
                and b > -e
                and (100 + min(0, a + e) / scale) * (100 + (b + e) / scale) > 10000
            ),
        ),
    }


def overlap(x, y, total=5):
    """No links between panels are assumed beyond a common set of completers."""
    require(all(0 <= a <= b <= total for a, b in (x, y)), "Invalid count range")
    return [max(0, x[0] + y[0] - total), min(x[1], y[1])]


def summarize(panels, width):
    result = {
        k: directions(pairs, width, scale) for k, (pairs, scale) in panels.items()
    }
    result["among_five"] = {
        f"chair_{x}_and_{y}_down": overlap(result["chair"][x], result[y]["during_down"])
        for x in ("during_up", "down_then_up")
        for y in ("knee", "leg_power")
    }
    result["among_five"]["activation_up_and_knee_down"] = overlap(
        result["activation"]["during_up"], result["knee"]["during_down"]
    )
    result["among_five"]["activation_up_and_leg_power_down"] = overlap(
        result["activation"]["during_up"], result["leg_power"]["during_down"]
    )
    return result


def analyze(path):
    with pymupdf.open(path) as doc:
        raw = doc[4].get_drawings()
        panels = {k: panel(raw, v) for k, v in PANELS.items()}
        means = read_means(doc)
    return {
        "doi": "10.1155/2017/1436519",
        "reported": means,
        "paths": {k: len(v[0]) for k, v in panels.items()},
        "points_per_percentage_point": {k: round(v[1], 4) for k, v in panels.items()},
        "endpoint_error_pt": {str(w): summarize(panels, w) for w in [0, 0.5, 1, 2.1]},
    }
