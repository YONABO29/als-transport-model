"""Aggregate printed group changes from Smith et al. 2025 Figure 2.

Read only Figure 2, p. 315 (PDF page 5). Do not save identifiers, individual
columns, images or reconstructed records. The published label and caption
disagreements are why the lower panels are analysed separately.
"""

from hashlib import sha256
from pathlib import Path
from statistics import mean, median

import pymupdf

EXPECTED = "27a5aefaeb429a49a39404f7a4af664ed8b39c814a092dcc66a8bb833df42e5f"
# First two colored series and top/bottom grid lines from the pinned PDF.
# A third, projected series in A is deliberately unused.
# key: start series, first value label, count per series, grid, scale, tolerance.
PANELS = {
    "ALSFRS_R": (4, 8, 6, (3, 7), 60, 0.10),
    "HHD_sum_lb": (50, 53, 6, (49, 52), 1500, 1.5),
    "FIM_motor": (84, 87, 6, (83, 86), 100, 0.12),
    "walk_10m_speed_m_s": (118, 121, 4, (117, 120), 2, 0.06),
    "timed_up_and_go_s": (149, 152, 4, (148, 151), 25, 0.08),
    "stands_30s": (179, 182, 4, (178, 181), 15, 0.04),
}

# The digit outlines in this particular PDF can be read by counting path
# segments of their exterior and interior contours. A pair gives the total
# number of segments and the number of straight segments. This is not OCR
# intended for any other document.
PATTERNS = {
    ((16, 0), (16, 0)): "0",
    ((11, 5),): "1",
    ((22, 7),): "2",
    ((32, 5),): "3",
    ((11, 11), (3, 3)): "4",
    ((26, 7),): "5",
    ((33, 3),): "6",
    ((7, 7),): "7",
    ((22, 0), (11, 0), (11, 0)): "8",
    ((35, 3),): "9",
    ((8, 0),): ".",
}


def require(flag, msg):
    if not flag:
        raise ValueError(msg)


def read_number(drawing):
    contours = []
    previous = None
    for kind, start, *rest in drawing["items"]:
        require(kind in ("l", "c"), "Non-numeric mark in a label")
        if start != previous:
            contours.append([0, 0])
        contours[-1][0] += 1
        contours[-1][1] += int(kind == "l")
        previous = rest[-1]
    left = tuple(tuple(c) for c in contours)
    label = ""
    while left:
        matches = [(p, digit) for p, digit in PATTERNS.items() if left[: len(p)] == p]
        require(len(matches) == 1, "Unknown glyph or ambiguous segmentation")
        p, digit = matches[0]
        label += digit
        left = left[len(p) :]
    return float(label)


def read_panel(drawings, name):
    first, start, n, (top, zero), scale, tol = PANELS[name]
    axis = drawings[zero]["rect"].y0 - drawings[top]["rect"].y0
    require(axis > 0, "Axis")
    series = []
    bar_series = []
    for offset in range(2):
        group = drawings[first + offset]
        require((group["fill"][0] > 0.5) == bool(offset), "Series colors")
        bars = sorted(
            [x[1] for x in group["items"] if x[0] == "re"], key=lambda b: b.x0
        )
        j = start + n * offset
        labels = sorted(drawings[j : j + n], key=lambda d: d["rect"].x0)
        require(len(bars) == len(labels) == n, "Panel size")
        values = []
        estimated = []
        for bar, label in zip(bars, labels):
            require(abs(bar.y1 - drawings[zero]["rect"].y0) < 0.01, "Bar bottom")
            box = label["rect"]
            require(
                abs((bar.x0 + bar.x1 - box.x0 - box.x1) / 2) < 0.7, "Numeric alignment"
            )
            value = read_number(label)
            via_bar = scale * bar.height / axis
            require(abs(via_bar - value) < tol, "Bar height and printed value differ")
            values.append(value)
            estimated.append(via_bar)
        series.append(values)
        bar_series.append(estimated)
    return series, bar_series


def summary(pair, smaller=False):
    a, b = pair
    changes = [y - x for x, y in zip(a, b)]
    sign = -1 if smaller else 1
    return {
        "n": len(a),
        "initial_mean": mean(a),
        "latest_mean": mean(b),
        "mean_change": mean(changes),
        "median_change": median(changes),
        "higher": sum(x > 0 for x in changes),
        "lower": sum(x < 0 for x in changes),
        "unchanged": changes.count(0.0),
        "favorable_direction": sum(x * sign > 0 for x in changes),
    }


def relative(hhd):
    return [100 * (y - x) / x for x, y in zip(*hhd)]


def combine_panels(hhd, als, fim):
    # Relative changes computed separately. Mean percentages need not equal
    # the relative change in the group sum.
    rates = relative(hhd)
    changes = [y - x for x, y in zip(*hhd)]
    diff = [y - x for x, y in zip(*als)]
    independence = [y - x for x, y in zip(*fim)]
    require(
        len(rates) == len(diff) == len(independence) == 6, "Check panels A through C"
    )
    # Unknown values inside independently rounded half-unit intervals.
    lo, hi = [
        [100 * ((b + d) / (a - d) - 1) for a, b in zip(*hhd)] for d in (-0.5, 0.5)
    ]

    def count(vals, cut, with_score=False):
        return sum(r > cut and (not with_score or a > 0) for r, a in zip(vals, diff))

    cuts = {}
    for cut in (0, 2, 5, 10, 20):
        cuts[str(cut)] = {
            "hhd_higher_than_cut": count(rates, cut),
            "and_alsfrs_r_up": count(rates, cut, True),
            "hhd_rounding_range": [count(v, cut) for v in (lo, hi)],
            "joint_rounding_range": [count(v, cut, True) for v in (lo, hi)],
        }
    single = [mean(rates[:i] + rates[i + 1 :]) for i in range(len(rates))]
    without_two = [r for _, r in sorted(zip(changes, rates))[:-2]]
    return {
        "n": len(rates),
        "hhd_mean_individual_pct": mean(rates),
        "hhd_median_individual_pct": median(rates),
        "hhd_group_sum_pct": 100 * sum(changes) / sum(hhd[0]),
        "hhd_mean_pct_half_unit_interval": [mean(lo), mean(hi)],
        "hhd_median_pct_half_unit_interval": [median(lo), median(hi)],
        "hhd_mean_pct_drop_one_range": [min(single), max(single)],
        "hhd_mean_pct_without_two_largest_gains": mean(without_two),
        "hhd_net_lb_without_two_largest_gains": sum(sorted(changes)[:-2]),
        "hhd_increase_and_alsfrs_r_unchanged": sum(
            x > 0 and a == 0 for x, a in zip(rates, diff)
        ),
        "all_three_higher": sum(
            x > 0 and a > 0 and b > 0 for x, a, b in zip(rates, diff, independence)
        ),
        "sensitivity_strictly_above_pct": cuts,
    }


def analyze(path):
    path = Path(path)
    require(sha256(path.read_bytes()).hexdigest() == EXPECTED, "Unexpected input PDF")
    with pymupdf.open(path) as doc:
        drawings = doc[4].get_drawings()
    panels = {}
    by_height = {}
    checks = {}
    for key in PANELS:
        series, estimated = read_panel(drawings, key)
        panels[key] = series
        by_height[key] = estimated
        checks[key] = max(
            abs(x - y) for a, b in zip(series, estimated) for x, y in zip(a, b)
        )
    keys = ("HHD_sum_lb", "ALSFRS_R", "FIM_motor")
    return {
        "source": "Smith et al. 2025, Fig. 2A-F, graph titles; untested case-series contrasts",
        "by_panel": {
            k: summary(p, k == "timed_up_and_go_s") for k, p in panels.items()
        },
        "A_B_C_matching_plot_order": combine_panels(*(panels[k] for k in keys)),
        "height_check": {
            "n_labels": sum(len(v) * len(v[0]) for v in panels.values()),
            "max_abs_diff_from_labels": checks,
            "hhd_mean_rate_via_bars": mean(relative(by_height[keys[0]])),
        },
    }
