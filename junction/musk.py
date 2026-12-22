"""Read the drawn mouse comparisons of Tan et al. 2026, Figures 3B, 3C and 7C-E.

Ratios are relative to the first response. Pairing is unknown. The dots give
a check on the graphic, without identifying mice across panels.
"""

from math import sqrt
from statistics import mean, median, stdev

import pymupdf as fitz

from .sources import require

GROUPS = ("GFP", "GR", "GR_X17", "GR_ISRIB")
# Panel, PDF page, y-axis path, number of labels, extremes, start of bars,
# start of each dot series, per-panel number of plotted observations, mouse count.
PANELS = [
    ("3B", 5, 249, 6, 0, 10, 223, [264, 271, 278], [6, 6, 6], [6, 6, 6]),
    ("3C", 5, 22, 5, 0, 200, 0, [41, 48, 55], [6, 6, 6], [6, 6, 6]),
    ("7E", 12, 307, 6, 60, 110, 298, [317, 335, 355, 370], [15, 17, 12, 12], [8, 9, 6, 6]),
]
# 40 Hz in 7C and stimulus 10 in 7D. Colors correspond to 7E series.
TERMINALS = [("7C", 7, [25, 51, 140, 86], 6), ("7D", 445, [477, 513, 606, 550], 10)]


def axis(paths, index, n_ticks, ymin, ymax):
    a = paths[index]["rect"]
    ticks = [p["rect"].y0 for p in paths[index + 1 : index + 1 + n_ticks]]
    require(a.width < 0.01 and a.height > 60, "Invalid y-axis")
    require(
        max(abs(y - (a.y1 - a.height * i / (n_ticks - 1))) for i, y in enumerate(ticks)) < 0.005,
        "Tick spacing changed",
    )
    return lambda y: ymin + (a.y1 - y) * (ymax - ymin) / a.height


def point(p, convert):
    r = p["rect"]
    require(
        p["type"] == "f"
        and len(p["items"]) == 4
        and all(e[0] == "c" for e in p["items"])
        and abs(r.width - r.height) < 0.005
        and 2.7 < r.width < 3.7,
        "Invalid circle",
    )
    return convert((r.y0 + r.y1) / 2)


def mouse_bounds(values, n):
    # Assume each animal contributes one or two distinct tibialis anterior
    # muscles. Even n_tissues = 2*n => all pairs, odd 2*n-1 => one singleton.
    # For fixed singleton, sorted adjacent pairs maximize the sum of squared
    # pair means and opposite-end pairs minimize it by rearrangement.
    v = sorted(values)
    require(len(v) in (2 * n, 2 * n - 1), "Expected zero or one singleton")
    summaries = []
    for i in range(len(v)) if len(v) % 2 else [None]:
        singles = [] if i is None else [v[i]]
        rem = v if i is None else v[:i] + v[i + 1 :]
        for pairs in (zip(rem[::2], rem[1::2]), zip(rem[: len(rem) // 2], reversed(rem))):
            avgs = singles + [(a + b) / 2 for a, b in pairs]
            require(len(avgs) == n, "Mouse count")
            summaries.append((mean(avgs), stdev(avgs) / sqrt(n)))
    means, sems = zip(*summaries)
    return {
        "mouse_mean_min": min(means),
        "mouse_mean_max": max(means),
        "mouse_sem_min": min(sems),
        "mouse_sem_max": max(sems),
        "one_muscle_per_mouse_min": mean(v[:n]),
        "one_muscle_per_mouse_max": mean(v[-n:]),
    }


def analyze(path):
    with fitz.open(path) as doc:
        pages = {k: doc[k - 1].get_drawings() for k in (5, 12)}
    nmarks, summary, matched = 0, [], []
    endpoint = {}
    for label, page, idx, nt, low, high, bars, starts, counts, mice in PANELS:
        paths = pages[page]
        convert = axis(paths, idx, nt, low, high)
        for j, (group, start, n, m) in enumerate(zip(GROUPS, starts, counts, mice)):
            bar = paths[bars + j]["rect"]
            bar_value = convert(bar.y0)
            dots = paths[start : start + n]
            values = [point(p, convert) for p in dots]
            require(
                all(bar.x0 < (p["rect"].x0 + p["rect"].x1) / 2 < bar.x1 for p in dots),
                "Series x position",
            )
            require(abs(bar_value - mean(values)) < (high - low) * 0.0005, "Mean and bar disagree")
            # SEM line has either one path with both caps or separate paths.
            if label == "7E":
                sem_mark = (
                    abs(convert(paths[start - 3]["rect"].y0) - convert(paths[start - 1]["rect"].y0))
                    / 2
                )
            else:
                r = paths[start - 1]["rect"]
                sem_mark = abs(convert(r.y0) - convert(r.y1)) / 2
            sem = stdev(values) / sqrt(n)
            require(abs(sem - sem_mark) < (high - low) * 0.001, "SEM and point scatter disagree")
            nmarks += len(values)
            summary.append(
                {
                    "panel": label,
                    "group": group,
                    "marks": n,
                    "mice": m,
                    "mean_est": mean(values),
                    "median_est": median(values),
                    "bar_est": bar_value,
                    "mark_sem_est": sem,
                    "sem_mark_est": sem_mark,
                    "leave_one_min": min((sum(values) - v) / (n - 1) for v in values),
                    "leave_one_max": max((sum(values) - v) / (n - 1) for v in values),
                }
            )
            if label == "7E":
                matched.append(dict(group=group, tissues=n, mice=m, **mouse_bounds(values, m)))
                endpoint[label, group] = mean(values)
    paths = pages[12]
    for label, idx, ends, train in TERMINALS:
        convert = axis(paths, idx, 6, 80, 105)
        for name, pos in zip(GROUPS, ends):
            require(
                abs(point(paths[pos + 1 - train], convert) - 100) < 0.02, "First reference changed"
            )
            endpoint[label, name] = point(paths[pos], convert)
    require(nmarks == 92 and len(endpoint) == 12, "Missing points")
    cross = [
        dict(
            panel=p,
            **{g: endpoint[p, g] for g in GROUPS},
            x17_minus_gr_pp=endpoint[p, "GR_X17"] - endpoint[p, "GR"],
        )
        for p in ["7C", "7D", "7E"]
    ]
    gr, x17 = matched[1:3]
    intervals = {}
    for key in ("mouse_mean", "one_muscle_per_mouse"):
        intervals[key] = [x17[key + "_min"] - gr[key + "_max"], x17[key + "_max"] - gr[key + "_min"]]
    return {
        "source": "musk",
        "drawn_marks": nmarks,
        "panels": summary,
        "tenth_over_first_40Hz_estimates": cross,
        "mouse_bounds_7E": matched,
        "x17_minus_gr": intervals,
        "unit": "Grip per weight, rotarod seconds and 10th to 1st CMAP ratio in percent",
    }
