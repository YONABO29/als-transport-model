"""Changes of plotted means, not of individuals. Chen et al., Fig. 1, p. 3.

doi:10.1038/s41591-026-04491-7. No images or original series distributed.
The cohort labels refer to the published comparison. Not dosing guidance.
"""

import itertools

import numpy as np
import pymupdf

from junction.sources import require


def arm(p):
    c = p["color"]
    if not c or c[2] > 0.85:
        return None
    if max(c) < 0.02:
        return "control"
    if c[0] > 0.9:
        return "late_high" if c[1] < 0.4 else "late_low"
    return None


def time_axis(drawings, xmin, xmax, y, days):
    ticks = sorted(
        p["rect"].x0
        for p in drawings
        if p["color"] == (0.0, 0.0, 0.0)
        and xmin < p["rect"].x0 < xmax
        and abs(p["rect"].y0 - y) < 0.1
        and p["rect"].width < 0.05
        and 2.5 < p["rect"].height < 3.3
    )
    require(len(ticks) == len(days), "Check tick count")
    coef = np.polyfit(ticks, days, 1)
    require(np.max(np.abs(np.polyval(coef, ticks) - days)) < 0.16, "Check time axis")
    return coef


def xy(p):
    lines = p["items"]
    require(all(t[0] == "l" for t in lines), "Only straight segments expected")
    require(
        all(abs(a[2] - b[1]) < 0.12 for a, b in itertools.pairwise(lines)),
        "Line discontinuity",
    )
    return np.array([list(t[1]) for t in lines] + [list(lines[-1][2])])


def motor(drawings, rotarod):
    # The first point sits on the other side of an axis break. Use its
    # magnitude but do not extrapolate a day across the break.
    start, end, zero, axis, n = (
        (275, 375, 150.47, 238.32, 4) if rotarod else (446, 540, 150.12, 410.47, 5)
    )
    coef = time_axis(drawings, start, end, zero, np.arange(140, 261, 20))
    axes = [
        p
        for p in drawings
        if abs(p["rect"].x0 - axis) < 0.1 and 80 < p["rect"].height < 90
    ]
    require(len(axes) == 1, "Review y-axis")
    ticks = [s[1].y for s in axes[0]["items"][1 : n + 1]]
    step = (ticks[0] - ticks[-1]) / (50 * (n - 1))
    require(
        abs(zero - ticks[0]) < 0.02 and np.ptp(np.diff(ticks)) < 0.1, "Review y scale"
    )
    out = {}
    for p in drawings:
        r = p["rect"]
        if not (
            axis + 10 < r.x0 < axis + 26
            and r.y0 > 65
            and r.y1 < 151
            and r.width > 35
            and len(p["items"]) in [6, 15]
        ):
            continue
        group = arm(p)
        if group is None:
            continue
        require(group not in out, "Only one path per comparison")
        a = xy(p)
        t = np.polyval(coef, a[1:, 0])
        require(
            np.max(np.abs(t - t.round())) < 0.2 and np.all(np.diff(t) > 1),
            "Ambiguous day",
        )
        out[group] = (np.r_[-1, t.round().astype(int)], (ticks[0] - a[:, 1]) / step)
    require(set(out) == {"late_high", "late_low", "control"}, "Missing curve")
    return out, step


def survival(drawings, onset):
    left, right, zero = (227, 340, 294.53) if onset else (370, 477, 294.19)
    coef = time_axis(drawings, left, right, zero, np.arange(100, 351, 50))
    output = {}
    for p in drawings:
        r = p["rect"]
        g = arm(p)
        if not g or not (
            left < r.x0 < left + 4
            and 218 < r.y0 < 225
            and 65 < r.height < 77
            and 9 < len(p["items"]) < 20
        ):
            continue
        require(g not in output, "Ambiguous step series")
        a = xy(p)
        # First horizontal plateau ends at the first down-step.
        times = np.polyval(coef, a[1::2, 0])
        fractions = 10 * (a[2::2, 1] - a[0, 1]) / (a[-1, 1] - a[0, 1])
        require(
            np.all(np.diff(times) > 0) and np.all(np.diff(fractions) > 0),
            "Step direction",
        )
        require(
            np.max(np.abs(fractions - np.round(fractions))) < 0.04, "Check step size"
        )
        # Conditional reading of ten starting subjects with no censoring.
        output[g] = {
            "first_step_day_approx": round(float(times[0]), 2),
            "crossed_by_day_126": int(
                np.max(fractions[times <= 126], initial=0).round()
            ),
            "crossed_by_day_151": int(
                np.max(fractions[times <= 151], initial=0).round()
            ),
        }
    require(len(output) == 3, "Missing step series")
    return output


def two_higher(z, ref, gap):
    """Both task means above the reference at two consecutive later rounds."""
    good = np.all(z[ref + 1 :] - z[ref] > gap, axis=1)
    return int(good.sum()), int(np.sum(good[1:] & good[:-1]))


def analyze(path):
    with pymupdf.open(path) as pdf:
        page = pdf[2]
        drawings = page.get_drawings()
        label = " ".join(page.get_text().split())
        require(
            "Median onset (days)" in label and "194.5" in label and "10% loss" in label,
            "Check endpoints",
        )
    b, bs = motor(drawings, True)
    c, cs = motor(drawings, False)
    onset = survival(drawings, True)
    end = survival(drawings, False)
    groups = {}
    for group in b:
        bt, bm = b[group]
        ct, cm = c[group]
        require(np.max(np.abs(bt - ct)) <= 2, "Gait and grip dates separated")
        cutoff = end[group]["first_step_day_approx"] - 1
        use = (bt < cutoff) & (ct < cutoff)
        z = np.c_[bm, cm][use]
        positions = np.flatnonzero(np.maximum(bt, ct) < 151)
        base = int(positions[-1])
        require(base == 2 and use[base], "Inconsistent reference")
        selected = np.array([0, 1, 2, 3, 4, 5, 6])
        # Summaries at selected rounds. The control has attrition after round 3.
        rows = np.c_[bm, cm][selected]
        options = {}
        for tol in (0, 0.25, 0.5, 1.5):
            gap = 2 * tol / np.array([bs, cs])
            cnt = two_higher(z, base, gap)
            opt = two_higher(z, base, -gap) if tol else cnt
            options[str(tol)] = {
                "both_lower_at_reference_than_opening_even_with_error": bool(
                    np.all(z[0] - z[base] > gap)
                ),
                "later_both_higher_rounds": [cnt[0], opt[0]],
                "adjacent_later_pairs_both_higher": [cnt[1], opt[1]],
            }
        groups[group] = {
            "onset": onset[group],
            "endpoint": end[group],
            "before_first_endpoint_rounds_after_reference": len(z) - base - 1,
            "first_round_unknown_day": bool(bt[0] < 0 and ct[0] < 0),
            "reference_days": [int(bt[base]), int(ct[base])],
            "early_approx_s_gf": {
                str(i + 1): r.round(2).tolist()
                for i, r in zip(selected, rows, strict=True)
                if i in (0, 2, 5, 6)
            },
            "approximate_days_after_axis_break": np.c_[bt[1:7], ct[1:7]].tolist(),
            "at_day_168_vs_reference_s_gf": (rows[5] - rows[base]).round(2).tolist(),
            "at_day_168_vs_opening_s_gf": (rows[5] - rows[0]).round(2).tolist(),
            "sensitivity_in_pdf_points": options,
        }
    return {
        "doi": "10.1038/s41591-026-04491-7",
        "interpretation": "Group means on near dates, not a joint record for any animal. Control attrition precedes day 168.",
        "reference": "Last plotted observations before the second late-treatment marker. Already on treatment.",
        "points_per_unit_s_gf": [round(float(bs), 5), round(float(cs), 5)],
        "groups": groups,
    }
