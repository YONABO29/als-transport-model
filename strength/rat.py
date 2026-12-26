"""Conditional lower bounds from group-level read-offs. No animal trajectories inferred."""

from math import isfinite, sqrt

import numpy as np
import pymupdf

from junction.sources import require

# Huang et al. Fig.4E/F, embedded publisher raster, coordinates from top left.
# Means, follow-up SD caps and final reference marker read manually, checked below.
# Baseline error bars are not imputed. Time ticks are not equally spaced in weeks.
PANELS = {
    "distance": {
        "unit": "cm",
        "span": 5000,
        "top": 342,
        "zero": 496.5,
        "x": [96, 138, 179, 220, 261, 302],
        "mean": [490.5, 459, 404, 381.5, 389.5, 393.5],
        "lower": [414, 406],
        "control": 378.5,
    },
    "grip": {
        "unit": "g",
        "span": 800,
        "top": 342,
        "zero": 496,
        "x": [403, 441, 480, 518, 557, 595],
        "mean": [489, 466.5, 432.5, 431, 417, 419.5],
        "upper": [404.5, 404.5],
        "lower": [430, 435.5],
        "control": 371.5,
    },
}


def validate(path):
    with pymupdf.open(path) as pdf:
        items = pdf[5].get_images()
        require(len(items) == 1 and items[0][2:4] == (608, 552), "Figure 4 changed")
        pix = pymupdf.Pixmap(pdf, items[0][0])
        if pix.colorspace.n != 3:
            pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
        rgb = (
            np.frombuffer(pix.samples, dtype=np.uint8)
            .reshape(552, 608, pix.n)
            .astype(float)
        )
    green = rgb[:, :, 1] - np.maximum(rgb[:, :, 0], rgb[:, :, 2])
    for p in PANELS.values():
        for x, y in zip(p["x"], p["mean"]):
            low = int(y) - 6
            yy = (
                np.flatnonzero(
                    (green[low : low + 13, x - 6 : x + 7] > 55).sum(axis=1) >= 5
                )
                + low
            )
            require(
                len(yy) >= 4 and abs((yy.max() + yy.min()) / 2 - y) <= 1,
                "Green center changed",
            )
        for cap in ["lower", "upper"]:
            for x, y in zip(p["x"][-2:], p.get(cap, [])):
                require(
                    np.max(green[int(y) - 1 : int(y) + 3, x - 2 : x + 3]) > 55,
                    "Follow-up cap not found",
                )
        x = p["x"][-1]
        y = int(p["control"])
        dark = rgb[y - 8 : y + 10, x - 6 : x + 7, :3].max(axis=2) < 80
        yy = np.flatnonzero(dark.sum(axis=1) >= 6) + y - 8
        require(
            len(yy) >= 4 and abs((yy.max() + yy.min()) / 2 - p["control"]) <= 1,
            "Control center changed",
        )


def value(y, p, zero=0, top=0):
    return p["span"] * (p["zero"] + zero - y) / (p["zero"] + zero - p["top"] - top)


def limits(p, px, axis=1):
    # Independent outer envelopes. Maximize baseline, minimize later means,
    # maximize SD. Opposing scale errors need not be attainable together.
    y = p["mean"]
    first = value(y[0] - px, p, axis, axis)
    late = [value(a + px, p, -axis, -axis) for a in y[-2:]]
    scale = p["span"] / (p["zero"] - p["top"] - 2 * axis)
    if "upper" in p:
        sd = [((b - a) / 2 + px) * scale for a, b in zip(p["upper"], p["lower"])]
    else:
        # The 4-week upper cap in E overlaps the control. Use the lower cap.
        sd = [(b - a + 2 * px) * scale for a, b in zip(y[-2:], p["lower"])]
    return first, late, sd


def lower_sum(n, k, mean, sd):
    """Cauchy-Schwarz. Valid for either sample or population SD and nonnegative values."""
    require(
        n >= 1 and 0 <= k <= n and all(isfinite(x) and x >= 0 for x in (mean, sd)),
        "Invalid moment bounds",
    )
    return max(0, k * mean - sd * sqrt(k * (n - k)))


def failure_cap(n, first, late, sd, margin=0):
    """Bound distinct failures in a shared set, assigning each to one failed visit."""
    require(
        len(late) == len(sd) == 2
        and n >= 1
        and all(isfinite(v) and v >= 0 for v in (first, margin, *late, *sd)),
        "Check dimensions",
    )
    for k in range(n, -1, -1):
        for j in range(k + 1):
            required = lower_sum(n, j, late[0], sd[0]) + lower_sum(
                n, k - j, late[1], sd[1]
            )
            if required <= n * first + k * margin + 1e-9:
                return k
    raise ValueError("Empty failure set must be feasible")


def paired(n, m, failures):
    """m of n animals in common to every task and visit. No match implies a zero floor."""
    failures = tuple(failures)
    require(
        0 <= m <= n and all(0 <= k <= n for k in failures), "Invalid shared membership"
    )
    return max(0, m - sum(failures))


def scenario(read, grip, distance):
    fails = {
        k: failure_cap(7, *read[k], v)
        for k, v in [("grip", grip), ("distance", distance)]
    }
    return {
        "strict_margin_g_cm": [grip, distance],
        "at_least_per_endpoint_if_7_shared": {k: 7 - v for k, v in fails.items()},
        "joint_lower_by_common_membership_0_through_7": [
            paired(7, m, fails.values()) for m in range(8)
        ],
    }


def common_axis(p, px, axis=1):
    """Other sensitivity. Within each panel all points share a calibration.

    Express the subset constraints in pixels. The sum of positive parts on
    the left increases by at most k per unit zero displacement, while the
    right side increases by at least n. The most permissive common zero
    is the largest one, and the top tick is the smallest (margin >= 0).
    Leave center vs cap read-off errors independently conservative.
    """
    span = p["zero"] - p["top"] + 2 * axis
    first = value(p["mean"][0] - px, p, axis, -axis)
    late = [value(y + px, p, axis, -axis) for y in p["mean"][-2:]]
    scale = p["span"] / span
    if "upper" in p:
        sd = [((b - a) / 2 + px) * scale for a, b in zip(p["upper"], p["lower"])]
    else:
        sd = [(b - a + 2 * px) * scale for a, b in zip(p["mean"][-2:], p["lower"])]
    return first, late, sd


def analyze(path):
    validate(path)
    means = {}
    for k, p in PANELS.items():
        m = [value(y, p) for y in p["mean"]]
        ref = value(p["control"], p)
        means[k] = {
            "unit": p["unit"],
            "means": m,
            "control_week8": ref,
            "week8_pct_control": 100 * m[-1] / ref,
        }
    out = {}
    for px in [1, 2, 3, 4]:
        read = {k: limits(p, px) for k, p in PANELS.items()}
        shared = {k: common_axis(p, px) for k, p in PANELS.items()}
        out[str(px)] = {
            "common_axis_sensitivity": [
                scenario(shared, g, d) for g, d in [(0, 0), (50, 500), (100, 1000)]
            ],
            "baseline_upper_followup_lower_sd_upper": read,
            "tests": [
                scenario(read, g, d) for g, d in [(0, 0), (50, 500), (100, 1000)]
            ],
        }
    return {
        "source": "Huang et al. J Clin Invest 2012, Fig 4E/F. Manual plot readings.",
        "n_assumed": 7,
        "weeks": [0, 1, 2, 3, 4, 8],
        "read_off": means,
        "axis_px": 1,
        "by_marker_and_cap_px": out,
        "claim": "Conditional counts, not observed responders. Without known overlap the lower bound is zero.",
    }
