"""Hu et al., Medicine 2024, Figures 1–2. A single case, aggregate transitions only.

The two plots use different dates. Red annotations partly obscure markers.
Do not infer event times, treatment effects, or removed observations.
"""

from itertools import product

import numpy as np
import pymupdf

from junction.sources import require

# Day coordinates read from the date axis of the peg plot. Use the actual
# image geometry to look for a corresponding marker in the grip panel.
DAYS = np.array([13, 21, 28, 34, 41, 48, 55, 62, 69, 76, 83, 90, 97, 104])


def read_panel(image, axis, blue, cut, shift):
    left, right, zero, top, maximum = axis
    r, g, b = image.transpose(2, 0, 1)
    if blue:
        mask = (b - r > 55 + cut) & (b - g > 15) & (g - r > 25)
    else:
        mask = (r - g > 36 + cut) & (g - b > 22) & (g > 79 + cut)
    y = []
    for day in DAYS:
        x = round(left + day * (right - left) / 105) + shift
        ii, jj = np.where(mask[top - 6 : zero + 5, x - 7 : x + 8])
        if len(ii) < 4:
            y.append(np.nan)
            continue
        # Suppress isolated JPEG pixels near the red annotations. Require
        # most accepted pixels to belong to one marker-sized band.
        keep = np.abs(ii - np.median(ii)) <= 8
        require(keep.mean() >= 0.8, "Check annotation overlap")
        ii, jj = ii[keep], jj[keep]
        require(abs(np.median(jj) - 7 + shift) <= 6, "Review marker day")
        y.append(float(np.median(ii) + top - 6))
    return maximum * (zero - np.asarray(y)) / (zero - top)


def transitions(peg, grip, tolerance=(0, 0), skip_touching=None, skip_interval=None):
    """Count direction changes on adjacent matched visits only."""
    require(len(peg) == len(grip) and len(peg) >= 2, "Need matched dates")
    dp = np.diff(peg)
    dg = np.diff(grip)
    allowed = np.ones(len(dp), bool)
    if skip_touching is not None:
        left = np.arange(len(dp))
        allowed = (left != skip_touching) & (left + 1 != skip_touching)
    if skip_interval is not None:
        allowed[skip_interval] = False
    p, g = tolerance
    inverse_up = (dg > 2 * g) & (dp < -2 * p)
    inverse_down = (dg < -2 * g) & (dp > 2 * p)
    same_up = (dg > 2 * g) & (dp > 2 * p)
    same_down = (dg < -2 * g) & (dp < -2 * p)
    enough = (np.abs(dg) > 2 * g) & (np.abs(dp) > 2 * p)
    return {
        "transitions": int(allowed.sum()),
        "grip_up_peg_down": int((inverse_up & allowed).sum()),
        "grip_down_peg_up": int((inverse_down & allowed).sum()),
        "both_up": int((same_up & allowed).sum()),
        "both_down": int((same_down & allowed).sum()),
        "unresolved_or_tied": int((~enough & allowed).sum()),
    }


def analyze(path):
    with pymupdf.open(path) as doc:
        ims = []
        for k, _, w, h, *_ in doc[2].get_images():
            pix = pymupdf.Pixmap(doc, k)
            ims.append(
                np.frombuffer(pix.samples, np.uint8).reshape(h, w, 3).astype(int)
            )
    a, b = ims
    require(a.shape == (379, 1300, 3) and b.shape == (411, 1000, 3), "Changed PDF")
    # Approximate allowance per reading, well over a marker radius.
    tol = (1, 0.30)
    out = {
        "people": 1,
        "source": "10.1097/MD.0000000000037401",
        "per_reading_tolerance_peg_kg": list(tol),
    }
    for side, axis in [
        ("right", (25, 614, 222, 45, 25)),
        ("left", (665, 1270, 217, 52, 25)),
    ]:

        def get(cut, shift, axis=axis, side=side):
            peg = read_panel(a, axis, False, cut, shift)
            grip = read_panel(b, (55, 972, 286, 59, 7), side == "right", cut, shift)
            require(
                np.all(np.isfinite(peg)) and np.array_equal(np.isnan(grip), DAYS == 41),
                "Unexpected unmatched dates",
            )
            at = np.isfinite(grip)
            return np.rint(peg[at]), grip[at]

        p, g = get(0, 0)
        i = int(np.flatnonzero(DAYS[DAYS != 41] == 90)[0])
        matched = np.flatnonzero(DAYS != 41)
        gap = int(np.flatnonzero(np.diff(matched) != 1).item())
        # Compare the final two matched dates without drawing any causal conclusion.
        readings = [get(c, h) for c, h in product((-8, 0, 8), (-1, 0, 1))]
        repeated = [transitions(x, y, tol) for x, y in readings]

        def bounds(key, rows=repeated):
            return [min(r[key] for r in rows), max(r[key] for r in rows)]

        out[side] = {
            "matched_dates": len(p),
            "printed_date_points_peg": len(DAYS),
            "nominal": transitions(p, g),
            "strict": transitions(p, g, tol),
            "strict_omit_both_transitions_touching_position_change": transitions(
                p, g, tol, i
            ),
            "strict_omit_position_and_incomplete_interval": transitions(
                p, g, tol, i, gap
            ),
            "strict_counts_over_9_marker_reads": {k: bounds(k) for k in repeated[0]},
            "last_grip_delta_kg_over_9_reads": [
                round(float(f(y[-1] - y[-2] for _, y in readings)), 3)
                for f in [min, max]
            ],
            "last_peg_delta_over_9_reads": [
                int(f(x[-1] - x[-2] for x, _ in readings)) for f in [min, max]
            ],
        }
    return out
