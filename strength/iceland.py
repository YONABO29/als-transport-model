"""Direction of grip strength change under ambiguous figure legends.

Thorarinsson et al. (2026), Fig. 1a–d, https://doi.org/10.1007/s00415-025-13579-y .
Use plotted visits in order. No dates, identities or row data are written.
The first measurement in three panels is months after treatment initiation.
The 1a caption disagrees with the plotted date. No causal interpretation.
"""

from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

import numpy as np
import pymupdf

EXPECTED = "6707aa6657f1e507af0ad606a45b03b18b23662ce30f0b4c284f07a73524f6f3"

# Each panel gives x-coordinates of visits, vertical crop, two labeled grid
# rows (pixel y, value in kg), R/L legend colours, and count of same-colour
# solid traces (grip, also elbow flexion in the first three panels).
GREEN, YELLOW = (0, 158, 115), (240, 228, 66)
ORANGE, SKY = (230, 159, 0), (86, 180, 233)
PANELS = [
    ((82, 305, 528, 750), (30, 387), ((37, 25), (323, 5)), (GREEN, YELLOW), 2),
    ((1109, 1443, 1776), (30, 387), ((71, 14), (340, 2)), (ORANGE, SKY), 2),
    ((80, 392, 702), (500, 855), ((501, 50), (810, 10)), (ORANGE, SKY), 2),
    ((1105, 1690), (500, 855), ((513, 70), (812, 10)), (ORANGE, SKY), 1),
]


def require(flag, message):
    if not flag:
        raise ValueError(message)


def color_pixels(img, color):
    # Allow antialiasing along the segment between the legend colour and white.
    v = 255.0 - np.array(color)
    w = 255.0 - img
    alpha = (v * w).sum(axis=2) / np.dot(v, v)
    residual = w - alpha[:, :, None] * v
    return (alpha > 0.25) & ((residual**2).sum(axis=2) < 18**2)


def fit_solid_lines(img, start, end, vertical_crop, color, count):
    """Find near-continuous straight traces; exclude dashed timing lines."""
    top, bottom = vertical_crop
    cut = 8
    hit = color_pixels(img[top:bottom, start + cut : end - cut, :], color)
    y, x = np.where(hit)
    x = x + cut
    y = y + top
    span = end - start
    fitted = []
    while len(fitted) < count:
        # Estimate endpoints from pairs well away from both plot markers.
        a = np.where((x > 0.10 * span) & (x < 0.25 * span))[0][::2]
        b = np.where((x > 0.75 * span) & (x < 0.90 * span))[0][::2]
        require(len(a) and len(b), "No candidate segments")
        p0, p1 = np.meshgrid(a, b)
        slope = (y[p1] - y[p0]) / (x[p1] - x[p0])
        onset = y[p0] - slope * x[p0]
        finish = onset + slope * span
        pairs = np.stack([onset.flatten(), finish.flatten()], axis=1)
        choices, nums = np.unique(np.round(pairs), axis=0, return_counts=True)
        best = None
        # Robust fit for each top candidate. Count supported x columns once.
        for left, right in choices[nums.argsort()[-16:]]:
            for _ in range(3):
                use = np.abs(y - (left + (right - left) * x / span)) < 1.4
                if use.sum() < 4:
                    break
                m, left = np.polyfit(x[use], y[use], deg=1)
                right = left + m * span
            score = len(np.unique(x[use])) / (span - 2 * cut)
            if best is None or score > best[0]:
                best = (score, left, right, use)
        cov, left, right, inliers = best
        require(cov > 0.80, "Insufficient solid trace support")
        fitted.append((left, right, cov))
        y = y[~inliers]
        x = x[~inliers]
    return fitted


def trace_candidates(img, xx, crop, color, count):
    intervals = [
        fit_solid_lines(img, a, b, crop, color, count) for a, b in pairwise(xx)
    ]
    # Link only via a shared marker, not assumed vertical order of lines.
    paths = []
    joins = []
    for chain in product(*intervals):
        gaps = [abs(i[1] - j[0]) for i, j in pairwise(chain)]
        if max(gaps, default=0) > 1:
            continue
        y = [chain[0][0]]
        y.extend((i[1] + j[0]) / 2 for i, j in pairwise(chain))
        y.append(chain[-1][1])
        paths.append(np.array(y))
        joins.extend(gaps)
    require(len(paths) == count, "Ambiguous or missing trace linkage")
    return (
        paths,
        min(t[2] for interval in intervals for t in interval),
        max(joins, default=0),
    )


def bounds(paths, grid, error):
    # Pixel stress test, not clinical measurement variability. Allow +/-error
    # in both endpoint y and grid y, independently, and any matching colour.
    (top, hi), (bottom, lo) = grid
    scenarios = []
    for path in paths:
        for p, q in product((-error, error), repeat=2):
            change = (path[0] - path[-1] + 2 * p) * (hi - lo) / (bottom - top + 2 * q)
            scenarios.append(change)
    return min(scenarios), max(scenarios)


def analyze(path):
    source = Path(path)
    require(sha256(source.read_bytes()).hexdigest() == EXPECTED, "Unexpected input PDF")
    with pymupdf.open(source) as doc:
        images = doc[2].get_images()
        require(len(images) == 1, "Missing source image")
        pix = pymupdf.Pixmap(doc, images[0][0])
        require(
            (pix.height, pix.width, pix.n) == (886, 2023, 3), "Unexpected resolution"
        )
        img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(
            pix.height, pix.width, pix.n
        )

    candidates = []
    coverage = []
    discontinuity = []
    for xx, crop, grid, colors, n in PANELS:
        both = []
        for color in colors:
            paths, cov, gap = trace_candidates(img, xx, crop, color, n)
            both.append(paths)
            coverage.append(cov)
            discontinuity.append(gap)
        candidates.append((both, grid))
    results = {}
    for error in [0, 2, 4]:
        # Aggregate over all possible assignments within each legend colour.
        intervals = np.array(
            [
                [bounds(paths, grid, error) for paths in both]
                for both, grid in candidates
            ]
        )
        positive = intervals > 0
        results[str(error)] = {
            "higher_R": positive[:, 0, :].sum(axis=0).tolist(),
            "higher_L": positive[:, 1, :].sum(axis=0).tolist(),
            "higher_both": positive.all(axis=1).sum(axis=0).tolist(),
            "mean_R_kg_change": intervals[:, 0, :].mean(axis=0).tolist(),
            "mean_L_kg_change": intervals[:, 1, :].mean(axis=0).tolist(),
            "mean_bilateral_average_kg_change": intervals.mean(axis=(0, 1)).tolist(),
            "minimum_n_R_increases_all_intervals_at_least_three_visits": sum(
                len(both[0][0]) >= 3
                and all(np.all(np.diff(p) < -2 * error) for p in both[0])
                for both, _ in candidates
            ),
        }
    return {
        "source": "Thorarinsson et al. 2026, Fig. 1a–d; kg as plotted, first to last assessment",
        "n_panels": len(candidates),
        "n_same_color_as_elbow_flexion": sum(n > 1 for *_, n in PANELS),
        "n_solid_line_segments": sum(2 * n * (len(x) - 1) for x, *_, n in PANELS),
        "min_coverage": float(min(coverage)),
        "max_mismatch_at_join_px": float(max(discontinuity)),
        "by_pixel_perturbation": results,
    }
