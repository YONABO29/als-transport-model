"""Re-read means in Cheesbrough et al. (2023), doi:10.1088/1758-5090/acf39e, Fig. 5.

Bar rows and SEM cap rows are manually located to the nearest one or two pixels.
Check them against embedded grayscale ink, calibrate each axis independently,
and report worst-case +/- 2 bar-row sensitivity. All outputs are group descriptions.
"""

from itertools import product

import numpy as np
import pymupdf

# Axis x, top and bottom search bounds, axis min and max, tick count,
# and hand-picked (x, upper cap row, bar top row, lower cap row) near each bar.
PANELS = {
    "5b_iii_peak_velocity_um_s": (
        798,
        570,
        800,
        0,
        150,
        4,
        [
            (832, 697, 705, 711),
            (883, 665, 673, 679),
            (934, 735, 743, 750),
            (985, 714, 718, 721),
        ],
    ),
    "5b_iv_estimated_peak_stress_kPa": (
        1118,
        570,
        803,
        0,
        10,
        6,
        [
            (1152, 687, 695, 703),
            (1203, 650, 658, 666),
            (1254, 730, 739, 747),
            (1305, 707, 711, 714),
        ],
    ),
    # Label in 5d(i) literally says "Axon surface" and cubic micrometres.
    # Keep native axis values without guessing a dimensionally corrected unit.
    "5d_i_axon_axis_units": (
        98,
        1560,
        1795,
        50_000_000,
        100_000_000,
        6,
        [
            (122, 1630, 1641, 1650),
            (156, 1664, 1675, 1686),
            (191, 1715, 1720, 1725),
            (226, 1667, 1680, 1692),
            (261, 1661, 1673, 1685),
            (295, 1648, 1656, 1662),
        ],
    ),
    "5d_ii_SV2_number": (
        437,
        1560,
        1795,
        150_000,
        300_000,
        4,
        [
            (460, 1686, 1700, 1712),
            (495, 1689, 1703, 1716),
            (530, 1757, 1762, 1766),
            (564, 1710, 1726, 1742),
            (599, 1692, 1704, 1715),
            (634, 1677, 1690, 1702),
        ],
    ),
    "5d_iii_NMJ_number": (
        774,
        1560,
        1795,
        0,
        3000,
        4,
        [
            (798, 1682, 1691, 1698),
            (832, 1674, 1684, 1692),
            (867, 1715, 1723, 1731),
            (901, 1712, 1724, 1735),
            (936, 1641, 1659, 1676),
            (971, 1619, 1636, 1653),
        ],
    ),
    "5d_iv_NMJ_volume_um3": (
        1114,
        1560,
        1795,
        150,
        350,
        5,
        [
            (1137, 1675, 1684, 1691),
            (1172, 1656, 1669, 1681),
            (1207, 1677, 1684, 1689),
            (1242, 1634, 1645, 1654),
            (1276, 1634, 1652, 1669),
            (1311, 1608, 1625, 1642),
        ],
    ),
}


def _ticks(g, x, top, bottom, n):
    ticks = g[top:bottom, x - 7 : x - 1].mean(1)
    spans = np.flatnonzero(np.diff(np.r_[False, ticks > 0.05, False])).reshape(-1, 2)
    ys = np.array(
        [np.average(np.arange(i, j), weights=ticks[i:j]) + top for i, j in spans]
    )
    if len(ys) != n or np.ptp(np.diff(ys)) > 1.0:
        raise ValueError("Unexpected axis ticks")
    return ys


def _line(g, x, y, r):
    """Grayscale line rows around a hand-picked top or error cap."""
    z = g[y - 1 : y + 2, x - r : x + r + 1].copy()
    z[:, r - 1 : r + 2] = 0  # exclude central SEM stroke
    ink = z.sum(1)
    if ink.max() < 0.9:
        raise ValueError(f"Insufficient line at {x},{y}")
    return y + np.average([-1, 0, 1], weights=ink)


def _contrast(v):
    wt, corr, mut, tx = v[0], v[1], v[2], v[-1]
    return {
        "treated_over_corrected": float(tx / corr),
        "treated_over_wildtype": float(tx / wt),
        "treated_minus_mutant_over_corrected_minus_mutant": float(
            (tx - mut) / (corr - mut)
        ),
        "treated_minus_mutant_over_wildtype_minus_mutant": float(
            (tx - mut) / (wt - mut)
        ),
    }


def _panel(g, axis, top, bottom, lo, hi, n, bars):
    reg = _ticks(g, axis, top, bottom, n)
    scale = float((hi - lo) / (reg[-1] - reg[0]))
    length = 15 if len(bars) == 4 else 10
    rows = []
    for x, u, y, lower in bars:
        b = _line(g, x, y, length)
        mid = (
            _line(g, x, u, length // 2 + 1) + _line(g, x, lower, length // 2 + 1)
        ) / 2.0
        if abs(b - mid) > 1.5:
            raise ValueError(f"Bar inconsistent with error caps at {x},{y}")
        rows.append(b)
    labels = ["wildtype", "corrected", "G298S"]
    if len(bars) == 6:
        labels += ["G298S_N_low", "G298S_N_mid"]
    labels += ["G298S_N_high"]
    vals = lo + (reg[-1] - np.array(rows)) * scale
    contrasts = _contrast(vals)
    keys = list(contrasts)
    # Do not use gap quotients when the untreated-control separation is
    # negligible (NMJ volume), or reduce unrelated SV2 / axon panels to this.
    if axis in (98, 437, 1114):
        keys = keys[:2]
    variants = (
        [
            _contrast(vals[[0, 1, 2, -1]] + scale * np.array(d))
            for d in product((-2, 2), repeat=4)
        ]
        if len(keys) > 2
        else []
    )
    return {
        "ticks_y_px": reg.tolist(),
        "units_per_px": scale,
        "bar_tops_y_px": rows,
        "approximate_means": dict(zip(labels, vals.tolist())),
        "N_high_contrast": {k: contrasts[k] for k in keys},
        "N_high_contrast_range_if_each_top_shifts_2_px": {
            k: [min(v[k] for v in variants), max(v[k] for v in variants)]
            for k in keys
            if variants
        },
    }


def analyze(path):
    with pymupdf.open(path) as doc:
        (row,) = doc[6].get_images()
        pix = pymupdf.Pixmap(doc, row[0])
        shape = pix.height, pix.width, pix.n
        if shape != (1869, 1351, 3):
            raise ValueError("Unexpected resolution or colour mode")
        rgb = np.frombuffer(pix.samples, np.uint8).reshape(shape)
        ink = (255 - rgb.max(-1)) * (np.ptp(rgb, axis=2) < 42) / 255.0
    return {
        "source": "Cheesbrough et al., Biofabrication 2023, Fig. 5b,d. Approximate digitizations.",
        "caution": (
            "One representative experiment. Different well counts by panel. "
            "N denotes necrostatin-1. Stress is calculated from velocity, not independent. "
            "No paired, clinical or pre-exposure rescue interpretation."
        ),
        "results": {name: _panel(ink, *args) for name, args in PANELS.items()},
    }
