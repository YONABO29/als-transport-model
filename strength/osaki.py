"""Re-read the plotted human ALS motor-unit force and response summaries.

Osaki et al., Sci Adv 2018, doi:10.1126/sciadv.aat5847, Fig. 5K and Fig. 6.
Uses the original embedded raster of each figure. Does not infer individual
replicates, paired trajectories, clinical effects, or combination synergy.
"""

from itertools import product

import numpy as np
import pymupdf

ORDER = ("ESC_control", "ALS", "ALS_rapamycin", "ALS_rapamycin_bosutinib")


def _spans(mask):
    """Half-open spans of marked pixels."""
    return np.flatnonzero(np.diff(np.r_[False, mask, False])).reshape(-1, 2)


def _image(pdf, page, height):
    (row,) = pdf[page - 1].get_images()
    pix = pymupdf.Pixmap(pdf, row[0])
    if (pix.height, pix.width, pix.n) != (height, 2169, 3):
        raise ValueError("Unexpected resolution or colour mode")
    return (
        np.frombuffer(pix.samples, np.uint8)
        .reshape(pix.height, pix.width, pix.n)
        .copy()
    )


def _ticks(im, left, right, t, b):
    mask = im[t:b, left:right].max(-1) < 100
    spans = _spans(mask.mean(axis=1) > 0.5)
    if len(spans) != 7:
        raise ValueError("Expected seven y-axis labels")
    ys = (spans.sum(1) - 1) / 2 + t
    if np.ptp(np.diff(ys)) > 2:
        raise ValueError("Irregular axis")
    return float(ys[-1]), float(ys[0])


def _bar(im, x, zero, top, factor, delta, width):
    """At the bar centreline ignore the error bar. Find a broad fill plateau."""
    fill = im[int(zero) - 20, x - 9].astype(int)
    strip = im[int(top) : int(zero), x - width : x + width + 1].astype(int)
    match = np.abs(strip - fill).max(-1) <= delta
    # Leave out the central error-line and its horizontal end caps.
    match = match[:, np.abs(np.arange(-width, width + 1)) >= 9]
    spans = [(s, e) for s, e in _spans(match.mean(1) > 0.60) if e - s >= 12]
    if not spans or spans[-1][1] < len(strip) - 4:
        raise ValueError("Bar baseline")
    edge = int(top) + spans[0][0] - 0.5
    return float((zero - edge) * factor / (zero - top))


def _bars(im, xs, ticks, factor):
    zero, top = _ticks(im, *ticks)

    def bars(delta, width):
        return np.array([_bar(im, x, zero, top, factor, delta, width) for x in xs])

    vals = bars(30, 15)
    deviations = [
        np.abs(bars(d, w) - vals).max() for d in (9, 20, 30, 40) for w in (13, 15, 17)
    ]
    return vals, {
        "zero_y": zero,
        "top_y": top,
        "pixel_unit": factor / (zero - top),
        "max_abs_shift_12_reads": float(max(deviations)),
    }


def _trace(im, y0, y1, xbar, start, end, threshold=128):
    """Read tallest dark excursion on a regular grid from first to last peak.

    Treat the grid as 31 *plotted cycles*. Do not equate graphic blue dashes
    with stimulus counts, or the authors' aggregate denominator of 180.
    """
    m = im[y0:y1, 300:1170].max(-1) < threshold
    tops = m.argmax(0) + y0
    tops[~m.any(0)] = y1
    bottoms = y1 - 1 - m[::-1].argmax(0)
    near = m.any(0) & ((bottoms - tops) < 26)
    baseline = float(np.median((tops[near] + bottoms[near]) / 2))
    scale_edges = _spans(im[y0:y1, xbar].max(-1) < threshold)
    length = int(max(e - s for s, e in scale_edges))
    if not 70 <= length <= 77:
        raise ValueError("Scale bar not found")
    # Separate check on author-annotated failures using red arrows.
    colour = im[max(0, y0 - 80) : y1, 300:1170].astype(int)
    red = ((colour[:, :, 0] - colour[:, :, 1]) > 80).any(0)
    arrows = np.array([(x + y - 1) / 2 + 300 for x, y in _spans(red) if y - x > 10])
    centers = np.linspace(start, end, 31)
    idx = sorted(int(np.abs(centers - v).argmin()) for v in arrows)
    # Compare with peaks located without assuming regular spacing.
    peaks = _spans((baseline - tops) > 45)
    if len(peaks) + len(arrows) != len(centers):
        raise ValueError("Cycle count")
    return tops, baseline, length, centers, idx


def _cycles(im, coords):
    def run(thr, offset, radius, shift, length_shift, cut):
        tops, b, scale, centers, idx = cache[thr]
        c = np.rint(centers).astype(int) - 300 + offset
        y = np.array([tops[k - radius : k + radius + 1].min() for k in c])
        values = 0.5 * (b + shift - y) / (scale + length_shift)
        flags = values > cut
        if np.flatnonzero(~flags).tolist() != idx:
            raise ValueError("Mismatch with red markers")
        return values, flags

    cache = {t: _trace(im, *coords, t) for t in (105, 128, 155)}
    v, flag = run(128, 0, 9, 0, 0, 0.30)
    z = np.where(flag, v, 0.0)
    examples = []
    for args in product(cache, (-2, 0, 2), (8, 11), (-3, 3), (-1, 1)):
        sensitivity_v, sensitivity_flag = run(*args, 0.30)
        examples.append(float(np.where(sensitivity_flag, sensitivity_v, 0.0).mean()))
    return {
        "plotted_cycles": len(v),
        "plotted_large_peaks": int(flag.sum()),
        "arrows_1based": [i + 1 for i in cache[128][-1]],
        "mean_peak_large_only_uN": float(v[flag].mean()),
        "mean_peak_zero_at_arrows_uN": float(z.mean()),
        "mean_peak_including_small_excursions_uN": float(v.mean()),
        "zero_at_arrows_range_72_reads_uN": [min(examples), max(examples)],
        "small_max_uN": float(v[~flag].max()),
        "large_min_uN": float(v[flag].min()),
        "scale_bar_0_5_uN_px": cache[128][2],
    }


def analyze(path):
    with pymupdf.open(path) as pdf:
        a, b = _image(pdf, 7, 1932), _image(pdf, 8, 1949)
    y, cal = _bars(
        a,
        [1478, 1518, 1558, 1598, 1699, 1739, 1779, 1819],
        (1418, 1424, 800, 1245),
        3.0,
    )
    p, pc = _bars(b, [1503, 1658, 1812, 1967], (1417, 1423, 95, 540), 120.0)
    groups = {}
    for j, label in enumerate(ORDER):
        pre, late = y[j], y[j + 4]
        shift = late - pre
        groups[label] = {
            "day7_uN": float(pre),
            "day14_uN": float(late),
            "day14_minus_day7_uN": float(shift),
            "day14_gap_to_control_uN": float(y[4] - late),
            "day7_gap_to_control_uN": float(y[0] - pre),
            "gap_increase_uN": float(y[4] - y[0] - shift),
            "day14_vs_untreated_uN": float(late - y[5]),
            "change_vs_untreated_uN": float(shift - y[5] + y[1]),
        }
    coords = [
        (101, 212, 236, 328, 1147),
        (294, 511, 227, 330, 1151),
        (599, 841, 224, 333, 1157),
    ]
    return {
        "source": "Osaki et al. 2018 Figs. 5K and 6A-D. Approximate digitizations.",
        "force_5K": groups,
        "calibration_5K": cal,
        "success_pct_6D": dict(zip(ORDER, p.tolist())),
        "calibration_6D": pc,
        "printed_fractions_6ABC_over_180": dict(zip(ORDER[1:], [129, 162, 177])),
        "text_misses_pct": dict(zip(ORDER[1:], [32.3, 16.1, 9.6])),
        "example_traces_6ABC": {
            key: _cycles(b, c) for key, c in zip(ORDER[1:], coords)
        },
    }
