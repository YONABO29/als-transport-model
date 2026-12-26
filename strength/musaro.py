"""Aggregate digitization of Musaro et al., Scientific Reports 2019, Fig. 3b.
These are normalized readings. No conversion of group means into kilograms.
"""

from itertools import product

import numpy as np
import pymupdf


def _runs(mask):
    return np.flatnonzero(np.diff(np.r_[False, mask, False])).reshape(-1, 2)


def _markers(ink, width=6, cut=105, offset=0):
    spans = _runs(ink[130:481, 925:930].mean(1) > cut)
    ticks = (spans.sum(axis=1) - 1) / 2 + 130
    if len(ticks) != 7 or np.ptp(np.diff(ticks)) > 2:
        raise ValueError("unexpected grid")
    vals = []
    for xx, top, bottom in [
        (1008, 270, 330),
        (1122, 243, 330),
        (1236, 186, 336),
        (1348, 346, 444),
    ]:
        x = xx + offset
        series = ink[top:bottom, x - width : x + width + 1].mean(axis=1)
        rows = [(u + v - 1) / 2 + top for u, v in _runs(series > cut) if v - u >= 6]
        if xx == 1008:
            rows = rows * 2
        if len(rows) != 2:
            raise ValueError("could not isolate markers")
        vals.append(rows)
    return 100 + (ticks[3] - np.array(vals).T) * 60 / (ticks[-1] - ticks[0])


def analyze(path):
    with pymupdf.open(path) as d:
        (row,) = d[4].get_images()
        pix = pymupdf.Pixmap(d, row[0])
        if (pix.width, pix.height, pix.n) != (1650, 1093, 1):
            raise ValueError("unexpected Fig 3 format")
        ink = 255 - np.frombuffer(pix.samples, np.uint8).reshape(1093, 1650)
    vals = _markers(ink)
    readings = np.array(
        [_markers(ink, *p) for p in product((5, 6), (92, 105, 122), (-1, 0, 1))]
    )
    return {
        "timepoints": ["T0", "T1", "T2", "T3"],
        "real_normalized": vals[0].tolist(),
        "sham_normalized": vals[1].tolist(),
        "difference_points": (vals[0] - vals[1]).tolist(),
        "max_absolute_shift_18_reads": float(np.max(abs(readings - vals))),
    }
