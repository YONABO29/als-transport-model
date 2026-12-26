"""Digitize aggregate horizontal bars and X marks in a public SUMS lab chart.
No extraction of participant-specific data or outliers. The chart does not
define the X marks in a legend. Distinguish visible positions from inferred
statistic names. Do not compute paired sample tests from these summaries.
"""

import numpy as np
import pymupdf

# Axis grid strip (x start/stop), search top, axis maximum, and the two box x centers.
PANELS = {
    "STEF_training_hand": (118, 151, 300, 100, (202, 269)),
    "STEF_comparison_hand": (445, 490, 300, 100, (539, 610)),
    "grip_kg_training_hand": (787, 833, 268, 50, (875, 945)),
    "grip_kg_comparison_hand": (1110, 1150, 265, 50, (1200, 1272)),
}


def _panel(g, left, right, y0, axis_max, centers):
    ticks = np.flatnonzero(g[y0:919, left:right].mean(1) > 20) + y0
    if len(ticks) != 11 or np.ptp(np.diff(ticks)) > 1:
        raise ValueError("axis calibration changed")
    top, zero = int(ticks[0]), int(ticks[-1])
    step = axis_max / (zero - top)
    result = {"grid_y_px": ticks.tolist(), "value_per_pixel": step}
    bars = []
    crosses = []
    for x in centers:
        rows = (
            np.flatnonzero(g[top + 2 : zero, x - 23 : x + 24].mean(1) > 210) + top + 2
        )
        if len(rows) != 3:
            raise ValueError("box not found")
        low, mid, high = map(int, rows)
        t = g[low + 2 : high - 1, x - 11 : x + 12]
        markers = np.where(t.min(1)[:, None] < 160, t, 0)
        positions = []
        for cutoff in (118, 150, 180, 220):
            y = np.where(markers > cutoff)[0]
            if not 8 <= np.ptp(y) <= 15:
                raise ValueError("expected a single cross in the box")
            positions.append((int(y.max()) + int(y.min())) / 2 + low + 2)
        if np.ptp(positions) > 1:
            raise ValueError("uncertain cross")
        bars.append(mid)
        crosses.append(positions[1])
    for key, yy in (("inner_bar", bars), ("cross", crosses)):
        a, b = [(zero - y) * step for y in yy]
        result[key] = {
            "rows": yy,
            "before": a,
            "after": b,
            "change": b - a,
            "change_if_each_row_shifts_1_px": [b - a - 2 * step, b - a + 2 * step],
        }
    return result


def analyze(path):
    p = pymupdf.Pixmap(str(path))
    if (p.height, p.width, p.n, p.alpha) != (996, 2016, 4, 1):
        raise ValueError("unexpected raster")
    rgb = np.frombuffer(p.samples, np.uint8).reshape(996, 2016, 4).astype(float)
    # MuPDF premultiplies alpha. Measure black ink after compositing onto white.
    ink = rgb[:, :, 3] - rgb[:, :, 0]
    return {name: _panel(ink, *coords) for name, coords in PANELS.items()}
