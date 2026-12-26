"""Aggregate raster checks of Morioka et al. doi:10.3389/fneur.2026.1823485.

Run: python -m strength --task morioka --download
No network operations or raw traces in input or output other than the public
article PDF. Only temporary arrays within each panel contain line estimates.
The panels are never joined. Thresholds are sensitivity choices, not an
empirical confidence level or a clinically meaningful change.
"""

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pymupdf
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.signal import find_peaks
from scipy.spatial.distance import cdist
from scipy.stats import t, ttest_rel

SOURCE = "https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2026.1823485/pdf"
SHA = "6862125404318b9cb84a55fc0f535989aee1611bcec1454e792a0e638ea07d3a"
N = 30


@dataclass(frozen=True)
class Chart:
    key: str
    page: int
    image_size: tuple[int, int]
    x0: int
    x1: int
    top: int
    bottom: int
    scale: int
    width: float
    grid_strip: tuple[int, int]
    source_mean: tuple[float, float]
    source_sd: tuple[float, float]
    source_p: str


DIST = Chart(
    "fig2_distance_m",
    4,
    (1134, 1049),
    354,
    865,
    99,
    986,
    200,
    9,
    (130, 310),
    (92.27, 104.16),
    (40.46, 41.73),
    "<0.001",
)
SPEED = Chart(
    "fig3_left_speed_m_per_s",
    5,
    (2097, 788),
    218,
    548,
    58,
    749,
    2,
    5,
    (76, 183),
    (0.93, 0.95),
    (0.40, 0.38),
    "0.407",
)


def read_chart(doc, c):
    pg = doc[c.page - 1]
    hits = [i[0] for i in pg.get_images() if i[2:4] == c.image_size]
    if len(hits) != 1:
        raise ValueError("The expected image was not unique")
    pix = pymupdf.Pixmap(doc, hits[0])
    if pix.n != 3:
        raise ValueError("Expected RGB")
    # Only x positions in the speed panel of Figure 3 are used.
    im = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, 3)
    return im[:, : c.x1 + 10].astype(np.float32)


def grid(im, c):
    """Fit the eleven horizontal gridlines away from any patient traces."""
    lo, hi = c.grid_strip
    s = 255.0 - im[:, lo:hi].mean(axis=(1, 2))
    peaks = (
        find_peaks(s[c.top - 6 : c.bottom + 7], distance=50, height=8)[0] + c.top - 6
    )
    if len(peaks) != 11:
        raise ValueError("Expected eleven gridlines")
    y = [np.average(np.arange(k - 3, k + 4), weights=s[k - 3 : k + 4]) for k in peaks]
    span, top = np.polyfit(np.linspace(0, 1, 11), y, 1)
    if np.max(np.abs(y - (top + span * np.linspace(0, 1, 11)))) > 1.0:
        raise ValueError("Gridlines are not equally spaced")
    return float(top), float(span)


def evidence(im, w):
    """Score a coloured or grey stroke from both vertical edge contrasts."""
    m = gaussian_filter(im, (0.52, 0, 0))

    def shift(off):
        yy = np.clip(np.arange(len(m)) + off, 0, len(m) - 1)
        base = np.floor(yy).astype(int)
        mix = (yy - base)[:, None, None]
        return (1 - mix) * m[base] + mix * m[np.minimum(base + 1, len(m) - 1)]

    def edge(off):
        v = np.linalg.norm(shift(off - 1.25) - shift(off + 1.25), axis=2)
        return np.clip((v - 10) / 99, 0, 1)

    body = np.clip((np.linalg.norm(m - 255.0, axis=2) - 34) / 62, 0, 1)
    return (body * np.sqrt(edge(w / 2) * edge(-w / 2))).astype(np.float32)


def pool(s, c, stride):
    """Search all integer changes that fit the axis. No fitted targets used."""
    xx = np.arange(c.x0 + 5, c.x1 - 4, stride)
    u = (xx - c.x0) / (c.x1 - c.x0)
    yy = np.arange(c.top, c.bottom + 1, dtype=np.int32)
    L = len(yy)
    scores = np.zeros((2 * L - 1, L), dtype=np.float32)
    for delta in range(-L + 1, L):
        start, end = max(-delta, 0), min(L, L - delta)
        sy = yy[start:end, None] + np.rint(delta * u).astype(np.int32)
        scores[delta + L - 1, start:end] = s[sy, xx].mean(axis=1)
    scores = gaussian_filter(scores, (0.35, 0.35))
    a, b = np.where((scores == maximum_filter(scores, (3, 3))) & (scores >= 0.13))
    delta = a - (L - 1)
    valid = (b + delta >= 0) & (b + delta < L)
    lines = np.column_stack((yy[b[valid]], yy[(b + delta)[valid]]))
    pos = np.rint(lines @ np.array([1 - u, u])).astype(np.int32)
    return lines, pos, xx, u


def refine(line, s, c):
    """Local endpoint search using all central pixel columns."""
    xx = np.arange(c.x0 + 5, c.x1 - 4)
    u = (xx - c.x0) / (c.x1 - c.x0)
    a = np.arange(-1.0, 1.01, 0.25)
    candidates = line + np.array(np.meshgrid(a, a)).reshape(2, -1).T
    yy = candidates @ np.array([1 - u, u])
    val = map_coordinates(s, [yy, np.broadcast_to(xx, yy.shape)], order=1)
    return candidates[np.argmax(val.mean(axis=1))]


def detect(s, c, cand, radius):
    """Greedily discount pixels explained by a previously selected trace."""
    lines, pos, xx, u = cand
    keep = s[:, xx].copy()
    fitted = []
    for _ in range(N):
        score = keep[pos, np.arange(len(xx))].mean(axis=1)
        k = np.argmax(score)
        if score[k] < 0.07:
            break
        line = refine(lines[k], s, c)
        fit = line @ np.array([1 - u, u])
        keep[np.abs(np.arange(len(s))[:, None] - fit) <= c.width * radius] = 0.0
        fitted.append((*line, float(score[k])))
    z = np.asarray(fitted)
    if len(z) < 2:
        raise ValueError("Insufficient raster evidence")
    return z


def separated(z, s, c):
    """Demand distinct contrast over multiple, separated parts of a line."""
    xx = np.arange(c.x0 + 5, c.x1 - 4)
    u = (xx - c.x0) / (c.x1 - c.x0)
    yy = z[:, :2] @ np.array([1 - u, u])
    diff = np.abs(yy[None, :, :] - yy[:, None, :])
    diff[np.arange(len(z)), np.arange(len(z))] = np.inf
    separate = diff.min(axis=1) > c.width * 0.55
    support = map_coordinates(s, [yy, np.broadcast_to(xx, yy.shape)], order=1)
    ok = separate & (support > 0.25)
    span = np.array([np.ptp(u[row]) if np.any(row) else 0.0 for row in ok])
    return (ok.mean(axis=1) >= 0.15) & (span >= 1 / 3) & (z[:, 2] >= 0.15)


def consistent(sets, reference=0):
    """Match detections of the SAME panel only. Require isolated agreement."""
    base = sets[reference]
    ok = np.ones(len(base), dtype=bool)
    slopes = []
    for z in sets:
        matches = cdist(base[:, :2], z[:, :2], metric="chebyshev") <= 2.0
        ind = np.argmax(matches, axis=1)
        ok &= (matches.sum(axis=1) == 1) & (matches.sum(axis=0)[ind] == 1)
        slopes.append(z[ind, 0] - z[ind, 1])
    return ok, np.array(slopes)


def count_signs(ok, slopes, margin):
    ups = int(np.count_nonzero(ok & (slopes.min(axis=0) > 2 * margin)))
    downs = int(np.count_nonzero(ok & (slopes.max(axis=0) < -2 * margin)))
    if ups + downs > N:
        raise ValueError("Inconsistent sign counts")
    return {
        "up_min": ups,
        "up_max": N - downs,
        "down_min": downs,
        "unresolved": N - ups - downs,
    }


def aggregate(z, c, top, span):
    if len(z) != N:
        return None
    v = c.scale * (1.0 - (z[:, :2] - top) / span)
    return {
        "mean": np.round(v.mean(axis=0), 5).tolist(),
        "sd": np.round(v.std(axis=0, ddof=1), 5).tolist(),
        "paired_p_for_readback_only": round(float(ttest_rel(*v.T).pvalue), 8),
    }


def analyse(doc, c):
    im = read_chart(doc, c)
    top, span = grid(im, c)
    s = evidence(im, c.width)
    sets, checks = [], []
    for stride in (3, 4):
        cand = pool(s, c, stride)
        for mask in (0.50, 0.65, 0.80):
            z = detect(s, c, cand, mask)
            sets.append(z)
            checks.append(
                {
                    "stride": stride,
                    "mask_width": mask,
                    "found": len(z),
                    "nominal_up_candidates": int(np.sum(z[:, 0] > z[:, 1])),
                    "nominal_down_candidates": int(np.sum(z[:, 0] < z[:, 1])),
                }
            )
    base = sets[0]
    common, slopes = consistent(sets)
    exposed = separated(base, s, c)
    keep = common & exposed
    bounds = {
        label: count_signs(keep, slopes, margin)
        for label, margin in [
            ("centre", 0.0),
            ("one_px", 1.0),
            ("two_px", 2.0),
            ("half_stroke_rounded_up", np.ceil(c.width / 2)),
        ]
    }
    return {
        "table_2": {"mean": c.source_mean, "sd": c.source_sd, "p": c.source_p},
        "fitted_grid_top_and_span_px": [round(top, 3), round(span, 3)],
        "stroke_width_px": c.width,
        "candidate_checks": checks,
        "nominal_first_pass_all_candidates": aggregate(base, c, top, span),
        "stable_within_two_px": int(np.sum(common)),
        "stable_and_exposed": int(np.sum(keep)),
        "counts": bounds,
    }


def overlap(a, b, n=N):
    la, ua = a["up_min"], a["up_max"]
    lb, ub = b["up_min"], b["up_max"]
    return {
        "both_up": [max(0, la + lb - n), min(ua, ub)],
        "distance_only_up": [max(0, la - ub), min(ua, n - lb)],
        "speed_only_up": [max(0, lb - ua), min(ub, n - la)],
    }


def analyze(pdf):
    data = Path(pdf).read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Different PDF. Recheck figure framing before use.")
    with pymupdf.open(stream=data, filetype="pdf") as doc:
        d = analyse(doc, DIST)
        v = analyse(doc, SPEED)
    both = {k: overlap(d["counts"][k], v["counts"][k]) for k in d["counts"]}

    # Allow a count of false retained strokes in each panel.
    def loosen(a, bad):
        return {
            "up_min": max(0, a["up_min"] - bad),
            "up_max": min(N, a["up_max"] + bad),
        }

    loose = {
        str(k): overlap(
            *(loosen(f["counts"]["half_stroke_rounded_up"], k) for f in [d, v])
        )
        for k in range(4)
    }
    boundary = float(t.isf(0.001 / 2, N - 1))
    bound = N * boundary**2 / (N - 1 + boundary**2)
    slow = np.asarray(DIST.source_mean) / 120
    gap = float(np.diff(slow)[0] - np.diff(SPEED.source_mean)[0])
    slack = 0.01 / 120 + 0.01
    return {
        "printed_means_in_common_units": {
            "two_min_speed_m_per_s": np.round(slow, 7).tolist(),
            "speed_change_gap_m_per_s": round(gap, 7),
            "gap_allowing_printed_rounding": [
                round(gap - slack, 7),
                round(gap + slack, 7),
            ],
        },
        "paired_test_minimum_up_if_two_sided": {
            "n": N,
            "t_above": round(boundary, 5),
            "number_positive_above": round(bound, 5),
            "at_least": int(np.floor(bound)) + 1,
        },
        "half_stroke_false_lines_per_chart": loose,
        "source": SOURCE,
        "source_sha256": SHA,
        "n": N,
        "caution": "Raster sensitivity conditional on distinct retained strokes, the same 30 people and stated endpoint errors. No cross-panel matching, treatment effect estimate or clinical cut-off.",
        "fig2_distance_m": d,
        "fig3_left_speed_m_per_s": v,
        "overlap_counts_if_same_cohort": both,
    }
