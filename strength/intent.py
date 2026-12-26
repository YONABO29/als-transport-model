"""Offline audit of public ALS EMG labels and archived NumPy-readable weights.

Associated article: Nassour et al., DOI 10.1038/s42256-026-01263-3.
Source release: TUM-ICS, DOI 10.5281/zenodo.20037934, v1.0.0.
No archive code, object deserialization, model fitting or device interface.
The comparisons describe a signal from one participant. No action or intent
ground truth is inferred from unmarked time or the type of signal peak.
"""

import csv
import io
from zipfile import ZipFile

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from junction.sources import require

BASE = "TUM-ICS-EMG-soft-hand-exoskeleton-6410f34/"
WEIGHTS = BASE + "Scripts_Training_and_Analysis/trained_models/"
SOURCE = BASE + "EMG_data/"


def load_block(archive, k):
    signal = archive.read(SOURCE + f"signal_data/RMS_ALS_block{k}.csv")
    times, rms = np.loadtxt(io.BytesIO(signal), delimiter=",", skiprows=1).T
    raw = archive.read(SOURCE + f"label_data/peaks_ALS_block{k}.csv")
    labels = list(csv.DictReader(io.StringIO(raw.decode("utf8"))))
    at = np.array([int(a["peak_index"]) for a in labels])
    published = np.array([float(a["timestamp"]) for a in labels])
    amplitude = np.array([float(a["amplitude"]) for a in labels])
    require(
        np.all(np.diff(times) > 0) and np.all(np.diff(published) > 0),
        "Ambiguous time order",
    )
    # For each mark, consider all signal positions with that amplitude.
    offsets = set.intersection(
        *(set(j - np.flatnonzero(rms == y)) for j, y in zip(at, amplitude, strict=True))
    )
    require(len(offsets) == 1, "Peak index mapping is not unique")
    offset = int(offsets.pop())
    idx = at - offset
    require(np.all((idx > 0) & (idx < len(times) - 1)), "Peak outside signal")
    require(
        np.all((rms[idx - 1] <= amplitude) & (amplitude >= rms[idx + 1])),
        "Amplitude does not mark a local maximum",
    )
    mapped = times[idx]
    shift = published - mapped
    require(np.ptp(shift) < 1e-10, "Within-block clock offset varies")
    return times, rms, published, mapped, offset


def logits(archive, model, samples):
    """Read only fixed numeric stores in the specified source release."""
    error = model == "error_als"
    require(
        model in {"cnn_als", "cnn_healthy", "cnn_healthy_plus_sma", "error_als"},
        "Unknown release model",
    )
    require(
        samples.ndim == 2 and samples.shape[1] == (6 if error else 40),
        "Unexpected EMG window shape",
    )
    conv = (
        [(32, 3), (64, 3), (128, 3)]
        if error
        else [(32, 5), (64, 3), (128, 3), (256, 3)]
    )
    dense = [64, 32, 1] if error else [256, 128, 64, 1]
    with ZipFile(io.BytesIO(archive.read(WEIGHTS + model + ".pth"))) as raw:

        def array(i, *shape):
            b = raw.read(f"{model}/data/{i}")
            return np.frombuffer(b, dtype="<f4").reshape(shape)

        x = samples.astype(np.float32)[:, None, :]
        for j, (size, width) in enumerate(conv):
            start = 7 * j
            filt = array(start, size, x.shape[1], width)
            bias, gain, intercept, mean, var = [
                array(start + i, 1, size, 1) for i in range(1, 6)
            ]
            pad = width // 2
            views = sliding_window_view(
                np.pad(x, ((0, 0), (0, 0), (pad, pad))), width, axis=2
            )
            x = np.einsum("bctw,ncw->bnt", views, filt, optimize=True) + bias
            x = np.maximum((x - mean) * gain / np.sqrt(var + 1e-5) + intercept, 0)
            if not error and j < 3:
                x = x.reshape(len(samples), size, -1, 2).max(-1)
        x = x.mean(2)
        for j, n in enumerate(dense):
            w = 7 * len(conv) + 2 * j
            x = x @ array(w, n, x.shape[1]).T + array(w + 1, n)
            if n > 1:
                x = np.maximum(x, 0)
    require(np.all(np.isfinite(x)), "Nonfinite model output")
    return x.ravel()


def rescore(times, ends, initial, flag):
    """Aggregate labels around positive windows using classifier outputs.

    Return the published retrospective mask and two alternative masks.
    'available' is based only on last input time, ignoring compute and transfer.
    'own' requires a rest majority at the detection's own review.
    """
    excluded = np.zeros_like(initial)
    own = excluded.copy()
    available = excluded.copy()
    short = excluded.copy()
    for j in np.flatnonzero(initial):
        start = ends[j] + 0.2
        l = int(np.argmin(np.abs(times - start)))
        r = int(np.argmin(np.abs(times - (ends[j] + 0.5))))
        if r - l < 10:
            short[j] = True
            continue
        # 6-sample windows wholly inside [l,r), where r itself is excluded.
        votes = flag[l : r - 5]
        if 2 * int(votes.sum()) < len(votes):
            own[j] = True
            scope = initial & (ends >= start - 0.5) & (ends <= start)
            excluded |= scope
            available |= scope & (times[r - 1] <= ends + 0.5)
    require(np.all(~own | excluded), "Review mask omits its own detection")
    return {
        "released": initial & ~excluded,
        "own": initial & ~own,
        "available": initial & ~available,
    }, {
        "removed": int(excluded.sum()),
        "own_rest": int(own.sum()),
        "other_short": int((excluded & short).sum()),
        "other_activity": int((excluded & ~own & ~short).sum()),
    }


def starts(v):
    return v & ~np.r_[False, v[:-1]]


def longest_true(v):
    if not len(v):
        return 0
    borders = np.r_[-1, np.flatnonzero(~v), len(v)]
    return int(np.diff(borders).max() - 1)


def tally(ends, peaks, pred, before=0.5, after=0.8):
    """A hit concerns a marked interval. An outside positive concerns one window.

    Consecutive windows refer to successive sample indices within a block.
    Marked intervals are closed. Internal gaps exclude both endpoints and the
    time before the first or after the last marked interval.
    """
    require(len(ends) == len(pred) and pred.dtype == np.bool_, "Invalid window flags")
    require(np.all(np.diff(peaks) > before + after), "Overlapping labels")
    delta = ends[:, None] - peaks[None, :]
    masks = (ends[:, None] >= peaks - before) & (ends[:, None] <= peaks + after)
    hit = masks & pred[:, None]
    covered = hit.any(0)
    gaps = (ends[:, None] > peaks[:-1] + after) & (ends[:, None] < peaks[1:] - before)
    require(gaps.any(axis=0).all(), "An unobserved gap cannot be called quiet")
    outside = ~masks.any(1)
    gapmask = gaps.any(1)
    require(np.all(~gapmask | outside), "Internal gap must be outside the marks")
    first = np.where(hit, delta, np.inf).min(0) * 1000
    burst = starts(pred)
    max_len = np.array([longest_true(pred[m]) for m in gaps.T])
    pair = covered[:-1] & covered[1:]
    counts = {
        "windows": len(ends),
        "marks": len(peaks),
        "marks_hit": covered.sum(),
        "marks_first_before_peak": (first < 0).sum(),
        "marks_with_new_run": (burst[:, None] & masks).any(0).sum(),
        "marks_with_multiple_new_runs": ((burst[:, None] & masks).sum(0) > 1).sum(),
        "outside": outside.sum(),
        "positive_outside": (outside & pred).sum(),
        "runs_clipped_outside": starts(outside & pred).sum(),
        "runs_start_outside": (burst & outside).sum(),
        "gap_windows": gapmask.sum(),
        "gap_windows_positive": (gapmask & pred).sum(),
        "runs_clipped_in_gaps": starts(gapmask & pred).sum(),
        "runs_start_in_gaps": (gapmask & burst).sum(),
        "gaps": len(max_len),
        "gaps_with_positive": (max_len > 0).sum(),
        "adjacent_pair_both_hit": pair.sum(),
    }
    for k in [1, 2, 3, 5]:
        counts[f"both_hit_gap_no_run_at_least_{k}"] = (pair & (max_len < k)).sum()
    return {k: int(v) for k, v in counts.items()}, first


def pooled(rows):
    def add(record):
        return {key: int(sum(v[key] for v in record)) for key in record[0]}

    out = add([r[0] for r in rows])
    ms = np.concatenate([r[1] for r in rows])
    valid = ms[np.isfinite(ms)]
    out.update(
        first_minus_mark_ms_mean=round(float(valid.mean()), 4),
        first_minus_mark_ms_median=round(float(np.median(valid)), 4),
        negative_outside_pct=round(
            100 * (1 - out["positive_outside"] / out["outside"]), 5
        ),
    )
    return out, ms


def reduced(tallies):
    z = pooled(tallies)[0]
    return {
        k: z[k]
        for k in [
            "marks_hit",
            "first_minus_mark_ms_mean",
            "outside",
            "positive_outside",
            "gaps_with_positive",
            "both_hit_gap_no_run_at_least_1",
        ]
    }


def analyze(path):
    with ZipFile(path) as archive:
        offsets = []
        blocks = []
        review = []
        spans = []
        for k in range(1, 5):
            times, rms, peaks, mapped, offset = load_block(archive, k)
            offsets.append(
                {
                    "block": k,
                    "marks": len(peaks),
                    "index_offset": offset,
                    "label_minus_signal_ms": round(
                        float(1000 * (peaks[0] - mapped[0])), 4
                    ),
                }
            )
            if k < 3:
                continue
            windows = sliding_window_view(rms, 40)
            ends = times[39:]
            spans.extend((ends - times[:-39]) * 1e3)
            ref = windows[:, :-5]
            initial = windows[:, -5:].mean(1) > ref.mean(1) + 2 * ref.std(1)
            flags = logits(archive, "error_als", sliding_window_view(rms, 6)) > 0
            variants, removed = rescore(times, ends, initial, flags)
            review.append(removed)
            predictions = {"adaptive": initial, **variants}
            for name in ("cnn_als", "cnn_healthy", "cnn_healthy_plus_sma"):
                predictions[name] = logits(archive, name, windows) > 0
            blocks.append((ends, peaks, mapped, predictions))

    primary = {}
    aligned = {}
    first = {}
    for name in blocks[0][3]:
        primary[name], first[name] = pooled(
            [tally(t, p, y[name]) for t, p, _, y in blocks]
        )
        aligned[name] = reduced([tally(t, m, y[name]) for t, _, m, y in blocks])
    ac = first["adaptive"]
    cc = first["cnn_als"]
    common = np.isfinite(ac) & np.isfinite(cc)
    diff = cc[common] - ac[common]
    paired = {
        "n": len(diff),
        "adaptive_earlier": int((diff > 0).sum()),
        "cnn_earlier": int((diff < 0).sum()),
        "cnn_minus_adaptive_ms_mean": round(float(np.mean(diff)), 4),
        "cnn_minus_adaptive_ms_median": round(float(np.median(diff)), 4),
    }
    a = primary["adaptive"]
    b = primary["released"]
    discarded = {key: sum(z[key] for z in review) for key in review[0]}
    discarded["removed_outside"] = a["positive_outside"] - b["positive_outside"]
    discarded["outside_in_released_denominator"] = (
        a["outside"] - discarded["removed_outside"]
    )
    discarded["negative_outside_released_pct"] = round(
        100
        * (a["outside"] - a["positive_outside"])
        / discarded["outside_in_released_denominator"],
        5,
    )
    shifts = []
    for i in [-1, 0, 1]:
        for j in [-1, 0, 1]:
            s = reduced(
                [
                    tally(t, p, y["released"], 0.5 + i / 34.81, 0.8 + j / 34.81)
                    for t, p, _, y in blocks
                ]
            )
            shifts.append({"before_nominal_steps": i, "after_nominal_steps": j, **s})
    return {
        "source": "10.5281/zenodo.20037934",
        "participants": 1,
        "held_out_blocks": [3, 4],
        "index_and_time_crosscheck": offsets,
        "actual_40_sample_span_ms_min_median_max": [
            round(float(x), 3) for x in np.percentile(spans, [0, 50, 100])
        ],
        "label_clock": primary,
        "amplitude_matched_clock": aligned,
        "paired_first_positives": paired,
        "released_review": discarded,
        "released_boundary_sensitivity": shifts,
    }
