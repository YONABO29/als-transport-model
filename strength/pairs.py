"""Cross-compare late and early repeated evoked contractions within a file.

No minimum task force or maximum time is stipulated. A smaller fall time
means the trace went below the selected force level sooner. Distinct pairs
reuse the same cycles and the analysis settings also reuse the same data.
"""

from collections import defaultdict

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from junction.sources import require


def compare(held, delay):
    """All cross-pairs between equal-sized sets. Preserve unresolved crossings."""
    h = np.asarray(held, dtype=float)
    t = np.asarray(delay, dtype=float)
    require(
        h.ndim == t.ndim == 1 and len(t) == len(h) and len(t) > 0 and len(t) % 2 == 0,
        "Need two equally sized sets",
    )
    require(np.isfinite(h).all(), "Unobserved holds are not comparable")
    n = len(t) // 2
    dh = h[n:, None] - h[:n]
    dt = t[n:, None] - t[:n]
    observed = np.isfinite(dt)
    more = dh > 0
    slow = observed & (dt > 1e-6)
    fast = observed & (dt < -1e-6)
    rv = {
        "total": n * n,
        "hold_higher": more.sum(),
        "hold_lower": (dh < 0).sum(),
        "fall_later": slow.sum(),
        "fall_earlier": fast.sum(),
        "fall_tied": (observed & ~slow & ~fast).sum(),
        "fall_unknown": (~observed).sum(),
        "higher_and_later": (more & slow).sum(),
        "higher_and_earlier": (more & fast).sum(),
        "lower_and_later": ((dh < 0) & slow).sum(),
        "lower_and_earlier": ((dh < 0) & fast).sum(),
    }
    return {k: int(v) for k, v in rv.items()}


def primary(z, extreme):
    i = np.r_[0:10, 170:180]
    fixed = [t[2] for k in ("first10", "last10") for t in extreme[k]]
    return {
        "rel_10": compare(z["hold"][i], z["low_ms"][i]),
        "rel_50": compare(z["hold"][i], z["half_ms"][i]),
        "fixed_10": compare(z["hold"][i], fixed),
    }


def delays(trace, bins_ms, off, levels):
    out = []
    for x, end, cut in zip(trace, off, levels, strict=True):
        start = max(int(np.ceil(end / bins_ms)), int(np.argmax(x[: 600 // bins_ms])))
        q = sliding_window_view(x < cut, 40 // bins_ms)[start:].all(1)
        v = np.flatnonzero(q)
        out.append((v[0] + start) * bins_ms - end if len(v) else np.nan)
    return out


def envelope(summaries):
    def span(k):
        v = [s[k] for s in summaries]
        return [min(v), max(v)]

    return {
        "settings": len(summaries),
        **{k: span(k) for k in summaries[0] if k != "total"},
    }


def robustness(raw, signal, starts, off):
    """Repeat on cycles 2–11 vs 171–180. Cycle 1 has too little prehistory."""
    i = np.r_[1:11, 170:180]
    x = raw[i]
    t = starts[i]
    ends = off[i]
    require(t[0] >= 2800 and x.shape == (20, 18800), "Need prehistory at 20 kHz")
    bases = [
        np.median(x[:, :80], axis=1),
        np.median(x[:, :120], axis=1),
        np.array([np.median(signal[j - 1600 : j - 100]) for j in t]),
        np.array([np.median(signal[j - 2800 : j - 400]) for j in t]),
    ]
    results = defaultdict(list)
    for bins_ms in (1, 2, 5):
        binned = x.reshape(20, -1, bins_ms * 20).mean(2)
        early = binned[:, : 600 // bins_ms]
        base_holds = [
            sliding_window_view(early, length // bins_ms, axis=1).min(2).max(1)
            for length in (60, 100, 160)
        ]
        for base in bases:
            trace = binned - base[:, None]
            peak = early.max(1) - base
            require(np.all(peak > 0), "Check peak before assessing fall")
            for pct in (10, 20, 50):
                for kind in ("relative", "fixed"):
                    ref = (
                        peak
                        if kind == "relative"
                        else np.full(20, np.median(peak[:10]))
                    )
                    fall = delays(trace, bins_ms, ends, (pct / 100) * ref)
                    for h in base_holds:
                        results[f"{kind}_{pct}"].append(compare(h - base, fall))
    return {k: envelope(v) for k, v in results.items()}


def location_sensitivity(z):
    """Move the early comparison block, holding the end fixed. No overlapping endpoints."""

    def sub(idx):
        return compare(z["hold"][idx], z["low_ms"][idx])

    def boundary(n):
        c = sub(np.r_[0:n, 180 - n : 180])
        return {k: c[k] for k in ("higher_and_later", "total", "fall_unknown")}

    v = []
    unknown = []
    for start in range(0, 170, 10):
        c = sub(np.r_[start : start + 10, 170:180])
        unknown.append(c["fall_unknown"])
        v.append(c["higher_and_later"])
    return {
        "rel_10_variable_width": {str(n): boundary(n) for n in (5, 10, 20, 30, 60, 90)},
        "rel_10_blocks_vs_last10": v,
        "unknown_per_block": unknown,
        "rel_10_by_10_median_ms": [
            round(float(x), 4) if np.isfinite(x) else None
            for x in np.median(z["low_ms"].reshape(18, 10), axis=1)
        ],
    }


def before_next(signal, starts, z):
    """Did the trace meet the low-force criterion before the next actual trigger?

    Also test the final 40 ms, binned backwards from each new onset. For
    periodicity not divisible by 2 ms this is a separate bin alignment.
    Do not count the 180th event as having a known next command.
    """
    ends = starts[1:]
    eligible = ends.size
    low = z["low_ms"][:-1]
    threshold = z["base"][:-1] + 0.10 * z["peak"][:-1]
    met = np.isfinite(low)
    margin = np.diff(starts) / 20 - z["end_ms"][:-1] - low - 40
    require(np.all(margin[met] >= 0), "Prior cycle crosses next command")
    end_low = np.array(
        [
            np.all(signal[t - 800 : t].reshape(20, 40).mean(1) < cut)
            for t, cut in zip(ends, threshold, strict=True)
        ]
    )
    return {
        "observed_intervals": eligible,
        "low_for_40_ms_within_940_ms": int(met.sum()),
        "low_during_final_40_ms": int(end_low.sum()),
        "both": int((met & end_low).sum()),
        "min_gap_after_confirmation_ms": round(float(margin[met].min()), 3)
        if met.any()
        else None,
    }


def phase_check(a, b, p, q, features):
    """Secondary diagnostic in recordings with two concurrent event clocks.

    Match when the relative phase nearly repeats. In each file keep the
    greatest non-overlapping lag from complete relative revolutions with a
    block of at least twenty pairs. A pulse need not have activated a muscle.
    """
    starts = p["start"]
    other = q["start"]

    def interval(t):
        d = np.unique(np.diff(t))
        require(len(d) == 1, "Nonperiodic input signal")
        return int(d[0])

    one, two = interval(starts), interval(other)
    require(starts[0] == other[0] and two > one, "Unexpected timing")
    gap = two - one
    revolutions = (len(starts) - 20) * gap // two
    lag = round(revolutions * two / gap)
    n = len(starts) - lag
    require(20 <= n <= lag, "No disjoint phase comparison")
    z, _ = features(a, p)

    def matching(idx):
        high = z["hold"][idx + lag] > z["hold"][idx]
        summary = {"pairs": len(idx), "higher": int(high.sum())}
        for s, v in [("half_ms", "50"), ("low_ms", "10")]:
            x = z[s]
            require(np.all(np.isfinite(x)), "Unobserved fall in phase comparison")
            summary["higher_and_later_" + v] = int(
                (high & (x[idx + lag] > x[idx] + 1e-6)).sum()
            )
            summary["median_" + v + "_ms"] = [
                round(float(np.median(x[idx + j])), 3) for j in (0, lag)
            ]
        return summary

    idx = np.arange(n)
    # Windows in which channel 4 still records a trigger while the entire
    # inspection interval starts after the final high period in channel 3.
    # The last contraction can still have a residual tail.
    tails = other[other > starts[-1] + 18800]
    require(np.all(tails - 2000 > p["end"][-1]), "Tail overlaps earlier trigger")
    corr = []
    changes = []
    for s in tails:
        x, y = (v[s - 2000 : s + 18000].reshape(500, 40).mean(1) for v in (a, b))
        corr.append(round(float(np.corrcoef(x, y)[0, 1]), 5))
        changes.append(
            [
                round(
                    float(
                        np.median(v[s + 4000 : s + 8000]) - np.median(v[s - 2000 : s])
                    ),
                    5,
                )
                for v in (a, b)
            ]
        )
    # Hypothetical, time-invariant signed mixing. The late responses do
    # not identify a mixing mechanism or justify correcting either signal.
    # Do not estimate from the file with only one isolated late window.
    stress = []
    if len(tails) >= 4:
        delta_one = np.array(
            [
                np.median(a[t + 4000 : t + 8000]) - np.median(a[t - 2000 : t])
                for t in tails
            ]
        )
        delta_two = np.array(
            [
                np.median(b[t + 4000 : t + 8000]) - np.median(b[t - 2000 : t])
                for t in tails
            ]
        )
        require(np.all(delta_two > 0), "Cannot form amplitude ratios")
        ratios = delta_one / delta_two
        idx_ends = np.r_[0:10, 170:180]
        for scale in [0.0, *ratios, float(np.median(ratios))]:
            zz, _temp = features(a - scale * b, p)
            dur = zz["low_ms"]
            summary = compare(zz["hold"][idx_ends], dur[idx_ends])
            refs = [np.median(dur[i : i + 10]) for i in (0, 30, 170)]
            stress.append(
                {
                    "assumed_signed_fraction": round(float(scale), 8),
                    "higher_and_later_10": summary["higher_and_later"],
                    "unknown_10": summary["fall_unknown"],
                    "rel_10_ms_blocks_1_4_18": [
                        round(float(u), 3) if np.isfinite(u) else None for u in refs
                    ],
                }
            )
    # Descriptive negative control at later virtual events, after both
    # trigger channels have ceased. Recording duration differs across files.
    null = np.arange(other[-1] + two, len(a) - 8000 + 1, two, dtype=int)

    def difference(times, pre, start, stop):
        return np.array(
            [
                np.median(a[t + 20 * start : t + 20 * stop])
                - np.median(a[t - 20 * pre : t])
                for t in times
            ]
        )

    rawnull = difference(null, 100, 200, 400)
    variants = np.array(
        [
            difference(tails, pre, lo, hi)
            for pre in (50, 100, 150)
            for lo, hi in (
                (100, 300),
                (150, 350),
                (200, 300),
                (200, 400),
                (250, 400),
                (250, 450),
                (300, 500),
            )
        ]
    )
    v = np.median(variants, axis=1)
    control = {
        "n_later_times": len(null),
        "ch1_range_median_g": [
            round(float(x), 5) for x in np.percentile(rawnull, [0, 50, 100])
        ]
        if len(null)
        else [],
        "ch1_all_negative_of_21": int((variants < 0).all(1).sum()),
        "ch1_median_change_g_across_21": [
            round(float(x), 5) for x in [v.min(), v.max()]
        ],
    }
    combined = []
    second = b[starts]
    for j in range(0, 180, 45):
        sl = slice(j, j + 45)
        combined.append(
            {
                key: round(float(np.corrcoef(z[key][sl], second[sl])[0, 1]), 5)
                for key in ["base", "low_ms"]
            }
        )
    return {
        "first_channel_period_ms": one / 20,
        "second_channel_period_ms": two / 20,
        "lag": lag,
        "phase_error_ms": (lag * gap - revolutions * two) / 20,
        "full_match": matching(idx),
        "cycles_31_40": matching(idx[30:40]),
        "blocks_45_ch2_at_ch1_start_pearson_r": combined,
        "illustrative_constant_mixing": stress,
        "later_control_and_sensitivity": control,
        "late_only_ch4_trigger_waveform_pearson_r": corr,
        "late_only_ch4_trigger_delta_ch1_ch2_g": changes,
    }
