"""Signal processing of the UCL public LabChart archive, not a stimulus prescription.

Record numbers start at one. Trigger channel 3 is paired with force 1, channel 4
with force 2 for the long trains. Interpret these as recorded channels. Actual
delivered input, load and complete muscle identity cannot be reconstructed here.
"""

from pathlib import Path

import numpy as np

from junction.sources import Workbook, require

from . import CATALOG
from . import pairs as contractions
from .route import GROUPS, contrast

# LabChart comments can label the *following* record. See FORCE_METHODS.md.
# Keep the EDL-tagged run separate from the calf (TS) examples.
LONG = {
    (42, 27): ("TS", 1),
    (44, 34): ("TS", 1),
    (46, 47): ("TS context", 2),
    (47, 36): ("EDL context", 2),
    (48, 26): ("TS", 2),
}
REJECT = {(44, 35): "Marked ignore, other muscle"}
# Exploratory selection from the initial TS recording blocks. Channel 1 of
# complete five-group records with the same event pattern. Not a reconstruction
# of the authors' selection. No selection based on a minimum response.
CANDIDATES = {
    24: [1, 2, 3],
    25: [1, 2],
    26: [2],
    27: [2, 4],
    28: [1, 2],
    29: [3],
    30: [2, 3],
    31: [2, 3],
    32: [1, 2, 6],
    33: [1, 2, 4],
    34: [3, 4, 5],
    42: [1, 2],
    43: [1, 2, 3],
    44: [2, 3],
    45: [4],
    46: [7, 8],
    47: [3, 4],
    48: [4, 5, 6, 8],
}


def edges(x, fs):
    """Group rising edges separated by more than 300 ms. Check complete high periods."""
    high = x > 2.5
    ups = np.flatnonzero(high[1:] & ~high[:-1]) + 1
    downs = np.flatnonzero(~high[1:] & high[:-1]) + 1
    if not len(ups):
        return None
    downs = downs[downs > ups[0]]
    if len(downs) != len(ups):
        return None
    require(np.all(ups < downs), "Unmatched trigger")
    first = np.r_[0, 1 + np.flatnonzero(np.diff(ups) > 0.3 * fs)]
    ends = np.r_[first[1:], len(ups)]
    return {
        "up": ups,
        "down": downs,
        "first": first,
        "start": ups[first],
        "end": downs[ends - 1],
        "counts": ends - first,
    }


def channel(f, record, c):
    signal = f.channels[c]
    require(
        signal.n_samples[record - 1] > 0 and signal.fs[record - 1] == 20000,
        "Unexpected or missing samples",
    )
    require(signal.units[record - 1] == ("g" if c < 2 else "V"), "Unexpected units")
    return signal.get_data(record).astype(np.float64, copy=False)


def pattern(f, k):
    """A second check on short records. Compare a common signal pattern, not frequency labels."""
    fs = 20000
    p = edges(channel(f, k, 2), fs)
    require(
        not np.any(channel(f, k, 3) > 2.5),
        "Second active trigger channel in short record",
    )
    require(
        p is not None and p["counts"].tolist() == [1, 11, 21, 41, 51],
        "Changed five-group record",
    )
    # Match the *recorded control-channel* spacing and widths to within 1 sample.
    within = np.diff(p["up"])
    gaps = within[within <= 0.3 * fs]
    widths = p["down"] - p["up"]
    expected = np.repeat([1000, 500, 250, 200], [10, 20, 40, 50])
    require(np.max(abs(gaps - expected)) <= 1, "Mismatched spacing")
    require(
        np.max(abs(widths - np.repeat([250, 500, 250, 125, 100], p["counts"]))) <= 1,
        "Mismatched width",
    )
    t = p["start"][2]
    y = channel(f, k, 0)
    base = np.median(y[t - 1600 : t])
    return float(np.percentile(y[t : t + 12000], 99.5) - base)


def below(x, cut, after, min_ms):
    """First time a 2-ms binned signal is below cut for min_ms, after specified bin."""
    windows = np.lib.stride_tricks.sliding_window_view(x < cut, min_ms // 2)
    indices = np.flatnonzero(windows[after:].all(axis=1))
    return int((after + indices[0]) * 2) if len(indices) else None


def segment(x, width_ms=100):
    """Largest threshold sustained across consecutive 2-ms bins."""
    return float(
        np.lib.stride_tricks.sliding_window_view(x, width_ms // 2).min(axis=1).max()
    )


def features(y, p):
    fs = 20000
    starts = p["start"]
    require(
        len(starts) == 180 and np.all(np.diff(starts) > 0.94 * fs),
        "Incomplete or overlapping cycles",
    )
    require(starts[-1] + 18800 <= len(y), "Truncated record")
    # The first cycle has virtually no prehistory. Use the same short onset
    # reference in every cycle, then rerun cycles 2:180 with pre-onset references.
    x = np.stack([y[i : i + 18800] for i in starts])
    baseline = np.median(x[:, :80], axis=1)
    smooth = x.reshape(len(x), 470, 40).mean(2)
    centered = smooth - baseline[:, None]
    peak = centered[:, :300].max(axis=1)
    a = centered[:, :300].argmax(axis=1)
    end_ms = (p["end"] - starts) * 1000 / fs
    require(np.all(peak > 0), "Nonpositive peak, inspect before computing retention")
    half = []
    tail = []
    sustained = []
    for z, w, h, m in zip(centered, peak, a, end_ms):
        last = max(int(np.ceil(m / 2)), h)
        t50 = below(z, 0.5 * w, last, 40)
        t10 = below(z, 0.1 * w, last, 40)
        half.append(np.nan if t50 is None else t50 - m)
        tail.append(np.nan if t10 is None else t10 - m)
        sustained.append(segment(z[:300]))
    return {
        "peak": peak,
        "base": baseline,
        "peak_ms": 2 * a + 1,
        "hold": np.array(sustained),
        "impulse": centered[:, :300].sum(1) * 0.002,
        "half_ms": np.array(half),
        "low_ms": np.array(tail),
        "end_ms": end_ms,
        "late_mean": centered[:, 350:450].mean(axis=1),
    }, x


def med(a):
    if np.isfinite(a).all():
        return round(float(np.median(a)), 5)
    return None


def summarize(z):
    # Only report a time median when all ten windows reached the threshold.
    def block(v):
        return {
            "first10": med(v[:10]),
            "last10": med(v[-10:]),
            "misses_first10": int(np.isnan(v[:10]).sum()),
            "misses_last10": int(np.isnan(v[-10:]).sum()),
            "misses_all": int(np.isnan(v).sum()),
        }

    return {k: block(v) for k, v in z.items()}


def sensitivity(y, p, raw):
    # Exclude cycle 1 (no prestimulus). Fixed first window 2-11 and last 171-180.
    t = p["start"][1:]
    bases = [
        np.median(raw[1:, :80], axis=1),
        np.median(raw[1:, :120], axis=1),
        np.array([np.median(y[i - 1600 : i - 100]) for i in t]),
        np.array([np.median(y[i - 2800 : i - 400]) for i in t]),
    ]
    ratios = []
    for bins in (20, 40, 100):
        top = raw[1:, :12000].reshape(len(t), -1, bins).mean(2).max(1)
        for b in bases:
            z = top - b
            ratios.append(100 * np.median(z[-10:]) / np.median(z[:10]))
    return [round(float(min(ratios)), 4), round(float(max(ratios)), 4)]


def one_series(y, p):
    z, raw = features(y, p)
    h = z["peak"]
    by10 = h.reshape(18, 10)
    # Sample pairs needed to recompute a joint sustained-force and return
    # criterion for either endpoint window. These are derived features only.
    x = raw.reshape(180, 470, 40).mean(2) - z["base"][:, None]
    fixed = 0.10 * np.median(h[:10])
    extreme = {}
    for label, begin in [("first10", 0), ("last10", 170)]:
        pairs = []
        for j in range(begin, begin + 10):
            off = z["end_ms"][j]
            start = max(int(np.ceil(off / 2)), int(x[j, :300].argmax()))
            alt = below(x[j], fixed, start, 40)
            pairs.append(
                [
                    round(float(z["hold"][j]), 5),
                    None
                    if np.isnan(z["low_ms"][j])
                    else round(float(z["low_ms"][j]), 3),
                    None if alt is None else round(float(alt - off), 3),
                ]
            )
        extreme[label] = pairs
    return {
        "total": len(h),
        "by_10_median_g": [med(g) for g in by10],
        "by_10_hold_g": [med(g) for g in z["hold"].reshape(18, 10)],
        "hold_g_and_low_ms_relative_and_fixed": extreme,
        "by_10_median_to_half_ms": [med(g) for g in z["half_ms"].reshape(18, 10)],
        "windows": summarize(z),
        "block_choice": contractions.location_sensitivity(z),
        "before_next": contractions.before_next(y, p["start"], z),
        "first_vs_last_pairs": contractions.primary(z, extreme),
        "paired_robustness": contractions.robustness(raw, y, p["start"], z["end_ms"]),
        "last_over_first_median_pct": {
            str(i): round(float(100 * np.median(h[-i:]) / np.median(h[:i])), 4)
            for i in [1, 5, 10, 20, 30]
        },
        "sensitivity_pct_cycles_2_to_11": sensitivity(y, p, raw),
        "min_last10_peak_g": round(float(h[-10:].min()), 5),
        "min_last10_sustained_100ms_g": round(float(z["hold"][-10:].min()), 5),
        "max_last10_sustained_100ms_g": round(float(z["hold"][-10:].max()), 5),
        "largest_peak_cycle": int(np.argmax(h)) + 1,
        "second_as_percent_of_first": round(float(100 * h[1] / h[0]), 4),
        "first_cycle_peak_g": round(float(h[0]), 5),
        "last_cycle_peak_g": round(float(h[-1]), 5),
        "interval_ms": round(float(np.median(np.diff(p["start"])) / 20), 5),
    }


def long_records(f, row):
    found = {}
    excluded = []
    for rec in f.records:
        k = rec.id
        if rec.duration < 165:
            continue
        channels = {}
        for c in (0, 1):
            if not f.channels[c + 2].n_samples[k - 1]:
                continue
            p = edges(channel(f, k, c + 2), 20000)
            if p is not None and len(p["start"]) == 180 and np.all(p["counts"] >= 2):
                channels[c] = p
        if not channels:
            continue
        key = (row, k)
        if key in REJECT:
            excluded.append([row, k, REJECT[key]])
            continue
        require(key in LONG, "Unreviewed record with 180 trains")
        label, number = LONG[key]
        require(list(channels) == list(range(number)), "Changed channel assignment")
        series = {
            str(c + 1): one_series(channel(f, k, c), p) for c, p in channels.items()
        }
        found[str(row)] = {
            "record": k,
            "file_id": int(CATALOG[f"record_{row}"]["name"][3:-7]),
            "region": label,
            "channels": series,
        }
        if len(channels) == 2:
            found[str(row)]["phase_check"] = contractions.phase_check(
                channel(f, k, 0), channel(f, k, 1), channels[0], channels[1], features
            )
            shift = channels[1]["start"] - channels[0]["start"]
            found[str(row)]["last_onset_gap_s"] = float(shift[-1] / 20000)
    return found, excluded


# Alternative acquisition path noted in these three untrained files.
# The later force-2 readings closely match the workbook. No calibration
# equivalence is assumed and neither reading is labelled as the true value.
SWITCH = {32: (5, 20), 33: (7, 10), 34: (7, 8)}


def switched(f, row, sheet):
    earlier, later = SWITCH[row]
    comments = " ".join(
        c.text.lower() for rec in f.records[:later] for c in rec.comments
    )
    require(
        "transducer" in comments and "channel" in comments,
        "Check change of force channel",
    )
    out = {}
    for k, c in [(earlier, 0), (later, 1)]:
        p = edges(channel(f, k, 2), 20000)
        require(
            p is not None and len(p["start"]) == 5,
            "Unexpected record for channel check",
        )
        t = p["start"][2]
        y = channel(f, k, c)
        g = float(np.percentile(y[t : t + 12000], 99.5) - np.median(y[t - 1600 : t]))
        out[f"channel_{c + 1}_g"] = g
    out["later_minus_table_g"] = out["channel_2_g"] - sheet[row]["T"]
    require(abs(out["later_minus_table_g"]) < 0.3, "Check table and later measurement")
    return out


def sensitivity_switch(sheet, checks):
    a, b = GROUPS.values()
    require(set(checks) == set(SWITCH), "Switch records missing")

    def avg(rs, col):
        return float(np.mean([sheet[r][col] for r in rs]))

    subset = [r for r in a if r not in SWITCH]
    return {
        "readings_by_untrained_row": checks,
        "full_difference_T_g": avg(b, "T") - avg(a, "T"),
        "omit_three_difference_T_g": avg(b, "T") - avg(subset, "T"),
        "omit_three_difference_O_g": avg(b, "O") - avg(subset, "O"),
        "earlier_in_place_of_later_T_g": avg(b, "T")
        - float(
            np.mean(
                [checks[r]["channel_1_g"] if r in checks else sheet[r]["T"] for r in a]
            )
        ),
        "warning": "Post hoc sensitivity only. Also a note about transducer B in trained row 44. No clipping correction or causal inference.",
    }


def analyze(fetch):
    import adi

    rows = sorted(int(d["sheet_row"]) for d in CATALOG.values() if "sheet_row" in d)
    long = {}
    rejected = []
    peaks = {}
    changed = {}
    sheet = Workbook(fetch("forces")).read("Sheet1")
    for row in rows:
        path = Path(fetch(f"record_{row}"))
        f = adi.read_file(str(path.resolve()))
        require(f.n_channels == 4, "Changed channel count")
        events, skip = long_records(f, row)
        long.update(events)
        rejected.extend(skip)
        if row in SWITCH:
            changed[row] = switched(f, row, sheet)
        if row in CANDIDATES:
            peaks[row] = [pattern(f, k) for k in CANDIDATES[row]]
        del f
    require(
        len(long) == len(LONG) and len(rejected) == len(REJECT),
        "Recheck long record screen",
    )
    checks = {}
    for key, reduce in [
        ("first", lambda x: x[0]),
        ("median", np.median),
        ("highest", max),
    ]:
        a, b = (np.array([reduce(peaks[j]) for j in rs]) for rs in GROUPS.values())
        checks[key] = contrast(a, b)
    # Bounds permit each file to contribute any of its reviewed records.
    u, t = ([peaks[j] for j in rs] for rs in GROUPS.values())
    low = contrast(np.array(list(map(max, u))), np.array(list(map(min, t))))
    high = contrast(np.array(list(map(min, u))), np.array(list(map(max, t))))
    return {
        "data": "UCL v1. 20 kHz, g scale. Compare by event ordinal and file.",
        "recordings_screened": len(rows),
        "excluded_long": rejected,
        "long": long,
        "force_channel_sensitivity": sensitivity_switch(sheet, changed),
        "pattern_check": {
            "candidates_per_file": {str(j): len(peaks[j]) for j in peaks},
            "same_recorded_pattern": True,
            "group_ordinal": 3,
            "short_records": sum(map(len, peaks.values())),
            "summaries": checks,
            "range_over_record_choices_g": [low["difference"], high["difference"]],
            "range_trained_higher_pairs": [
                low["trained_strictly_higher"],
                high["trained_strictly_higher"],
            ],
        },
    }
