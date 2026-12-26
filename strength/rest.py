"""Re-read WinWCP files in the public Tremblay et al. Figure 4 archive.

Data: https://doi.org/10.17632/tj888d7mt7.1 (CC BY 4.0).
Only the numerical recording layout used in this archive is supported.
No equipment control. No conversion of a recording voltage into force.
The first and second peaks are compared as signals, never as a count of
connected axons or a fraction of all muscle fibres.
"""

import re
import struct
from io import BytesIO
from itertools import product
from zipfile import ZipFile

import numpy as np

from junction.sources import require

from . import timing, tremblay

GROUPS = ("treated", "vehicle", "wt")
LOOKUP = {"Darifenacin": "treated", "Vehicle": "vehicle", "WT": "wt"}


def header(raw):
    """Read only the file-level settings needed for this single-channel archive."""
    fields = {}
    for line in raw[:1024].split(b"\0", 1)[0].decode("latin1").splitlines():
        key, sep, value = line.partition("=")
        if sep:
            fields[key] = value
    expected = {
        "VER": "9",
        "NBH": "1024",
        "NC": "1",
        "NBA": "2",
        "ADCMAX": "32767",
        "YU0": "mV",
    }
    require(
        all(fields.get(k) == v for k, v in expected.items()),
        "Unexpected WinWCP settings",
    )
    return fields


def sweeps(raw):
    info = header(raw)
    length = 512 * int(info["NBD"])
    count = int(info["NR"])
    require(
        count in {1, 2, 13, 178} and length in {35 * 512, 39 * 512, 69 * 512},
        "Wrong block",
    )
    require(len(raw) == 1024 + (length + 1024) * count, "Wrong number of sectors")
    gain = float(info["YG0"].replace(",", "."))
    require(gain in {0.001, 0.002}, "Unexpected signal scaling")
    clock = []
    signals = []
    for i in range(count):
        off = 1024 + i * (length + 1024)
        state, kind, _, start, step, vmax = struct.unpack_from("<8s4sffff", raw, off)
        require(state == b"ACCEPTED" and kind == b"TEST", "Review record status")
        require(vmax == 10 and 8e-5 < step < 1e-4, "Review record clock or gain")
        values = np.frombuffer(
            raw, dtype="<i2", count=length // 2, offset=off + 1024
        ).astype(float)
        require(np.max(np.abs(values)) < 32767, "ADC limit reached")
        signals.append(values * (vmax / 32768 / gain))
        clock.append((start, step))
    t, dt = np.array(clock).T
    require(np.all(np.diff(t) > 0) and np.ptp(dt) < 1e-9, "Nonuniform timing")
    return {
        "values": np.array(signals),
        "yz": int(info["YZ0"]),
        "yr": int(info["YR0"]),
        "nz": int(info["NZ"]),
        "starts": t,
        "step": dt[0],
        "gain": gain,
        "sectors": length // 512,
    }


def files(path):
    with open(path, "rb") as src:
        data = tremblay.checked(
            src.read(tremblay.SOURCE[4]["bytes"] + 1), tremblay.SOURCE[4]
        )
    series = {}
    with ZipFile(BytesIO(data)) as z:
        by_count = {178: [], 13: []}
        n = 0
        for f in z.namelist():
            if not f.endswith(".wcp"):
                continue
            n += 1
            with z.open(f) as file:
                c = int(header(file.read(1024))["NR"])
            if c in by_count:
                by_count[c].append(f)
        require(
            n == 202 and all(len(a) == 14 for a in by_count.values()), "Check raw files"
        )
        for f in sorted(by_count[178]):
            prefix, suffix, _ = f.rsplit(".", 2)
            group, folder = f.split("/")[2:4]
            code = (LOOKUP[group], int(re.match(r"\d+", folder)[0]))
            require(code not in series, "Duplicate record")
            names = [f"{prefix}.{int(suffix) + i}.wcp" for i in range(-3, 2)]
            require(names[-1] in by_count[13], "Recovery sequence missing")
            parts = [sweeps(tremblay.member(z, s, 5_000_000)) for s in names]
            require(
                [b["sectors"] for b in parts] == [35, 39, 35, 39, 69], "Check neighbors"
            )
            require(len({b["gain"] for b in parts}) == 1, "Gain changed")
            require(
                [len(x["starts"]) for x in parts]
                in ([1, 1, 1, 178, 13], [1, 2, 1, 178, 13]),
                "Unmatched sweep counts",
            )
            series[code] = parts
    return series


def amplitude(signal, base=100, bin_size=10, hold=1):
    """Amplitude above this peak's local baseline. hold is consecutive bin count."""
    require(
        signal.ndim == 2 and 0 < base < signal.shape[1] and bin_size > 0,
        "Invalid sample window",
    )
    n, w = signal.shape
    b = np.median(signal[:, :base], axis=1)
    x = signal[:, : w // bin_size * bin_size].reshape(n, -1, bin_size).mean(axis=2)
    if hold > 1:
        from scipy.ndimage import minimum_filter1d

        x = minimum_filter1d(x, hold, axis=1, mode="constant", cval=-np.inf)
    return x.max(axis=1) - b


def metrics(parts, base=100, bin_size=10, split=10000, alt=False, hold_ms=0):
    def amp(seg, r):
        bins = max(1, round(hold_ms / 1000 / parts[r]["step"] / bin_size))
        return amplitude(seg, base, bin_size, bins)

    signal = parts[-1]["values"]
    first = amp(signal[:, :8000], 4)
    second = amp(signal[:, split:], 4)
    # Ambiguous early reference choices are varied explicitly.
    r = 2 if alt else 0
    pre_late = amp(parts[r]["values"], r)[0]
    y = amp(parts[1]["values"], 1)
    pre_early = min(y) if alt else max(y)
    require(
        min(first) > 0 and min(second) > 0 and min(pre_late, pre_early) > 0,
        "Check baseline",
    )
    f = np.r_[pre_early, first]
    s = np.r_[pre_late, second]
    ratio = 100 * f / s
    return {
        "first_over_second": ratio,
        "ratio_relative_to_before": 100 * ratio / ratio[0],
        "first_relative_to_before": 100 * f / f[0],
        "second_relative_to_before": 100 * s / s[0],
    }


def paired_change(values):
    rows = {}
    for g in GROUPS:
        v = [r for (a, _), r in values.items() if a == g]
        ratio = np.asarray([r["first_over_second"][[0, -1]] for r in v])
        signals = np.asarray(
            [
                [r["first_relative_to_before"][-1], r["second_relative_to_before"][-1]]
                for r in v
            ]
        )
        delta = ratio[:, 1] - ratio[:, 0]
        below = (signals < 100).all(axis=1)
        rows[g] = {
            "n": len(v),
            "ratio_increased": int((delta > 0).sum()),
            "both_signals_below": int(below.sum()),
            "ratio_increased_and_both_below": int(((delta > 0) & below).sum()),
            "both_signals_above": int((signals > 100).all(axis=1).sum()),
            "median_ratio_change_pp": round(float(np.median(delta)), 4),
        }
    return rows


def group_tables(values, skip=()):
    active = {k: v for k, v in values.items() if k not in skip}
    table = {}
    for feat in next(iter(active.values())):
        m = {
            g: np.array([v[feat] for k, v in active.items() if k[0] == g])
            for g in GROUPS
        }
        a, b = m["treated"], m["vehicle"]
        pairs = a[:, None, :] - b[None, :, :]
        table[feat] = {
            "medians": {
                g: np.median(x, axis=0).round(4).tolist() for g, x in m.items()
            },
            "treated_greater": (pairs > 0).sum(axis=(0, 1)).tolist(),
            "ties": (pairs == 0).sum(axis=(0, 1)).tolist(),
            "group_pair_count": int(len(a) * len(b)),
        }
    return table


def envelope(tables):
    out = {}
    for feature in tables[0]:

        def ends(series):
            u = np.asarray(series)
            return np.column_stack((u.min(axis=0), u.max(axis=0))).tolist()

        out[feature] = {
            "treated_greater_ranges": ends(
                [t[feature]["treated_greater"] for t in tables]
            ),
            "median_ranges": {
                g: ends([t[feature]["medians"][g] for t in tables]) for g in GROUPS
            },
        }
    return out


def correspondence(raw, tables):
    """Check order and scaling against two different published percentage series."""
    out = {}
    for r, feat in enumerate(["first_relative_to_before", "second_relative_to_before"]):
        q = tables[["4I", "4K"][r]]
        pairs = [
            (rows[feat][1:], np.asarray(q[k][-13:], float))
            for k, rows in raw.items()
            if k in q
        ]
        diff = np.abs(np.array([x - y for x, y in pairs]))
        valid = np.isfinite(diff)
        out[feat] = {
            "files": len(pairs),
            "observed": int(valid.sum()),
            "absolute_difference_median_pp": round(float(np.nanmedian(diff)), 4),
            "max_abs_difference_pp": round(float(np.nanmax(diff)), 4),
            "within_5_pp": int((diff <= 5).sum()),
            "within_10_pp": int((diff <= 10).sum()),
            "file_median_within_5_pp": int((np.nanmedian(diff, axis=1) <= 5).sum()),
        }
    return out


def tabulated_peaks(part, local=False, scale=32768):
    """One candidate for reading software peak fields, not the main estimator."""
    x = part["values"]
    # Undo the known per-file conversion before testing a different divisor.
    adc = np.rint(x * (32768 * part["gain"] / 10.0))
    if part["yr"] < 0:
        zero = part["yz"]
    else:
        require(part["nz"] == 1, "Inspect spreadsheet reference")
        zero = adc[:, part["yr"]]

    def peak(a):
        values = (a.max(axis=1) - zero) * (10 / (scale * part["gain"]))
        return np.array([float(f"{q:.4g}") for q in values])

    if local:
        return [peak(adc[:, :8000]), peak(adc[:, 10000:])]
    return peak(adc)


def book_check(fileset, books, scale):
    """Exploratory concordance with the workbook, not a calibration correction."""

    direct = []
    reverse = []
    earlier = []
    for k in fileset.keys() & books.keys():
        p = fileset[k]
        a, b = tabulated_peaks(p[-1], True, scale)
        x, y = books[k]["raw_later"]
        direct.append([(a == x).sum(), (b == y).sum()])
        reverse.append([(a == y).sum(), (b == x).sum()])
        v = tabulated_peaks(p[-2], False, scale)
        ref = np.asarray(books[k]["peaks"], float)
        earlier.append(int((v == ref).sum()))
    return {
        "folders": len(direct),
        "positions_per_half": 13 * len(direct),
        "pairs_matching_columns_by_half": np.sum(direct, axis=0).tolist(),
        "all_13_agree_by_half": np.sum(np.array(direct) == 13, axis=0).tolist(),
        "pairs_matching_reversed_by_half": np.sum(reverse, axis=0).tolist(),
        "earlier_all_178_agree": earlier.count(178),
    }


def verify_percentage_order(fileset, tables, tolerance=0.005):
    """Relate the two signal segments to published, normalized series.

    Compare like group and animal labels. Never match columns by fit.
    Percentages calculated from rounded peak readings need not match the
    raw workbook if a different cursor, zero or peak convention was used.
    """
    counts = {}
    complete = {g: 0 for g in GROUPS}
    below = 0
    for key, parts in fileset.items():
        first, second = tabulated_peaks(parts[-1], True)
        refs = [tabulated_peaks(part).max() for part in parts[:3]]
        require(min(refs) > 0, "Unexpected reference")
        i, k = [np.array(tables[c][key][-13:], float) for c in ("4I", "4K")]
        tests = {
            "4I": (i, first, refs[1]),
            "4K": (k, second, refs[0]),
            "4I_reverse": (i, second, refs[1]),
            "4K_reverse": (k, first, refs[0]),
            "4K_alt": (k, second, refs[2]),
        }
        all_match = {}
        for name, (published, peak, ref) in tests.items():
            valid = np.isfinite(published)
            agreed = valid & (np.abs(published - 100 * peak / ref) <= tolerance)
            row = counts.setdefault(name, {"available": 0, "agree": 0, "all_13": 0})
            row["available"] += int(valid.sum())
            row["agree"] += int(agreed.sum())
            row["all_13"] += int(agreed.all())
            all_match[name] = bool(agreed.all())
        if all_match["4I"] and all_match["4K"]:
            complete[key[0]] += 1
            below += int(0 < k[-1] < i[-1] < 100)
    return {
        "permitted_error_pp": tolerance,
        "by_half": counts,
        "all_26_by_group": complete,
        "both_below_ratio_up_among_all_26_matches": below,
    }


def ratio_only(first, second, margin=0.0):
    """Both normalized outputs are below 100 yet their ratio is above 1.

    Each baseline-normalized reading is allowed its own +/- margin in points.
    Require a strict inequality across the entire box.
    """
    if margin < 0:
        raise ValueError("Margin must be nonnegative")
    return (second > margin) & (second + 2 * margin < first) & (first + margin < 100)


def published_joint(raw, tables):
    """Repeat the sign test with the published values and their own coverage."""
    a, b = tables["4I"], tables["4K"]
    out = {}
    for group in GROUPS:
        common = sorted(key for key in a.keys() & b.keys() if key[0] == group)
        x, y = [np.array([u[j][-13:] for j in common], float) for u in [a, b]]
        usable = np.isfinite(x + y)
        sub = [i for i, j in enumerate(common) if usable[i, -1] and j in raw]
        pc = ratio_only(x[sub, -1], y[sub, -1])
        rc = np.array(
            [
                ratio_only(
                    raw[common[i]]["first_relative_to_before"][-1],
                    raw[common[i]]["second_relative_to_before"][-1],
                )
                for i in sub
            ]
        )
        out[group] = {
            "labels_in_both": len(common),
            "paired_ends": int(usable[:, -1].sum()),
            "both_below": int(((x[:, -1] < 100) & (y[:, -1] < 100)).sum()),
            "both_above": int(((x[:, -1] > 100) & (y[:, -1] > 100)).sum()),
            "first_greater_than_second": int((x[:, -1] > y[:, -1]).sum()),
            "both_below_and_ratio_up": {
                f"last_{n}": {
                    "positions_complete": int(usable[:, -n:].all(axis=1).sum()),
                    "strict_counts_at_margins_pp_0_to_5": [
                        int(ratio_only(x[:, -n:], y[:, -n:], e).all(axis=1).sum())
                        for e in range(6)
                    ],
                }
                for n in (1, 2, 3)
            },
            "same_label_last_classifications": {
                "n": len(sub),
                "yes_in_both": int((rc & pc).sum()),
                "raw_only": int((rc & ~pc).sum()),
                "table_only": int((~rc & pc).sum()),
                "neither": int((~rc & ~pc).sum()),
            },
        }
    return out


def analyze(path):
    rec = files(path)
    main = {k: metrics(v) for k, v in rec.items()}
    files_subset = {i for (_, i) in rec}
    times = np.array([v[-1]["starts"] for v in rec.values()])
    books, _, tables, _ = timing.read(path)
    missing_end = [
        k
        for k in rec
        if any(k not in tab or tab[k][-1] is None for tab in tables.values())
    ]
    missing_pre = [k for k, v in rec.items() if len(v[1]["starts"]) != 1]
    # 9294 lacks a wall-clock timestamp on the first file, but the numeric
    # suffix is unambiguous. 9528 has a large shift in pre-peak baseline.
    shifts = {}
    phase = []
    intervals = []
    for k, v in rec.items():
        base = np.median(v[-1]["values"][:, :100], axis=1)
        shifts[k] = np.max(np.abs(np.diff(base)))
        x = amplitude(v[3]["values"])
        z = np.arange(178)
        phase.append(
            int(np.argmax([np.mean(x[(z >= 40) & (z % 10 == j)]) for j in range(10)]))
            + 1
        )
        intervals.append(v[3]["starts"][-1])
    largest = max(shifts, key=shifts.get)
    require(
        len(missing_end) == 1 and missing_end[0] == largest,
        "Check missing later values",
    )
    require(len(missing_pre) == 1, "Check reference replicates")
    settings = []
    joint = []
    for args in product(
        [50, 100, 160], [5, 10, 20], [9450, 10000, 10250], [False, True]
    ):
        alternative = {k: metrics(v, *args) for k, v in rec.items()}
        settings.append(group_tables(alternative))
        joint.append(paired_change(alternative))
    sustained = {k: metrics(v, hold_ms=100) for k, v in rec.items()}
    b, c, _, _ = tremblay.tables(tremblay.workbook(path, 4))
    return {
        "dataset": "10.17632/tj888d7mt7.1",
        "units": "Ratios of recorded signals in percent, not absolute tension.",
        "observed": {
            "wcp_files": 202,
            "selected_files": 5 * len(rec),
            "folders": len(rec),
            "by_group": {g: sum(k[0] == g for k in rec) for g in GROUPS},
            "repeated_recordings_178": len(intervals),
            "terminal_sweep_clock_s": [
                round(float(f(intervals)), 4) for f in (min, max)
            ],
            "strongest_position_in_ten_after_40": sorted(set(phase)),
            "paired_sweeps": int(times.size),
            "paired_sweep_seconds_from_first_min_max": np.c_[times.min(0), times.max(0)]
            .round(3)
            .tolist(),
            "largest_adjacent_baseline_steps_mV": np.round(
                sorted(shifts.values())[-2:], 3
            ).tolist(),
            "largest_step_missing_published_end": len(missing_end),
        },
        "band_4B_4C_subset": tremblay.contrast(b, c, 11, files_subset),
        "columns": ["before"] + [f"pair_{i + 1}" for i in range(13)],
        "main": group_tables(main),
        "without_missing_end": group_tables(main, missing_end),
        "hold_100ms": group_tables(sustained),
        "changes_by_file": {
            "main": paired_change(main),
            "alternative_pre": paired_change(
                {k: metrics(v, alt=True) for k, v in rec.items()}
            ),
            "hold_100ms": paired_change(sustained),
            "ranges": {
                g: {
                    key: [f(item[g][key] for item in joint) for f in (min, max)]
                    for key in joint[0][g]
                }
                for g in GROUPS
            },
        },
        "number_of_settings": len(settings),
        "sensitivity": envelope(settings),
        "against_sheet": correspondence(main, tables),
        "software_peaks_vs_percentages": verify_percentage_order(rec, tables),
        "published_joint": published_joint(main, tables),
        "candidate_workbook_conventions": {
            str(s): book_check(rec, books, s) for s in (32767, 32768)
        },
    }
