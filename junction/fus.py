"""Explore one motor-neuron stimulus and the downstream calcium response.

de Jongh et al., Nature Communications (2026). Measurements are regions in
cultures, with three FUS lines. There is no cross-assay pairing or force unit.
"""

import itertools
from dataclasses import dataclass

import numpy as np

from .sources import Workbook, require

LINES = ("FUS-1", "FUS-2", "FUS-3")
ARMS = ("NT", "scr", "sh")
# First column of each block in the input. Ignore S12B headers without numeric data.
BLOCKS = {
    "9F": {"B": "NT", "AC": "scr", "AX": "sh"},
    "9C": {"B": "NT", "AF": "scr", "BA": "sh"},
    "7H": {"B": "healthy", "AD": "FUS"},
    "S11D": {"B": "isogenic", "Q": "FUS"},
    "S12B": {"B": "NT", "V": "NC", "AP": "OE"},
}


def stats(x):
    return {"n": len(x), "mean": np.mean(x), "median": np.median(x)}


@dataclass
class Traces:
    time: np.ndarray
    signal: np.ndarray
    columns: list
    indices: dict

    def interval(self, start, stop):
        # Times in A are rounded seconds. Use every frame, left closed, right open.
        sel = (self.time >= start) & (self.time < stop)
        require(sel.any(), "Empty time window")
        segment = self.signal[sel]
        require(np.isfinite(segment).all(), "Missing frame in measurement window")
        return segment


def traces(book, tag):
    rows = book.read("Figure " + tag)
    columns = list(rows[5])
    block = BLOCKS[tag]
    require(set(block) <= set(rows[4]), "Unexpected arm labels")
    indices = {}
    for i, col in enumerate(columns):
        if col in block:
            arm = block[col]
        line = rows[5][col].strip()
        indices.setdefault((arm, line), []).append(i)
    numeric = [rows[j] for j in range(6, max(rows) + 1)]
    t = np.array([row["A"] for row in numeric])
    v = np.array([[row.get(c, np.nan) for c in columns] for row in numeric])
    require(t[0] == 0 and t[-1] >= 120 and np.all(np.diff(t) >= 0), "Time order")
    return Traces(t, v, columns, indices)


def outcomes(rec):
    v = rec.signal
    ref = rec.interval(0, 60).mean(0)
    early = rec.interval(60, 70)
    early_peak = early.max(0)
    before = [rec.interval(d, d + 10) for d in range(0, 60, 10)]
    peak_before = np.array([x.max(0) for x in before])
    range_before = np.array([np.ptp(x, axis=0) for x in before])
    return {
        "early_peak": early_peak - ref,
        "early": early.mean(0) - ref,
        "late": rec.interval(70, 120).mean(0) - ref,
        "minute": rec.interval(60, 120).mean(0) - ref,
        "minute_peak": rec.interval(60, 120).max(0) - ref,
        "pre_drift": rec.interval(30, 60).mean(0) - rec.interval(0, 30).mean(0),
        # Sensitivity to spontaneous excursions with a roughly matched search duration.
        "peak_above_prior_10s_peak": early_peak - peak_before[-1],
        "peak_above_mean_of_six_peaks": early_peak - peak_before.mean(0),
        "range_above_mean_of_six_ranges": np.ptp(early, axis=0) - range_before.mean(0),
        "beats_pre_max": (early_peak > peak_before.max(0)).astype(float),
        "minute_beats_pre_max": (rec.interval(60, 120).max(0) > peak_before.max(0)).astype(float),
        # Frame-based alternatives. Only the reconstruction overlaps at frame 255.
        "reconstructed_peak": v[255:300].max(0) - v[:256].mean(0),
        "reconstructed_mean": v[255:300].mean(0) - v[:256].mean(0),
        "consecutive_256": v[256:512].mean(0) - v[:256].mean(0),
    }


def observed(rec):
    data = outcomes(rec)
    table = {}
    for (arm, line), cols in rec.indices.items():
        table.setdefault(arm, {})[line] = {k: stats(v[cols]) for k, v in data.items()}
    return table


def leave_one(x, y):
    """Range after dropping any one record per arm. No sampling independence assumed."""
    diffs = ((sum(x) - x) / (len(x) - 1))[:, None] - (sum(y) - y) / (len(y) - 1)
    return [diffs.min(), diffs.max()]


def cumulative(rec):
    # Show all durations rather than selecting the largest contrast.
    ref = rec.interval(0, 60).mean(0)
    table = []
    for length in range(1, 61):
        v = rec.interval(60, 60 + length).mean(0) - ref
        row = {"duration": length}
        for field, fun in (("mean", np.mean), ("median", np.median)):
            row[field] = [
                fun(v[rec.indices["sh", line]]) - fun(v[rec.indices["scr", line]]) for line in LINES
            ]
        table.append(row)
    return table


def omit_triplets(x, y):
    # Consecutive, non-overlapping triplets are a sensitivity scenario only.
    # There are no device identifiers validating this ordering.
    def remaining(v):
        require(len(v) % 3 == 0 and len(v) > 3, "Need complete triplets")
        return (v.sum() - v.reshape(-1, 3).sum(1)) / (len(v) - 3)

    diffs = remaining(x)[:, None] - remaining(y)
    return [diffs.min(), diffs.max()]


def contrasts(rec, treated="sh", comparator="scr", lines=LINES):
    table = {}
    for k, values in outcomes(rec).items():
        row = {}
        for line in lines:
            x, y = (values[rec.indices[a, line]] for a in (treated, comparator))
            row[line] = {
                "mean": x.mean() - y.mean(),
                "median": np.median(x) - np.median(y),
                "drop_one_each": leave_one(x, y),
            }
            if treated == "sh" and comparator == "scr":
                row[line]["drop_three_in_order"] = omit_triplets(x, y)
        row["equal_line"] = {
            metric: np.mean([row[l][metric] for l in lines]) for metric in ("mean", "median")
        }
        table[k] = row
    return table


def time_profile(rec):
    """Line-level 5 s averages of fluorescence relative to each trace's own baseline."""
    base = rec.interval(0, 60).mean(0)
    profile = []
    for start in range(0, 120, 5):
        val = rec.interval(start, start + 5).mean(0) - base
        row = {"start": start}
        for arm in ARMS:
            row[arm] = [np.mean(val[rec.indices[arm, l]]) for l in LINES]
        profile.append(row)
    return profile


def sensitivity(rec):
    """Effect of moving the early/late boundary and the pre-stimulus baseline."""
    rows = []
    for duration, baseline in itertools.product((8, 10, 12, 15, 20), (30, 60)):
        ref = rec.interval(60 - baseline, 60).mean(0)
        early = rec.interval(60, 60 + duration)
        vals = {
            "early": early.mean(0),
            "early_peak": early.max(0),
            "late": rec.interval(60 + duration, 120).mean(0),
        }
        row = {"cut_s": duration, "pre_s": baseline}
        for label, x in vals.items():
            changes = x - ref
            row[label] = [
                changes[rec.indices["sh", l]].mean() - changes[rec.indices["scr", l]].mean()
                for l in LINES
            ]
        rows.append(row)
    return rows


def blocks(rows, columns):
    """Only carry a row label forward within the report's explicit line blocks."""
    groups = {}
    for r, row in rows.items():
        if r < 5:
            continue
        if "A" in row:
            label = row["A"].strip()
        for c in columns:
            if c in row:
                groups.setdefault((label, c), []).append(row[c])
    return groups


def published(book, tag, columns, labels):
    raw = blocks(book.read("Figure " + tag), columns)
    return {
        line: {
            label: stats(raw[line, col]) for col, label in zip(columns, labels) if (line, col) in raw
        }
        for line in sorted({key[0] for key in raw})
    }


def clock_sensitivity(rec):
    """Check integer timestamps against an approximate clock, without locating a trigger."""
    seconds = np.arange(1, len(rec.time) + 1) * 0.235
    alternate = Traces(seconds, rec.signal, rec.columns, rec.indices)
    return {
        "matching_rounded_seconds": int(sum(np.round(seconds) == rec.time)),
        "frames": len(seconds),
        "cumulative_on_approximate_clock": cumulative(alternate),
    }


def reused_measurements(book):
    out = {}
    for t1, c1, t2, c2, lines in [("3J", "D", "9B", "B", LINES), ("3L", "C", "S5C", "C", LINES[:2])]:
        left = blocks(book.read("Figure " + t1), c1)
        right = blocks(book.read("Figure " + t2), c2)
        by_line = {}
        for line in lines:
            v, w = (
                [values for (k, c), values in obj.items() if k.endswith(line)]
                for obj in (left, right)
            )
            require(len(v) == len(w) == 1 and v[0] == w[0], "Panel alignment differs")
            by_line[line] = len(v[0])
        out[t1 + "_vs_" + t2] = by_line
    return out


def molecular(book):
    out = {}
    for tag in ("5F", "9B"):
        data = blocks(book.read("Figure " + tag), "BCD")
        tab = published(book, tag, "BCD", ARMS)
        for line in LINES:
            a, b = (np.array(data[line, c]) for c in "DC")
            require(a.min() > 0 and b.min() > 0, "RNA ratio needs positive values")
            tab[line]["sh_over_scr_geomean"] = np.exp2(np.log2(a).mean() - np.log2(b).mean())
            tab[line]["sh_over_scr_mean"] = a.mean() / b.mean()
        out[tag] = tab
    for tag, cols, labels in [
        ("3J", "BCD", ["HC", "iso", "FUS"]),
        ("3L", "BC", ["HC", "FUS"]),
        ("S5C", "BC", ["iso", "FUS"]),
        ("S13A", "BCD", ARMS),
        ("9E", "BCD", ARMS),
        ("9H", "BCD", ARMS),
        ("8H", "BCD", ["NT", "NC", "OE"]),
    ]:
        out[tag] = published(book, tag, cols, labels)
    return out


def audit_means(book, rec, target, tolerance=5.1e-7):
    """Compare candidate arithmetic windows, matching column order within block only."""
    raw = blocks(book.read("Figure " + target), "BCDEFG")
    ref = np.full((len(rec.columns), 2), np.nan)
    for (arm, line), indices in rec.indices.items():
        pair = ("BC", "DE", "FG")[ARMS.index(arm)]
        ref[indices, :] = np.array([raw[line, c] for c in pair]).T
    require(np.isfinite(ref).all(), "Published pair absent")
    v = rec.signal
    out = {}
    for name, lo, hi, col in (
        ("pre", 0, 256, 0),
        ("post_45", 255, 300, 1),
        ("post_256", 255, 511, 1),
    ):
        ok = abs(v[lo:hi].mean(0) - ref[:, col]) <= tolerance
        misses = [c for c, yes in zip(rec.columns, ok) if not yes]
        out[name] = {"matched": int(ok.sum()), "of": len(ok)}
        if len(misses) < 10:
            out[name]["unmatched"] = misses
    # Diagnostic search selected after observing the data, not a prespecified endpoint.
    prefix = np.vstack([np.zeros(len(rec.columns)), np.cumsum(v, 0)])
    best, intervals = -1, []
    for lo in range(200, 350):
        stops = np.arange(lo + 1, len(prefix))
        trial = (prefix[stops] - prefix[lo]) / (stops - lo)[:, None]
        hits = (abs(trial - ref[:, 1]) <= tolerance).sum(1)
        if hits.max() > best:
            best, intervals = hits.max(), []
        if hits.max() == best:
            intervals.extend([[int(lo), int(b)] for b in stops[hits == best]])
    out["best_post"] = {"n": int(best), "slices": intervals}
    return out


def overlap(f7, f9):
    require(np.array_equal(f7.time, f9.time), "Unequal time stamps")
    same, diff = 0, []
    for line in LINES:
        for a, b in zip(f7.indices["FUS", line], f9.indices["NT", line], strict=True):
            if np.array_equal(f7.signal[:, a], f9.signal[:, b], equal_nan=True):
                same += 1
            else:
                diff.append([f7.columns[a], f9.columns[b]])
    return {"identical": same, "different_7H_9F": diff}


def analyze(path):
    book = Workbook(path)
    panels = {tag: traces(book, tag) for tag in BLOCKS}
    muscle = panels["9F"]
    neurons = panels["9C"]
    return {
        "source": "fus",
        "unit": "F/F0 minus own pre-stimulus mean, traces nested in lines",
        "published": molecular(book),
        "same_values_across_panels": reused_measurements(book),
        "clock_sensitivity": clock_sensitivity(muscle),
        "traces": {k: observed(rec) for k, rec in panels.items()},
        "muscle_sh_minus_scr": contrasts(muscle),
        "muscle_sh_minus_NT": contrasts(muscle, comparator="NT"),
        "neuron_sh_minus_scr": contrasts(neurons),
        "healthy_OE_minus_NC": contrasts(panels["S12B"], "OE", "NC", ("HC-1", "HC-2", "HC-3")),
        "sensitivity": sensitivity(muscle),
        "cumulative_muscle": cumulative(muscle),
        "bins_s": {k: time_profile(panels[k]) for k in ("9C", "9F")},
        "window_audit": {
            "9F_vs_9G": audit_means(book, muscle, "9G"),
            "9C_vs_9D": audit_means(book, neurons, "9D"),
        },
        "overlap": overlap(panels["7H"], muscle),
    }


def expression(path):
    """Read the existing gene-level estimates, including non-significant and null entries."""
    book = Workbook(path)
    result = {}
    for sheet in book.sheets:
        if not sheet.startswith("DEG_MN_") and not sheet.endswith("_P525L_homoz"):
            continue
        rows = book.read(sheet)
        header = rows[2 if rows[2].get("A") == "gene" else 1]
        require(
            list(header.values())
            == ["gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"],
            "DEG header changed",
        )
        result[sheet] = {}
        for gene in ["SLITRK2", "FUS"]:
            found = [(r, row) for r, row in rows.items() if row.get("A") == gene]
            require(len(found) == 1, f"Gene {gene} is not unique")
            r, row = found[0]
            result[sheet][gene] = {"row": r, **{header[c]: row.get(c) for c in "BCDFG"}}
    return {"source": "expression", "reported_estimates": result}
