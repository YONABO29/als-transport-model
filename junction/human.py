"""Missing measurements in single postmortem spinal motor neurons.

Only group summaries are returned. Coverage refers to recorded protein rows,
not cell quality, patient function or a disease stage.
"""

from collections import Counter
from statistics import mean, median

from .sources import Workbook, require

TARGETS = {"SLC5A7": "Q9GZV3", "CHAT": "P28329", "STMN2": "Q93045"}


def block(cols, donors, first, second):
    """A blank counts toward missingness. It never enters an intensity ratio."""
    paired = [c for c in cols if c in first and c in second]
    return {
        "cells": len(cols),
        "donors": len({donors[c] for c in cols}),
        "CHT": sum(c in first for c in cols),
        "ChAT": sum(c in second for c in cols),
        "both": len(paired),
        "both_donors": len({donors[c] for c in paired}),
        "conditional_median_signal_ratio": (
            median(first[c] / second[c] for c in paired) if paired else None
        ),
    }


def summarize(cols, donors, targets, depth):
    first, second = targets["SLC5A7"], targets["CHAT"]
    full = block(cols, donors, first, second)
    full["STMN2"] = sum(c in targets["STMN2"] for c in cols)
    full["mean_other_recorded_rows"] = mean(depth[c] for c in cols)
    by_depth = {}
    for lo in (0, 1000, 1500, 2000, 2500):
        hi = {0: 1000, 2500: float("inf")}.get(lo, lo + 500)
        selected = [c for c in cols if lo <= depth[c] < hi]
        by_depth[str(lo)] = block(selected, donors, first, second)
    require(sum(x["cells"] for x in by_depth.values()) == full["cells"], "Lost cells")
    return {"all": full, "by_other_recorded_rows_lower_inclusive": by_depth}


def analyze(matrix, comparison, slopes):
    s = Workbook(matrix).read("HCMP_1unique_NormAbund")
    t = Workbook(comparison).read("FoldChange_TDP43pseudotime")
    require(s[5]["C"] == "Donor_ID" and s[6]["C"] == "Donor_Diagnosis", "S2 header")
    cols = [c for c, x in s[7].items() if x == "NormAbund"]
    require(Counter(s[6][c] for c in cols) == {"CTL": 25, "ALS": 75}, "S2 cell columns")
    require([t[7][c] for c in "DEF"] == ["P_value", "B-H Sig", "Log2(FC)"], "S5 header")
    proteins = [r for i, r in s.items() if i >= 8]
    require(len(proteins) == 3368, "S2 rows")
    targets = {}
    contrast = {}
    for gene, uid in TARGETS.items():
        (row,) = (r for r in proteins if r["A"] == uid)
        require(row["C"] == gene, "Unexpected S2 gene")
        targets[gene] = row
        (c,) = (r for r in t.values() if r.get("A") == uid)
        require(c["E"] in ("1", "0"), "S5 flag")
        contrast[gene] = {"log2_FC": c["F"], "p_value": c["D"], "BH_sig_as_listed": c["E"] == "1"}
    groups = {g: [c for c in cols if s[6][c] == g] for g in ("CTL", "ALS")}
    depth = Counter()
    ctl_cht = sum(c in targets["SLC5A7"] for c in groups["CTL"])
    als_cht = sum(c in targets["SLC5A7"] for c in groups["ALS"])
    peers = []
    for row in proteins:
        present = {c for c in cols if c in row}
        require(all(isinstance(row[c], float) and row[c] > 0 for c in present), "S2 invalid value")
        if row["A"] not in (TARGETS["SLC5A7"], TARGETS["CHAT"]):
            depth.update(present)
        if row["A"] != TARGETS["SLC5A7"] and sum(c in row for c in groups["CTL"]) == ctl_cht:
            peers.append(sum(c in row for c in groups["ALS"]))
    return {
        "input_proteins": len(proteins),
        "measurement_coverage": {g: summarize(cc, s[5], targets, depth) for g, cc in groups.items()},
        "other_rows_with_same_CTL_count": {
            "n": len(peers),
            "median_ALS": median(peers),
            "fewer_ALS_than_CHT": sum(n < als_cht for n in peers),
            "same_ALS_as_CHT": sum(n == als_cht for n in peers),
        },
        "published_ALS_vs_CTL": contrast,
        "separate_iPSC_slope_screen": slope_screen(slopes),
    }


def slope_screen(workbook):
    """Recreate overlap of the published, already filtered contrast lists."""
    rows = Workbook(workbook).read("ALSFRS-R Slope")
    require(
        [rows[2][c] for c in "AFK"] == ["neg_vs_control", "pos_vs_control", "neg_vs_pos"],
        "Slope labels",
    )
    fast, slow, between = [{r[c] for i, r in rows.items() if i > 3 and c in r} for c in "AFK"]
    selected = between & (fast | slow)
    (marker,) = (r for i, r in rows.items() if i > 3 and r.get("L") == "SLC5A7")
    uid = marker["K"]
    require(uid == "ENSG00000115665", "Slope screen ID")
    return {
        "fast_control": len(fast),
        "slow_control": len(slow),
        "fast_slow": len(between),
        "shared_control": len(fast & slow),
        "prognostic_overlap": len(selected),
        "SLC5A7": {
            "in_fast_control": uid in fast,
            "in_slow_control": uid in slow,
            "in_prognostic_overlap": uid in selected,
            "neg_vs_pos_log2_FC": marker["M"],
            "p_val_as_listed": marker["N"],
            "larger_abs_in_fast_slow": sum(
                abs(r["M"]) > abs(marker["M"]) for i, r in rows.items() if i > 3 and "K" in r
            ),
        },
    }
