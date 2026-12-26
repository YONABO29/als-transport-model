"""Output available across the recorded 178-event EDL files.

Reanalysis of E. Tremblay et al., doi:10.17632/tj888d7mt7.1 (CC BY 4.0).
Event order is from the files. The eight-then-ten pattern agrees with
the peak references of the separate spreadsheets. This uses no transfer
of a force calibration from a different file. Dimensions are ratios of
signals. No stimulation commands or treatment recommendations.
"""

from itertools import product

import numpy as np

from .rest import GROUPS, amplitude, files, require

ANCHORS = np.arange(7, 178, 10)
REGULAR = np.delete(np.arange(178), ANCHORS)


def blocks(x):
    """7 regular responses and then 17 groups of 9, in acquisition order."""
    require(x.shape == (178,), "Expected 178 observations")
    ordinary = x[REGULAR]
    return np.r_[ordinary[:7].mean(), ordinary[7:].reshape(17, 9).mean(axis=1)]


def measure(part, feature, base, width):
    a = part["values"]
    if feature == "area":
        # Signed integral over the complete sweep. The sampling interval is constant.
        return (a - np.median(a[:, :base], axis=1)[:, None]).sum(axis=1) * part["step"]
    require(feature in {"peak", "held"}, "Unknown metric")
    bins = round(0.100 / part["step"] / width) if feature == "held" else 1
    return amplitude(a, base, width, bins)


def ratio_profiles(parts, feature="peak", base=100, width=10):
    values = measure(parts[3], feature, base, width)
    require(values.min() > 0, "Nonpositive event integral or amplitude")
    ref = values[ANCHORS]
    ordinary = values[REGULAR]
    grouped = blocks(values)
    start = ref[0]
    result = {
        "fixed": 100 * grouped / start,
        "dynamic": 100 * grouped / ref,
        "anchor": 100 * ref / start,
        "own_opening": 100 * grouped / grouped[0],
    }
    if feature != "area":
        # Distinct record lengths rule out a full-sweep integral comparison here.
        for label, j in [("prior_A", 0), ("prior_B", 2)]:
            pre = measure(parts[j], feature, base, width)[0]
            require(pre > 0, "Nonpositive earlier reference")
            result[label] = 100 * grouped / pre
    event = 100 * ordinary / start
    outputs = {
        "first_7": np.mean(event[:7]),
        "next_9": np.mean(event[7:16]),
        "first_40": np.mean(event[:40]),
        "last_40": np.mean(event[-40:]),
        "last_9": np.mean(event[-9:]),
        "first_7_minus_last_9": np.mean(event[:7]) - np.mean(event[-9:]),
        "all_160": np.mean(event),
        "last_7_equal_count": np.mean(event[-7:]),
    }
    for threshold in [10, 20, 25, 30, 40, 50, 60, 70]:
        meets = event >= threshold
        outputs[f"count_ge_{threshold}"] = int(meets.sum())
        outputs[f"opening_run_ge_{threshold}"] = int(meets.cumprod().sum())
    return result, outputs


def compare(values):
    arrays = {
        g: np.array([a for (group, _), a in values.items() if group == g])
        for g in GROUPS
    }
    diff = arrays["treated"][:, None] - arrays["vehicle"][None, :]
    med = {g: np.median(a, axis=0) for g, a in arrays.items()}
    return {
        "medians": {g: np.round(v, 4).tolist() for g, v in med.items()},
        "median_difference": np.round(med["treated"] - med["vehicle"], 4).tolist(),
        "treated_greater": (diff > 0).sum(axis=(0, 1)).tolist(),
        "ties": (diff == 0).sum(axis=(0, 1)).tolist(),
        "pair_count": int(np.prod(diff.shape[:2])),
    }


def summarize(records, feature, base=100, width=10):
    scored = {
        k: ratio_profiles(parts, feature, base, width) for k, parts in records.items()
    }
    first = next(iter(scored.values()))
    return {
        name: {m: compare({k: s[i][m] for k, s in scored.items()}) for m in first[i]}
        for i, name in enumerate(["profiles", "events"])
    }


def analyze(path):
    records = files(path)
    profiles = {
        method: summarize(records, method) for method in ("peak", "held", "area")
    }
    gaps = [np.diff(r[3]["starts"]) for r in records.values()]
    early_late = []
    sensitivity = []
    for base, width, feature in product(
        (50, 100, 160), (5, 10, 20), ("peak", "held", "area")
    ):
        if feature == "area" and width != 10:
            continue
        s = summarize(records, feature, base, width)
        sensitivity.append(
            [
                s["events"][k]["treated_greater"]
                for k in (
                    "first_7",
                    "last_9",
                    "first_40",
                    "last_40",
                    "all_160",
                    "count_ge_50",
                )
            ]
        )
        for ref in ("fixed", "prior_A", "prior_B"):
            if ref not in s["profiles"]:
                continue
            p = s["profiles"][ref]
            early_late.append(
                [
                    p["treated_greater"][0],
                    p["treated_greater"][-1],
                    p["median_difference"][0],
                    p["median_difference"][-1],
                ]
            )

    def ranges(rows):
        x = np.array(rows)
        return np.column_stack([x.min(0), x.max(0)]).tolist()

    valid = {
        k: parts
        for k, parts in records.items()
        if np.max(np.diff(parts[3]["starts"])) < 1.5
    }
    main = {k: ratio_profiles(parts) for k, parts in records.items()}
    loo = [
        compare({k: s[0]["fixed"] for k, s in main.items() if k != skip})[
            "median_difference"
        ]
        for skip in main
        if skip[0] != "wt"
    ]
    return {
        "dataset": "10.17632/tj888d7mt7.1",
        "meaning": "Within-file relative signals, not force, work or voluntary repetitions.",
        "observed": {
            "folders": len(records),
            "by_group": {g: sum(k[0] == g for k in records) for g in GROUPS},
            "ordinary_per_file": len(REGULAR),
            "anchor_per_file": len(ANCHORS),
            "anchor_positions_one_based": (ANCHORS + 1).tolist(),
            "shortest_and_longest_intervals_s": [
                float(np.min(gaps)),
                float(np.max(gaps)),
            ],
            "any_interval_ge_1_5s": sum(int(np.max(g) >= 1.5) for g in gaps),
            "without_long_intervals_by_group": {
                g: sum(k[0] == g for k in valid) for g in GROUPS
            },
        },
        "measures": profiles,
        "sensitivity": {
            "fixed_settings": len(sensitivity),
            "fixed_greater_ranges_first7_last9_first40_last40_all160_ge50": ranges(
                sensitivity
            ),
            "settings_including_earlier_references": len(early_late),
            "greater_first_last_difference_first_last_ranges": ranges(early_late),
            "first_difference_greater_than_last": sum(
                int(x[2] > x[3]) for x in early_late
            ),
            "without_any_interval_ge_1_5s": summarize(valid, "peak")["profiles"][
                "fixed"
            ],
            "leave_one_treated_or_vehicle_out_difference_ranges": ranges(loo),
        },
    }
