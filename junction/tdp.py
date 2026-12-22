"""Three experimental levels in distinct systems. No effect is pooled across studies."""

from math import isclose
from statistics import mean, median

from .sources import Workbook, require


def distribution(v):
    return {"n": len(v), "mean": mean(v), "median": median(v)}


def threshold_comparison(a, b):
    """Compare empirical survival functions at pooled observations below the maximum."""
    cutoffs = sorted(set(a) | set(b))[:-1]
    gaps = [sum(x > t for x in a) * len(b) - sum(x > t for x in b) * len(a) for t in cutoffs]
    return {
        "thresholds": len(gaps),
        "higher": sum(x > 0 for x in gaps),
        "lower": sum(x < 0 for x in gaps),
    }


def translation(rows):
    # Altman 3h. Each trial has four groups. Axons do not identify independent donors.
    groups = ("control", "C9", "control_pep", "C9_pep")
    trials = []
    for cols in ("CDEF", "HIJK", "MNOP"):
        require(rows[6][cols[1]] == "C9ORF72", "3h group layout")
        arms = {
            k: [r[c] for i, r in rows.items() if i >= 7 and c in r] for k, c in zip(groups, cols)
        }
        require(min(min(v) for v in arms.values()) >= 0, "Unexpected negative density")
        a, b = sorted(arms["C9_pep"]), sorted(arms["C9"])
        trials.append(
            {
                "columns": cols,
                "density": {
                    k: {**distribution(v), "nonzero": len(v) - v.count(0)} for k, v in arms.items()
                },
                "C9_nonzero_diff_pp": 100 * (b.count(0) / len(b) - a.count(0) / len(a)),
                "change_minus_control_change": mean(a)
                - mean(b)
                - mean(arms["control_pep"])
                + mean(arms["control"]),
                "all": threshold_comparison(a, b),
                "drop_largest_pep_and_smallest_C9": threshold_comparison(a[:-1], b[1:]),
                "positive_only": threshold_comparison([x for x in a if x], [x for x in b if x]),
            }
        )
    return {
        "unit": "OPP puncta per micrometre",
        "trials": trials,
        "trial_balanced": {k: mean(t["density"][k]["mean"] for t in trials) for k in groups},
        "nonzero_diff_pp": mean(t["C9_nonzero_diff_pp"] for t in trials),
    }


def contraction(rows):
    # Altman 8f. Aggregate raw fields within each chamber BEFORE computing fractions.
    data, rates = {}, {}
    for label, group, count, moving, check in [
        ("control", "D", "E", "F", "Z"),
        ("TDP", "I", "J", "K", "Y"),
        ("TDP_pep", "N", "O", "P", "AA"),
    ]:
        totals = {}
        for i, row in rows.items():
            if i < 6 or count not in row:
                continue
            if group in row:
                name = row[group]
                require(name not in totals, "Duplicate chamber")
                totals[name] = [0, 0]
            require(0 <= row[moving] <= row[count], "Invalid counts")
            totals[name][0] += int(row[moving])
            totals[name][1] += int(row[count])
        values = []
        for i, (name, (a, b)) in enumerate(totals.items(), 6):
            value = 100 * a / b
            require(
                name == rows[i]["X"] and isclose(value, rows[i][check], abs_tol=5e-6),
                "8f chamber summary mismatch",
            )
            values.append(value)
        rates[label] = values
        moving_n, counted_n = map(sum, zip(*totals.values()))
        data[label] = {
            **distribution(values),
            "moving": moving_n,
            "counted": counted_n,
            "pooled_pct": 100 * moving_n / counted_n,
        }
    a, b = rates["TDP_pep"], rates["TDP"]
    drops = [
        mean(a[:i] + a[i + 1 :]) - mean(b[:j] + b[j + 1 :])
        for i in range(len(a))
        for j in range(len(b))
    ]
    return {
        "unit": "contracting muscles (%) per chamber",
        "arms": data,
        "change_pp": mean(a) - mean(b),
        "drop_one_each": [min(drops), max(drops)],
        "pooled_change_pp": data["TDP_pep"]["pooled_pct"] - data["TDP"]["pooled_pct"],
        "vs_disease": threshold_comparison(a, b),
        "vs_control": threshold_comparison(a, rates["control"]),
    }


def local(path):
    book = Workbook(path)
    return {
        "source": "local",
        "human_C9_3h": translation(book.read("3h")),
        "mouse_TDP_8f": contraction(book.read("8f")),
    }


def synapse(path, key):
    """Keuss et al. spinal motor neurons. These are autapses and not muscle readouts."""
    sheet, unit = ("4d", "nA") if key == "evoked" else ("ED 10g", "Hz")
    rows = Workbook(path).read(sheet)
    require(
        rows[3]["C"] == "Control"
        and rows[3]["B"] == "TDP-43 KD"
        and rows[3]["D"].startswith("TDP-43 KD +"),
        "Unexpected treatment headers",
    )
    starts = [i for i, row in rows.items() if str(row.get("A")).startswith("Batch ")]
    require(len(starts) == 3, "Expected three differentiations")
    batches = []
    labels = ("control", "depleted", "corrected")
    for start, end in zip(starts, starts[1:] + [max(rows) + 1]):
        arms = {
            k: [row[c] for i, row in rows.items() if start <= i < end and c in row]
            for k, c in zip(labels, "CBD")
        }
        a, b = arms["corrected"], arms["depleted"]
        batches.append(
            {
                "rows": [start, end - 1],
                "arms": {k: distribution(v) for k, v in arms.items()},
                "mean_difference": mean(a) - mean(b),
                "median_difference": median(a) - median(b),
                "omit_largest_in_both": mean(sorted(a)[:-1]) - mean(sorted(b)[:-1]),
            }
        )
    return {
        "source": key,
        "sheet": sheet,
        "unit": unit,
        "batches": batches,
        "equal_batch_means": {k: mean(v["arms"][k]["mean"] for v in batches) for k in labels},
    }
