"""Changes within the displayed time windows, not assumed patient or animal recoveries."""

import numpy as np
from scipy.optimize import linear_sum_assignment

from junction.sources import Workbook, require


def bounds(baseline, tests):
    """Exact min/column-order/max counts with free relabelling of every follow-up.

    Each test compares an independent day against the *same* baseline rank.
    A failing match on any day disqualifies that baseline, so the minimum
    number passing all days is a rectangular assignment problem. For the
    maximum, test every proposed total K. At each unique baseline value v,
    selected prefixes must fit the observations <v for each '<' day. Selected
    suffixes must fit observations >v for each '>' day. These constraints
    suffice since the neighbourhoods on each day are nested. Reachable
    prefix counts form an integer interval even with ties.
    """
    tests = list(tests)
    b = np.asarray(baseline, float)
    require(
        b.ndim == 1 and b.size and np.isfinite(b).all() and tests, "Need complete rows"
    )
    v = np.array([a for a, s in tests], float)
    require(
        v.shape == (len(tests), len(b)) and np.isfinite(v).all(),
        "Unequal or missing values",
    )
    require(all(s in ("<", ">") for a, s in tests), "Unknown comparison")
    higher = np.array([s == ">" for a, s in tests])
    passed = np.where(
        higher[:, None, None],
        v[:, None, :] > b[None, :, None],
        v[:, None, :] < b[None, :, None],
    )
    same = int(np.diagonal(passed, axis1=1, axis2=2).all(axis=0).sum())
    costs = np.concatenate(list(passed), axis=1).astype(int)
    low = int(costs[linear_sum_assignment(costs)].sum())
    n = len(b)
    constraints = []
    for z, count in zip(*np.unique(b, return_counts=True)):
        suffix = int((v[higher] > z).sum(axis=1).min(initial=n))
        prefix = int((v[~higher] < z).sum(axis=1).min(initial=n))
        constraints.append((int(count), prefix, suffix))

    def can(k):
        lo = hi = 0
        for count, prefix, suffix in constraints:
            lo = max(lo, k - suffix)
            if lo > hi:
                return False
            hi = min(k, hi + count, prefix)
            if lo > hi:
                return False
        return lo <= k <= hi

    high = next(j for j in range(n, -1, -1) if can(j))
    require(low <= same <= high, "Inconsistent pairing check")
    return {"minimum": low, "column_order": same, "maximum": high}


def last_change(x):
    return np.array(
        [int(np.flatnonzero(np.r_[True, c[1:] != c[:-1]])[-1]) for c in x.T]
    )


def describe(x, days):
    last = last_change(x)
    series = {}
    for j, (day, r) in enumerate(zip(days, x)):
        delta = r - x[0]

        def sensitivity(mask, delta=delta):
            return {
                "n": int(mask.sum()),
                "change": float(delta[mask].mean()) if mask.any() else None,
            }

        repeated = last < len(x) - 1
        series[str(day)] = {
            "mean": float(r.mean()),
            "median": float(np.median(r)),
            "change": float(delta.mean()),
            "higher_by_column": int((delta > 0).sum()),
            "terminal_run_underway": int((repeated & (last <= j)).sum()),
            "omit_after_first": sensitivity(last >= j),
            "omit_entire_run": sensitivity(~repeated | (last > j)),
        }
    return {"n_columns": x.shape[1], "days": series}


def read(rows, start, panel, treated):
    # D:K or D:J, and AH:BF / AH:BJ. Derive column names from the first data day.
    columns = [
        k for k in rows[start] if (len(k) > 1 if treated else len(k) == 1 and k > "C")
    ]
    n = (25 if panel == "B" else 29) if treated else (8 if start == 4 else 7)

    def letter(i):
        return (chr(64 + i // 26) if i >= 26 else "") + chr(65 + i % 26)

    origin = 33 if treated else 3
    require(
        columns == [letter(i) for i in range(origin, origin + n)],
        "Unexpected numeric block",
    )
    dd = []
    vv = []
    for i in range(start, start + 9):
        row = rows.get(i, {})
        if "C" not in row:
            continue
        values = [row.get(k) for k in columns]
        if all(v is None for v in values):
            continue
        dd.append(int(row["C"]))
        vv.append(values)
    x = np.array(vv, float)
    require(
        np.isfinite(x).all() and np.all(np.diff(dd) == 10),
        "Unexpected missingness or age",
    )
    return dd, x


def compare(x, days, definition):
    b = x[days.index(definition[0])]
    return bounds(b, [(x[days.index(day)], sign) for day, sign in definition[1:]])


def analyze(path):
    w = Workbook(path)
    blocks = {}
    results = {}
    tests = {
        "B": {
            "85_below_105": [85, (105, ">")],
            "85_below_both_105_115": [85, (105, ">"), (115, ">")],
            "85_below_both_115_125": [85, (115, ">"), (125, ">")],
        },
        "C": {
            "105_below_115": [105, (115, ">")],
            "105_below_125": [105, (125, ">")],
            "115_lower_then_125_135_above_105": [
                105,
                (115, "<"),
                (125, ">"),
                (135, ">"),
            ],
            "125_lower_then_135_145_above_105": [
                105,
                (125, "<"),
                (135, ">"),
                (145, ">"),
            ],
        },
    }
    for p in "BC":
        rows = w.read("Figure 4" + p)
        require(
            rows[2]["B"] == "Rotarod" and rows[15]["B"] == "Four limbs Force",
            "Check panel labels",
        )
        out = {}
        results[p] = out
        for key, start in [("grip_g", 17), ("rotarod_s", 4)]:
            control, c = read(rows, start, p, False)
            days, x = read(rows, start, p, True)
            blocks[p, key] = (control, c, days, x)
            require(control[0] == days[0], "Different reference ages")
            gaps = {
                str(day): float(
                    (x[days.index(day)] - x[0]).mean() - (c[i] - c[0]).mean()
                )
                for i, day in enumerate(control)
            }
            out[key] = {
                "treated": describe(x, days),
                "comparator": describe(c, control),
                "difference_of_changes_from_first_day": gaps,
                "relabelling": {k: compare(x, days, v) for k, v in tests[p].items()},
            }
        # Exploratory aligned-column intersections only. No identifiers are assumed.
        g = blocks[p, "grip_g"][3]
        r = blocks[p, "rotarod_s"][3]
        a = blocks[p, "grip_g"][2]
        require(a[: len(r)] == blocks[p, "rotarod_s"][2], "Mismatched task days")
        pairs = {}
        for i in range(1, min(len(g), len(r)) - 1):

            def both(v, i=i):
                return (v[i] > v[0]) & (v[i + 1] > v[0])

            def confirmed(v, i=i, both=both):
                last = last_change(v)
                return both(v) & ((last > i + 1) | (last == len(v) - 1))

            pairs[f"{a[i]}_{a[i + 1]}"] = {
                "grip": int(both(g).sum()),
                "rod": int(both(r).sum()),
                "both": int((both(g) & both(r)).sum()),
                "both_excluding_terminal_runs": int(
                    (confirmed(g) & confirmed(r)).sum()
                ),
            }
        out["above_first_day_on_two_visits_by_column"] = pairs
        if p == "C":
            for j in [1, 2]:

                def reversal(v, j=j):
                    drop = v[j] < v[0]
                    partial = drop & (v[j + 1] > v[j]) & (v[j + 2] > v[j])
                    full = drop & (v[j + 1] > v[0]) & (v[j + 2] > v[0])
                    return drop, partial, full

                masks = [reversal(g), reversal(r)]
                out["drop_at_" + str(a[j]) + "_then_two_visits"] = {
                    k: {
                        "grip": int(u.sum()),
                        "rod": int(v.sum()),
                        "both": int((u & v).sum()),
                    }
                    for k, (u, v) in zip(
                        ("decline", "both_later_above_low", "both_later_above_start"),
                        zip(*masks),
                    )
                }
    shared = {}
    for task in ("grip_g", "rotarod_s"):
        d, x, *_ = blocks["B", task]
        e, y, *_ = blocks["C", task]
        shared[task] = [
            i for i in e if i in d and np.array_equal(x[d.index(i)], y[e.index(i)])
        ]
    return {
        "source": "Wan et al. 2026, Fig 4B/C, worksheet columns, not participant trajectories.",
        "panels": results,
        "pbs_days_with_identical_rows": shared,
    }
