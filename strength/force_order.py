"""Check ordering of absolute forces in two columns, no fitted ratios.

Independent descriptive analysis of E. Tremblay et al., v1, CC BY 4.0.
doi:10.17632/tj888d7mt7.1 and doi:10.17632/4csgm6z25y.1.
No row or file identifier output. One datum per route and animal in a band.
"""

from itertools import combinations, permutations, product
from statistics import mean

from .tremblay import number, require


def disjoint(mask):
    """Range over complete one-to-one matches of the smaller to the larger group."""
    require(mask and mask[0], "Empty arm")
    require(len({len(r) for r in mask}) == 1, "Ragged pair matrix")
    if len(mask) > len(mask[0]):
        mask = list(zip(*mask, strict=True))
    n, m = len(mask), len(mask[0])
    require(m <= 8, "Check cohort size before exhaustive enumeration")
    counts = [
        sum(row[j] for row, j in zip(mask, cols, strict=True))
        for cols in permutations(range(m), n)
    ]
    return {
        "pairs_per_match": n,
        "matches": len(counts),
        "matches_with_none": counts.count(0),
        "min": min(counts),
        "max": max(counts),
    }


def count_reversals(treated, vehicle, radius):
    """If each route mean can move by r, gaps above 2*r retain their sign."""
    require(radius >= 0, "Radius must be nonnegative")

    # Each endpoint is a separate quantity. Do not subtract unitless fractions.
    def directed(a, b):
        return [[u - v > 2 * radius and q - p > 2 * radius for v, q in b] for u, p in a]

    def direct_count(a, b):
        return sum(q - p > 2 * radius for (_, p), (_, q) in product(a, b))

    t = directed(treated, vehicle)
    v = directed(vehicle, treated)
    return {
        "treated_lower_direct": direct_count(treated, vehicle),
        "treated_lower_direct_higher_nerve": sum(map(sum, t)),
        "vehicle_lower_direct": direct_count(vehicle, treated),
        "vehicle_lower_direct_higher_nerve": sum(map(sum, v)),
        "non_reuse_treated_lower_direct_higher_nerve": disjoint(t),
        "non_reuse_vehicle_lower_direct_higher_nerve": disjoint(v),
    }


def arm_pairs(arms, sensitivity=True):
    def internal(arm):
        return sum((u - v) * (p - q) < 0 for (u, p), (v, q) in combinations(arm, 2))

    treated, vehicle = arms["treated"], arms["vehicle"]
    a, b = len(treated), len(vehicle)
    return {
        "treated": a,
        "vehicle": b,
        "between": a * b,
        "within_arm_reversals": {g: internal(obs) for g, obs in arms.items()},
        "within_arm_pairs": {"treated": a * (a - 1) // 2, "vehicle": b * (b - 1) // 2},
        "by_mean_allowance_mN": {
            str(r): count_reversals(treated, vehicle, r)
            for r in ([0, 1, 2, 5, 10] if sensitivity else [0])
        },
    }


def across_muscles(edl, early, cells, agreement, tol):
    """Cross-sectional gap contrast. A matching label cannot prove identity."""
    common = sorted(edl.keys() & early.keys())
    same_day = [k for k in common if edl[k]["age"] == early[k]["age"]]
    label = [k for k in same_day if early[k]["inside_label"] == k]
    aligned = [k for k in label if agreement[k] == 11]
    stage = [k for k in aligned if 515 <= edl[k]["age"] <= 535]

    def column_check(k):
        rec = early[k]
        return all(
            any(
                abs(rec[t][8] - value) <= tol
                for value in cells[t][rec["arm"] + "_p520"]
            )
            for t in ("nerve", "direct")
        )

    def contrast(keys):
        def gap(r):
            return mean(r["direct"]) - mean(r["nerve"])

        out = {}
        for g in ("treated", "vehicle"):
            v = [gap(edl[k]) - gap(early[k]) for k in keys if edl[k]["arm"] == g]
            out[g] = {"n": len(v), "mean_mN": number(mean(v)) if v else None}
        return out

    return {
        "same_arm_and_filename_number": contrast(common),
        "also_equal_age_label": contrast(same_day),
        "also_s6_internal_label_matches": contrast(label),
        "also_edl_agrees_both_routes_all_11": contrast(aligned),
        "also_age_label_inside_515_535": contrast(stage),
        "also_s6_both_rows_found_in_80Hz_columns": contrast(
            [k for k in stage if column_check(k)]
        ),
    }


def analyze(nerve, direct, edl, early, cells, agreement, not_shared, tol):
    def tabulated(rows, keep):
        return arm_pairs(
            {
                g: [
                    (mean(v[:rows]), mean(direct[g][k][:rows]))
                    for k, v in records.items()
                    if k in keep
                ]
                for g, records in nerve.items()
            }
        )

    def records(books):
        return arm_pairs(
            {
                g: [
                    (mean(v["nerve"]), mean(v["direct"]))
                    for v in books.values()
                    if v["arm"] == g
                ]
                for g in ("treated", "vehicle")
            },
            sensitivity=False,
        )

    require(set(agreement) == set(edl) == set().union(*nerve.values()), "EDL rows")
    return {
        "note": (
            "All comparisons are descriptive, not independent replicates or treatment "
            "effects. Allowances per route mean are illustrative. Cross-muscle contrasts "
            "subtract the SOL direct-minus-nerve gap from the EDL gap using individual "
            "analysis workbooks. Identity and recording date are not established."
        ),
        "first_11": tabulated(11, agreement),
        "first_10": tabulated(10, agreement),
        "all_18": tabulated(18, agreement),
        "at_least_10_of_11": tabulated(
            11, {k for k, v in agreement.items() if v >= 10}
        ),
        "all_11_match": tabulated(11, {k for k, v in agreement.items() if v == 11}),
        "omit_direct_overlap": tabulated(11, not_shared),
        "edl_individual_books": records(edl),
        "sol_s6_individual_books": records(early),
        "same_label_gap_edl_minus_sol": across_muscles(
            edl, early, cells, agreement, tol
        ),
    }
