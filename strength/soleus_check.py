"""Cross-check EDL and SOL labels in Tremblay et al. 10.1016/j.isci.2026.115565.

Inputs by E. Tremblay et al., 10.17632/tj888d7mt7.1 and 10.17632/4csgm6z25y.1.
CC BY 4.0 https://creativecommons.org/licenses/by/4.0/
Recomputed counts and conditional contrasts. No reassignment of source rows.
"""

import re
from zipfile import ZipFile

from junction.sources import Workbook
from strength import force_order, soleus, timing, tremblay
from strength.tremblay import require

TOL = 0.0001


def counts(info, nerve, direct, ratios, panel_i, cells):
    """Report discrepancies, never infer the counts used in the original models."""
    s = Workbook(info).read("Feuil1")

    def n(source):
        return int(re.search(r"N\s*=\s*(\d+)", source)[1])

    def compare(tab, stats):
        return {"support": tab, "statistical_information": stats}

    out = {}
    for r, label, measure, cols in [(23, "4b", nerve, "PQ"), (24, "4c", direct, "PQ")]:
        require(s[r]["C"] == label, "Statistical notes changed")
        out[label] = compare(
            [len(measure[k]) for k in ("treated", "vehicle")],
            [n(s[r][c]) for c in cols],
        )
    require(s[26]["C"] == "4d" and s[28]["C"] == "4i", "Statistical notes changed")
    out["4d"] = compare(
        [int(ratios[c + "22"]) for c in "ED"],
        [int(i) for i in re.findall(r"N\s*=\s*(\d+)", s[26]["D"])],
    )
    out["4i"] = compare(
        [sum(a == k for a, _ in panel_i) for k in ("treated", "vehicle")],
        [n(s[28][c]) for c in "LM"],
    )
    for row, label, key in ((36, "5c", "nerve"), (37, "5d", "direct")):
        require(s[row]["C"] == label, "Statistical notes changed")
        out[label] = compare(
            [
                len(cells[key][arm + "_" + t])
                for arm in ("treated", "vehicle")
                for t in ("p520", "end")
            ],
            [n(s[row][c]) for c in "JKLM"],
        )
    return {
        "order": "4b/4c/4d/4i treated, vehicle (4i labels, not available n by row). 5c/5d treated P520, treated end, vehicle P520, vehicle end.",
        "panels": out,
    }


def age_labels(recs):
    ages = [row["age"] for row in recs.values()]
    written = [
        (k, row["inside_label"])
        for k, row in recs.items()
        if row["inside_label"] is not None
    ]
    return {
        "left_in_filename": len(recs),
        "min_max_P_label": [min(ages), max(ages)],
        "A1_with_label": len(written),
        "A1_differs_from_filename": sum(x != y for x, y in written),
    }


def agreement(nerve, direct, edl, early, late, cells):
    """Compare fixed published rows with the mN columns cached in individual books."""
    results = {}
    for k, r in edl.items():
        arm = r["arm"]
        results[k] = sum(
            abs(x - a) <= TOL and abs(y - b) <= TOL
            for x, y, a, b in zip(
                nerve[arm][k][:11],
                direct[arm][k][:11],
                r["nerve"],
                r["direct"],
                strict=True,
            )
        )
    same = set()
    overlaps = set()
    for k, r in (early | late).items():
        arm = r["arm"]
        if k in direct[arm]:
            overlaps.add(k)
            if all(
                abs(x - y) <= TOL
                for x, y in zip(direct[arm][k][:11], r["direct"], strict=True)
            ):
                same.add(k)

    def delta(keep):
        table = tremblay.contrast(nerve, direct, 11, keep)
        return {
            "n": {g: table["nerve_mN"][g]["n"] for g in soleus.ARMS},
            "treated_minus_vehicle": {
                k: r["treated_minus_vehicle"] for k, r in table.items()
            },
        }

    return {
        "edl_first_11_both_routes_rows_by_book": {
            str(i): list(results.values()).count(i)
            for i in sorted(set(results.values()))
        },
        "4C_shared_with_soleus_by_number_and_arm": len(overlaps),
        "4C_all_eleven_match_soleus_direct": len(same),
        "also_in_4B": len(same & edl.keys()),
        "4BC_all_11_agree_with_edl": delta({k for k, n in results.items() if n == 11}),
        "4BC_at_least_10_agree_with_edl": delta(
            {k for k, n in results.items() if n >= 10}
        ),
        "4BC_drop_direct_overlap_with_soleus": delta(edl.keys() - same),
        "force_order": force_order.analyze(
            nerve, direct, edl, early, cells, results, edl.keys() - same, TOL
        ),
    }


def stage_coverage(early, late, cells):
    """Count numerical agreements between files and unlabeled columns, not matches of animals."""

    def count(stage, source, g):
        rows = {k: r for k, r in source.items() if r["arm"] == g}
        sets = []
        for channel in soleus.ROUTES:
            target = cells[channel][g + "_" + stage]
            sets.append(
                {
                    k
                    for k, r in rows.items()
                    if any(abs(r[channel][8] - v) <= TOL for v in target)
                }
            )
        return {
            "files": len(rows),
            "nerve": len(sets[0]),
            "direct": len(sets[1]),
            "both": len(sets[0] & sets[1]),
        }

    return {
        label: {g: count(stage, source, g) for g in soleus.ARMS}
        for label, stage, source in [
            ("S6_vs_p520", "p520", early),
            ("5_vs_end", "end", late),
            ("5_vs_p520", "p520", late),
        ]
    }


def analyze(path4, path5, paths6, statistics):
    """Call source() to pin archive and statistics workbook before this check."""
    nerve, direct, ratios, axis = tremblay.tables(tremblay.workbook(path4, 4))
    require(tuple(axis[:11]) == soleus.BAND, "Check shared frequency band")
    _, _, panels, _ = timing.read(path4)
    with ZipFile(path4) as z:
        edl = soleus.books(z, 4)
    with ZipFile(path5) as z:
        late = soleus.books(z, 5)
        cells = soleus.stage_cells(soleus.supporting(z))
    with ZipFile(paths6) as z:
        early = soleus.books(z, "S6")
    require(not early.keys() & late.keys(), "Overlapping SOL labels")
    require(len(early) == 13 and len(late) == len(edl) == 14, "Unexpected file counts")
    shared = early.keys() & edl.keys()
    require(all(early[k]["arm"] == edl[k]["arm"] for k in shared), "Arm mismatch")
    diff = [abs(early[k]["age"] - edl[k]["age"]) for k in shared]
    return {
        "sources": ["10.17632/tj888d7mt7.1", "10.17632/4csgm6z25y.1"],
        "caution": "File names are provisional, including P numbers and left-side labels. Exact numerical agreement to the stated tolerance does not establish identity or a cause of overlap.",
        "absolute_tolerance_mN": TOL,
        "count_audit": counts(statistics, nerve, direct, ratios, panels["4I"], cells),
        "file_labels": {
            k: age_labels(r) for k, r in [("4", edl), ("5", late), ("S6", early)]
        },
        "4_and_S6": {
            "same_label": len(shared),
            "different_P_number": sum(x != 0 for x in diff),
            "largest_absolute_difference": max(diff),
        },
        "5_and_S6_same_label": len(early.keys() & late.keys()),
        "force_sensitivity": agreement(nerve, direct, edl, early, late, cells),
        "80Hz_files_vs_5C_5D": stage_coverage(early, late, cells),
    }
