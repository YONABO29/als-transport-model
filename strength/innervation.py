"""Do published muscle and innervation labels support an individual association?

Tremblay et al., iScience, doi:10.1016/j.isci.2026.115565.
Supporting data by E. Tremblay et al., Mendeley Data, version 1, CC BY 4.0:
https://doi.org/10.17632/tj888d7mt7.1 and https://doi.org/10.17632/kzmcprftmr.1
https://creativecommons.org/licenses/by/4.0/
Changes: aggregate identifier audit, rank associations and within-group rematching.
Run: python -m strength --task innervation --download
No human data, individual values, image extraction or formula execution.
"""

import hashlib
import statistics
from collections import Counter
from io import BytesIO
from itertools import permutations, product
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BOOK_4 = "Figure 4/Supporting Data Values Figure 4.xlsx"
HASH_4 = "9fb2b86a026c07e539424c4c8ab4a72cac18619df9ce3bf7c3883adbde99512e"
HASH_6 = "58afee44f7e62f0bcf72451eb34711db8011430de458e3ac278ea44adb553726"
GROUPS = ("vehicle", "treated")
FORCE = ("nerve_mN", "direct_mN", "mean_row_ratio_pct", "4D_as_tabulated_pct")
MEAN = statistics.mean


def Q(x):
    return round(float(x), 6)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checked_book(data, expected, wanted):
    """Read only named sheets from two byte-pinned workbooks using cached values."""
    require(hashlib.sha256(data).hexdigest() == expected, "Workbook changed")
    with ZipFile(BytesIO(data)) as z:
        require(
            sum(i.file_size for i in z.infolist()) <= 2_000_000, "Unexpected XML size"
        )

        def xml(name):
            raw = z.read("xl/" + name)
            require(
                b"<!DOCTYPE" not in raw and b"<!ENTITY" not in raw, "Unexpected XML"
            )
            return ET.fromstring(raw)

        texts = ["".join(x.itertext()) for x in xml("sharedStrings.xml")]
        parts = {x.get("Id"): x.get("Target") for x in xml("_rels/workbook.xml.rels")}
        rid = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
        names = {
            s.get("name"): parts[s.get(rid)]
            for s in xml("workbook.xml").findall(".//{*}sheet")
        }
        result = {}
        for name in wanted:
            vals = {}
            for cell in xml(names[name]).findall(".//{*}c"):
                raw = cell.findtext("{*}v")
                if not raw:
                    continue
                t = cell.get("t", "n")
                if t == "s":
                    vals[cell.get("r")] = texts[int(raw)].strip()
                elif t == "n":
                    vals[cell.get("r")] = float(raw)
            result[name] = vals
        return result


def read_sources(zip4, xlsx6):
    require(Path(zip4).stat().st_size == 65176771, "Unexpected archive size")
    require(Path(xlsx6).stat().st_size == 178080, "Unexpected Figure 6 file size")
    with ZipFile(zip4) as z:
        require(z.getinfo(BOOK_4).file_size == 63945, "Unexpected member")
        w4 = checked_book(z.read(BOOK_4), HASH_4, ["4B", "4C", "4D"])
    w6 = checked_book(
        Path(xlsx6).read_bytes(),
        HASH_6,
        ["DARI EDL", "VEHICLE EDL", "Data6B", "Data6E"],
    )
    return w4, w6


def blocks(sheet, header, columns, rows):
    values = {}
    for group, cols in zip(GROUPS, columns, strict=True):
        for col in cols:
            raw = sheet[f"{col}{header}"]
            key = int(raw)
            require(
                key == raw and key not in values, "Duplicate or invalid animal label"
            )
            values[key] = (group, [sheet[f"{col}{r}"] for r in rows])
    return values


def rank(v):
    ordered = sorted(v)
    require(
        len(ordered) == len(set(v)) and len(v) >= 2,
        "Unexpected ties or too few animals",
    )
    return [ordered.index(x) for x in v]


def rho_numerator(a, b):
    # Both are zero-based rank vectors without ties. Spearman's coefficient
    # has common denominator n*(n^2-1), so permutation comparisons are exact.
    n = len(a)
    return n * (n * n - 1) - 6 * sum((i - j) ** 2 for i, j in zip(a, b, strict=True))


def compare(x, y, split):
    """All remappings of one endpoint that preserve treatment labels."""
    n = len(x)
    a, b = rank(x), rank(y)
    denom = n * (n * n - 1)
    obs = rho_numerator(a, b)
    null, deranged = [], []
    for v, t in product(permutations(a[:split]), permutations(a[split:])):
        scores = v + t
        value = rho_numerator(scores, b)
        null.append(value)
        # Rank values are unique. A different rank means a different animal.
        if all(i != j for i, j in zip(a, scores, strict=True)):
            deranged.append(value)

    def within(u, v):
        k = len(u)
        return Q(rho_numerator(rank(u), rank(v)) / (k * (k * k - 1))) if k > 1 else None

    return {
        "rho": Q(obs / denom),
        "vehicle_rho": within(x[:split], y[:split]),
        "treated_rho": within(x[split:], y[split:]),
        "assignments_including_observed": len(null),
        "assignment_min_mean_max_rho": [Q(f(null) / denom) for f in (min, MEAN, max)],
        "positive_assignments": sum(r > 0 for r in null),
        "at_least_observed_assignments": sum(r >= obs for r in null),
        "fully_mismatched": {
            "assignments": len(deranged),
            "min_mean_max_rho": (
                [Q(f(deranged) / denom) for f in (min, MEAN, max)] if deranged else None
            ),
            "positive": sum(r > 0 for r in deranged),
            "at_least_observed": sum(r >= obs for r in deranged),
        },
    }


def side_counts(sheet, key, first, last):
    # Column F is denervation. 'Non' denotes full innervation.
    cnt = Counter()
    for row in range(first, last + 1):
        label = sheet.get(f"A{row}", "")
        status = str(sheet.get(f"F{row}", "")).lower()
        if not str(label).startswith(str(key) + "-") or not status:
            continue
        side = label.split("-")[1]
        require(side in ("D", "G"), "Unknown side label")
        require(
            status in ("non", "complete", "partielle", "partiellef"), "Unknown class"
        )
        cnt[side] += 1
        cnt[side + "full"] += status == "non"
    return cnt


def analyze(zip4, xlsx6):
    a, h = read_sources(zip4, xlsx6)
    r4b, r4c = range(8, 43, 2), range(10, 45, 2)
    axis = [a["4B"][f"B{i}"] for i in r4b]
    require(axis == [a["4C"][f"C{i}"] for i in r4c], "Mismatched rows")
    sel = [i for i, x in enumerate(axis) if 5 <= x <= 100]
    require(len(sel) == 11, "Unexpected number of source rows")
    n = blocks(a["4B"], 5, ("CDEFGHI", "KLMNOPQ"), r4b)
    m = blocks(a["4C"], 7, ("DEFGHIJK", "NOPQRSTU"), r4c)
    full = blocks(h["Data6B"], 4, ("CDEFGH", "JKLMNP"), (6, 7, 8))
    sprout = blocks(h["Data6E"], 4, ("CDEFGH", "KLMNOP"), (6, 7, 8))
    require(n.keys() <= m.keys() and full.keys() == sprout.keys(), "ID sets changed")
    for key in set(n) | set(m) | set(full):
        groups = {s[key][0] for s in (n, m, full, sprout) if key in s}
        require(len(groups) == 1, "Treatment label mismatch")
    for key in full:
        require(
            abs(sum(full[key][1]) - 100) <= 0.011, "Unexpected innervation percentage"
        )
    reported = {}
    for r in range(5, 20):
        key = int(a["4D"][f"C{r}"])
        col = "D" if m[key][0] == "vehicle" else "E"
        reported[key] = a["4D"][f"{col}{r}"]
    common = sorted(
        n.keys() & m.keys() & full.keys(), key=lambda k: (GROUPS.index(n[k][0]), k)
    )
    require(len(common) == 8 and all(k in reported for k in common), "Overlap changed")

    def metrics(key, rows):
        nerve, direct = n[key][1], m[key][1]
        require(all(direct[i] > 0 for i in rows), "Invalid denominator")
        return (
            MEAN(nerve[i] for i in rows),
            MEAN(direct[i] for i in rows),
            100 * MEAN(nerve[i] / direct[i] for i in rows),
            reported[key],
        )

    def compare_all(keys, markers, rows=sel):
        g = sum(n[k][0] == "vehicle" for k in keys)
        values = [metrics(k, rows) for k in keys]
        return {
            "n_vehicle": g,
            "n_treated": len(keys) - g,
            "comparisons": {
                name: compare([markers[k] for k in keys], list(y), g)
                for name, y in zip(FORCE, zip(*values), strict=True)
            },
        }

    # Compare only pre-specified rows at both routes, using the EDL files
    # themselves. Never reassign matches to a different muscle or animal.
    from .soleus import books

    with ZipFile(zip4) as archive:
        named_edl = books(archive, 4)
    matches = {}
    for k in common:
        rec = named_edl[k]
        require(rec["arm"] == n[k][0], "Different EDL group")
        matches[k] = sum(
            abs(n[k][1][i] - rec["nerve"][i]) <= 0.0001
            and abs(m[k][1][i] - rec["direct"][i]) <= 0.0001
            for i in sel
        )

    prop = {k: full[k][1][0] for k in common}
    sprouts = {k: sprout[k][1][0] for k in common}
    left = prop.copy()
    for key, tab, first, last in [
        (9312, "DARI EDL", 126, 197),
        (9315, "VEHICLE EDL", 273, 357),
    ]:
        cnt = side_counts(h[tab], key, first, last)
        require(cnt["G"] * cnt["D"] > 0, "Expected bilateral observations")
        both = 100 * (cnt["Gfull"] + cnt["Dfull"]) / (cnt["G"] + cnt["D"])
        require(
            abs(both - prop[key]) < 0.006,
            "Published percentage does not match both sides",
        )
        left[key] = 100 * cnt["Gfull"] / cnt["G"]
    # One source block has 30 labelled junctions, including one PartielleF.
    # Its tabulated 86.21% is compatible with 25/29. Use 25/30 only in sensitivity.
    cnt = side_counts(h["DARI EDL"], 9347, 337, 366)
    require((cnt["Gfull"], cnt["G"]) == (25, 30), "Unexpected junction counts")
    left[9347] = 100 * cnt["Gfull"] / cnt["G"]
    # Discard the ambiguous G-vs-D image-name case in the left-label sensitivity.
    no_conflict = [k for k in common if k != 9294]
    plain = [k for k in common if k not in (9294, 9312, 9315)]

    def restricted(cutoff):
        keep = [k for k in common if matches[k] >= cutoff]
        result = compare_all(keep, prop)
        result["after_also_omitting_bilateral_and_conflicting_side"] = {
            g: sum(k in plain and n[k][0] == g for k in keep) for g in GROUPS
        }
        return result

    force_rows = [metrics(k, sel) for k in common]
    # Exploratory comparison of the same labels with raw within-record
    # amplitudes. Algebraic ratios are not percentages of working junctions.
    from .rest import files as raw
    from .rest import metrics as record

    selected = {(g, k): record(v) for (g, k), v in raw(zip4).items() if k in common}

    def dynamic(keys):
        return {
            name: compare(
                [prop[k] for k in keys],
                [float(selected[(n[k][0], k)][name][index]) for k in keys],
                sum(n[k][0] == "vehicle" for k in keys),
            )
            for name, index in [
                ("first_over_second", -1),
                ("first_relative_to_before", -1),
                ("second_relative_to_before", -1),
                ("ratio_relative_to_before", -1),
            ]
        }

    return {
        "article_doi": "10.1016/j.isci.2026.115565",
        "workbook_sha256": {"figure4": HASH_4, "figure6": HASH_6},
        "file_consistency": {
            "same_number_10_or_11_rows_both_routes": restricted(10),
            "same_number_all_11_rows_both_routes": restricted(11),
        },
        "source_sizes": {
            "4B": len(n),
            "4C": len(m),
            "6B": len(full),
            "6E": len(sprout),
            "4C_and_6B": len(m.keys() & full.keys()),
            "all_four": len(common),
        },
        "rows_per_animal": len(sel),
        "max_abs_difference_vs_table_4D_percentage_points": Q(
            max(abs(v[2] - v[3]) for v in force_rows)
        ),
        "fully_innervated_pct": compare_all(common, prop),
        "raw_last_pair": dynamic(common),
        "raw_last_pair_omit_missing_summary": dynamic([k for k in common if k != 9528]),
        "sprouting_pct": compare_all(common, sprouts),
        "full_pct_left_recount_drop_conflicting_side": compare_all(no_conflict, left),
        "full_pct_omit_bilateral_and_conflicting_side": compare_all(plain, prop),
        "full_pct_excluding_upper_endpoint": compare_all(common, prop, sel[:-1]),
        "full_pct_all_18_published_rows": compare_all(common, prop, range(len(axis))),
        "caution": (
            "Equal numeric mouse labels, treatment and EDL type are assumed to correspond. "
            "Laterality and ages differ in some source labels. Measures are cross-sectional. "
            "Junction coverage is not longitudinal reinnervation. Equal weight per mouse. "
            "Rematching counts are descriptive, not significance tests or treatment effects."
        ),
    }
