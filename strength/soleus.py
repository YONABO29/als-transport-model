"""Descriptive cross-cohort contrasts for the soleus in Tremblay et al.

iScience, 10.1016/j.isci.2026.115565. Figure 5 by E. Tremblay et al.,
10.17632/tj888d7mt7.1, CC BY 4.0 https://creativecommons.org/licenses/by/4.0/
Recomputed group contrasts and numerical concordance only. No row data.
"""

import math
import re
from io import BytesIO
from statistics import mean, stdev
from zipfile import ZipFile

from junction.sources import Workbook
from strength.tremblay import letters, member, number, require

ARMS = ("vehicle", "treated")
BAND = (5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)
COLUMNS = ("vehicle_p520", "vehicle_end", "treated_p520", "treated_end")
ROUTES = ("nerve", "direct")


def books(archive, figure):
    """The subfolder defines the group. The file stem supplies provisional labels."""
    out = {}
    for path in archive.namelist():
        if not path.startswith(f"Figure {figure}/Analysis files/") or not path.endswith(
            ".xlsx"
        ):
            continue
        folder, filename = path.split("/")[-2:]
        arm = {"Vehicle": "vehicle", "Darifenacin": "treated"}[folder]
        key = int(re.match(r"\d+", filename)[0])
        age = int(re.search(r"_P(\d{3})_", filename, re.IGNORECASE)[1])
        muscle = "EDLGAUCHE" if figure == 4 else "SOLGAUCHE"
        require(muscle in filename and key not in out, "Check muscle or label")
        wb = Workbook(BytesIO(member(archive, path, 100000)))
        sh = wb.read("Feuil1")
        cols = [c for c in range(27, 35) if sh[8].get(letters(c)) == "Nerf mN"]
        require(len(cols) == 1, "Missing mN pair")
        c = cols[0]
        require(sh[8][letters(c + 1)] == "Muscle mN", "Check column label")
        rows = range(10, 32, 2)
        require(
            tuple(int(re.match(r"\d+", sh[n][letters(c - 6)])[0]) for n in rows)
            == BAND,
            "Unexpected analysis rows",
        )
        name = sh.get(1, {}).get("A")
        out[key] = {
            "arm": arm,
            "age": age,
            "inside_label": int(name.split()[0]) if name else None,
            "nerve": [sh[i][letters(c)] for i in rows],
            "direct": [sh[i + 1][letters(c + 1)] for i in rows],
        }
    return out


def supporting(archive):
    key = "Figure 5/Supporting Data Values Figure 5.xlsx"
    wb = Workbook(BytesIO(member(archive, key, 80000)))
    require(
        list(wb.sheets) == ["5-B", "5C", "5-D", "5E", "5F", "5G", "5H"],
        "New Fig 5 workbook",
    )
    out = {name: wb.read(name) for name in ("5-B", "5C", "5-D", "5E", "5F")}
    return out


def stage_cells(sheets):
    """Check both the printed sample counts and the rounded summary statistics."""
    data = {}
    labels = ["Vehicle P520", "Vehicle survival", "Dari P520", "Dari survival"]
    for key, name, start, endpoint in (
        ("nerve", "5C", 19, 15),
        ("direct", "5-D", 21, 16),
    ):
        sh = sheets[name]
        require([sh[5][k] for k in "DEFG"] == labels, "Check stage labels")
        require(
            {"nerve": "Nerve", "direct": "Muscle"}[key] + " stimulation 80 Hz - 500 ms"
            in sh[4]["D"],
            "Check force measure",
        )
        cells = {}
        for k, col in zip(COLUMNS, "DEFG", strict=True):
            x = [sh[i][col] for i in range(6, endpoint + 1) if col in sh[i]]
            require(
                len(x) == sh[start][col] and len(set(x)) == len(x), "Check size or ties"
            )
            for row, val in (
                (start + 6, mean(x)),
                (start + 7, stdev(x)),
                (start + 8, stdev(x) / math.sqrt(len(x))),
            ):
                require(float(f"{val:.4g}") == sh[row][col], "Display mismatch")
            cells[k] = x
        data[key] = cells
    return data


def stage_contrast(cells):
    """Difference of two group contrasts. P520 and end-stage samples are distinct."""
    from scipy.stats import t

    m = [mean(cells[g]) for g in COLUMNS]
    v = [stdev(cells[g]) ** 2 / len(cells[g]) for g in COLUMNS]
    df = sum(v) ** 2 / sum(
        a * a / (len(cells[g]) - 1) for a, g in zip(v, COLUMNS, strict=True)
    )
    width = float(t.ppf(0.975, df) * math.sqrt(sum(v)))
    first = m[2] - m[0]
    end = m[3] - m[1]
    diff = end - first
    dropped = []
    for i, g in enumerate(COLUMNS):
        for x in cells[g]:
            dropped.append(diff + (1, -1, -1, 1)[i] * (m[i] - x) / (len(cells[g]) - 1))
    return {
        "n": {g: len(cells[g]) for g in COLUMNS},
        "mean_mN": {g: number(mean(cells[g])) for g in COLUMNS},
        "end_minus_p520_mN": {
            g: number(m[i + 1] - m[i]) for i, g in zip((0, 2), ARMS, strict=True)
        },
        "percent_change_of_means": {
            g: number(100 * (m[i + 1] / m[i] - 1))
            for i, g in zip((0, 2), ARMS, strict=True)
        },
        "treated_minus_vehicle_mN": {"p520": number(first), "end": number(end)},
        "difference_of_group_contrasts_mN": number(diff),
        "drop_one_measurement_mN": [number(min(dropped)), number(max(dropped))],
        "independent_groups_welch_df": number(df),
        "independent_groups_welch_95_interval_mN": [
            number(diff - width),
            number(diff + width),
        ],
    }


def paired(eligible):
    """Descriptive, separate endpoints for each recorded file pair."""
    x = [r["nerve"][8] for r in eligible]
    y = [r["direct"][8] for r in eligible]
    return {
        "n": len(eligible),
        "nerve_mN": number(mean(x)),
        "direct_mN": number(mean(y)),
        "direct_minus_nerve_mN": number(mean(y) - mean(x)),
        "mean_individual_ratio_pct": number(
            mean(100 * a / b for a, b in zip(x, y, strict=True))
        ),
    }


def compare_values(arm_files, data, arm):
    """Resolve final values numerically, never positionally. Distinct within each arm."""
    hits = {}
    missing = {}
    for name in ROUTES:
        table = data[name][arm + "_end"]
        matches = {
            k
            for k, r in arm_files.items()
            if any(abs(r[name][8] - v) < 1e-7 for v in table)
        }
        require(
            len(matches) == len(table)
            and len({arm_files[k][name][8] for k in matches}) == len(table),
            "Check end-stage values",
        )
        hits[name] = matches
        missing[name] = len(arm_files) - len(matches)
    common = hits["nerve"] & hits["direct"]
    matched = [r for k, r in arm_files.items() if k in common]
    return {
        "absent_from_5C_or_D": missing,
        "both_match_end_columns": paired(matched),
        "all_labelled_5B_files": paired(list(arm_files.values())),
    }


def check_support(sheets, records):
    """Check every cached direct value in the low-frequency band against panel B."""
    b = sheets["5-B"]
    rows = range(8, 29, 2)
    for k in ("B", "L", "U"):
        require(tuple(b[i][k] for i in rows) == BAND, "Unexpected 5-B axis")
    for arm, cols in zip(ARMS, ("CDEFGHIJ", "MNOPQR"), strict=True):
        keys = {k for k, r in records.items() if r["arm"] == arm}
        require(keys == {b[7][c] for c in cols}, "Check labels against 5-B")
        for c in cols:
            r = records[b[7][c]]
            require(
                all(
                    abs(x - b[i][c]) < 1e-7
                    for i, x in zip(rows, r["direct"], strict=True)
                ),
                "Different direct-series values",
            )
    return len(BAND) * len(records)


def long_direct(sheets, records):
    out = {}
    for panel, start in (("5E", 5), ("5F", 7)):
        cells = sheets[panel]
        arms = {}
        for arm, col in zip(ARMS, "DE", strict=True):
            rows = [
                cells[i]
                for i in range(start, start + 15)
                if i in cells and col in cells[i]
            ]
            values = {r["C"]: r[col] for r in rows}
            require(len(values) == len(rows) == 7, "Changed long-interval table")
            keys = {k for k, r in records.items() if r["arm"] == arm}
            same = keys & values.keys()
            arms[arm] = {
                "n": len(values),
                "mean_mN": number(mean(values.values())),
                "also_in_5B_n": len(same),
                "also_in_5B_mean_mN": number(mean(values[k] for k in same)),
            }
        out[panel] = arms
    return out


def analyze(path):
    """Input is the pinned mt5 archive. Use source() first to check its hash."""
    with ZipFile(path) as z:
        rec = books(z, 5)
        sh = supporting(z)
    cells = stage_cells(sh)
    results = {key: stage_contrast(col) for key, col in cells.items()}
    matches = {}
    for arm in ARMS:
        group = {k: r for k, r in rec.items() if r["arm"] == arm}
        matches[arm] = compare_values(group, cells, arm)
    return {
        "article_doi": "10.1016/j.isci.2026.115565",
        "dataset_doi": "10.17632/tj888d7mt7.1",
        "notes": "Separate P520 and survival cohorts. C and D do not carry mouse IDs. The numerical matches use the 80 Hz rows of individual workbooks and do not prove mouse identity. Intervals assume independent observations within and across the four columns of one route.",
        "5C_5D_by_route": results,
        "5B_direct_values_matching_first_11_rows": check_support(sh, rec),
        "end_values_against_analysis_files": matches,
        "longer_direct_by_panel": long_direct(sh, rec),
    }
