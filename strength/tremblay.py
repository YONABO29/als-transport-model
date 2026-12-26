"""Aggregate audit of Tremblay et al., iScience, doi:10.1016/j.isci.2026.115565.

Source values by E. Tremblay et al., doi:10.17632/tj888d7mt7.1, version 1.
Data CC BY 4.0 https://creativecommons.org/licenses/by/4.0/
Changes consist of recalculating aggregates, checking labels and matching
published measurements within panels. No raw records are output.

Use python -m strength --task tremblay --download from the repository root.
"""

import hashlib
import io
import math
import statistics
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = "https://data.mendeley.com/public-files/datasets/tj888d7mt7/files/"
SOURCE = {
    2: {
        "name": "Figure 2.zip",
        "url": ROOT + "5c74fe73-39a8-474d-9c46-951261b7eb9d/file_downloaded",
        "bytes": 28324417,
        "sha256": "47cda59f06e72b02758d35b3a0c7a0b25f6693b2db94add418c1a20a27228f8c",
        "book_bytes": 25315,
        "book_sha256": "9dc10c55a86be3b31390f20268bca5404122fdc26b86987bbe99d4afccf3c038",
    },
    4: {
        "name": "Figure 4.zip",
        "url": ROOT + "1e6acf5b-4d3b-4c80-a1c3-ffdf64b7d7c6/file_downloaded",
        "bytes": 65176771,
        "sha256": "cb7c7a59cb9398e7751aef75061b74876e169c80e482a03585fb1a2857f49dde",
        "book_bytes": 63945,
        "book_sha256": "9fb2b86a026c07e539424c4c8ab4a72cac18619df9ce3bf7c3883adbde99512e",
    },
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def checked(data, entry, prefix=""):
    require(len(data) == entry[prefix + "bytes"], "Unexpected file size")
    expected = entry[prefix + "sha256"]
    require(hashlib.sha256(data).hexdigest() == expected, "Unexpected SHA-256")
    return data


def member(archive, name, limit):
    # All names below are fixed. No files are extracted or executed.
    require(archive.namelist().count(name) == 1, "Expected exactly one selected member")
    require(archive.getinfo(name).file_size <= limit, "Oversized archive member")
    with archive.open(name) as src:
        data = src.read(limit + 1)
    require(len(data) <= limit, "Oversized decompressed member")
    return data


def workbook(path, n):
    """Pin both layers before parsing. Read numeric cell values, never formulas."""
    entry = SOURCE[n]
    with Path(path).open("rb") as src:
        outer = checked(src.read(entry["bytes"] + 1), entry)
    key = f"Figure {n}/Supporting Data Values Figure {n}.xlsx"
    with ZipFile(io.BytesIO(outer)) as archive:
        content = checked(member(archive, key, entry["book_bytes"]), entry, "book_")
    sheets = {}
    with ZipFile(io.BytesIO(content)) as book:

        def xml(name):
            data = member(book, name, 100000)
            require(
                b"<!DOCTYPE" not in data and b"<!ENTITY" not in data, "Unexpected DTD"
            )
            return ET.fromstring(data)

        names = [s.get("name") for s in xml("xl/workbook.xml").findall(".//{*}sheet")]
        wanted = ["2B", "2C"] if n == 2 else ["4B", "4C", "4D"]
        require(names[: len(wanted)] == wanted, "Unexpected worksheet order")
        for i, name in enumerate(wanted, 1):
            root = xml(f"xl/worksheets/sheet{i}.xml")
            cells = {}
            for cell in root.findall(".//{*}c"):
                value = cell.findtext("{*}v")
                if cell.get("t", "n") == "n" and value and cell.find("{*}f") is None:
                    val = float(value)
                    require(math.isfinite(val), "Non-finite cell")
                    cells[cell.get("r")] = val
            sheets[name] = cells
    return sheets


def letters(i):
    return (letters((i - 1) // 26) + chr(65 + (i - 1) % 26)) if i else ""


def number(x):
    return round(x, 6)


def summary(data):
    return {
        "n": len(data),
        "mean": number(statistics.mean(data)),
        "sem": number(statistics.stdev(data) / math.sqrt(len(data))),
        "median": number(statistics.median(data)),
    }


def block(sheet, positions, left, right, means, errors, offset=0):
    """Recalculate every reported row mean and sample SEM as a layout check."""
    columns = [letters(i) for i in range(left, right + 1)]
    rows = [[sheet[f"{c}{r}"] for c in columns] for r in positions]
    for row, r in zip(rows, positions, strict=True):
        mean = statistics.mean(row)
        sem = statistics.stdev(row) / math.sqrt(len(row))
        require(abs(mean - sheet[f"{means}{r + offset}"]) < 1e-9, "Row mean mismatch")
        require(abs(sem - sheet[f"{errors}{r + offset}"]) < 1e-9, "Row SEM mismatch")
    return rows


def gain_bounds(first, last):
    """Sharp bounds when the mapping between initial and final columns is unknown."""

    def max_matches(small, large, allow_equal):
        # Ascending greedy matching preserves larger values for harder comparisons.
        x = sorted(small)
        n = 0
        for y in sorted(large):
            if n < len(x) and (y > x[n] or (allow_equal and y == x[n])):
                n += 1
        return n

    require(len(first) == len(last), "Incomplete endpoint")
    return [
        len(first) - max_matches(last, first, True),
        max_matches(first, last, False),
    ]


def endpoints(rows):
    first, last = rows[0], rows[-1]
    return {
        "columns": len(first),
        "mean_and_sem_verified_rows": len(rows),
        "means": [number(statistics.mean(x)) for x in rows],
        "change_in_mean": number(statistics.mean(last) - statistics.mean(first)),
        "last_above_first_if_same_column": sum(
            b > a for a, b in zip(first, last, strict=True)
        ),
        "last_above_first_unknown_matching": gain_bounds(first, last),
    }


def figure2(sheets):
    b, c = sheets["2B"], sheets["2C"]
    rb, rc = range(5, 30, 2), range(4, 27, 2)
    # In 2B the apparent second age heading is over X. The numeric range
    # X:AS (including X) reproduces all 13 published means and SEMs.
    grip = {
        "age_days": [int(b[f"C{i}"]) for i in rb],
        "treated": endpoints(block(b, rb, 4, 21, "D", "E", 28)),
        "vehicle": endpoints(block(b, rb, 24, 45, "G", "H", 28)),
    }
    require(all(c[f"B{i}"] == c[f"Z{i}"] for i in rc), "Age mismatch in 2C")
    # In 2C group order reverses and the measurement dates and n change.
    fall = {
        "age_days": [int(c[f"B{i}"]) for i in rc],
        "treated": endpoints(block(c, rc, 27, 48, "F", "G", 26)),
        "vehicle": endpoints(block(c, rc, 3, 24, "C", "D", 26)),
    }
    return {"2B_grip_g": grip, "2C_latency_to_fall_s": fall}


def identified(sheet, title_row, positions, left, right, means, errors):
    matrix = block(sheet, positions, left, right, means, errors)
    ids = [sheet[f"{letters(i)}{title_row}"] for i in range(left, right + 1)]
    require(len(set(ids)) == len(ids), "Duplicate label")
    return dict(zip(ids, zip(*matrix, strict=True), strict=True))


def ratio_check(by_nerve, by_muscle, reported, labels):
    """Each matched animal contributes a single mean of within-row ratios."""
    values = []
    for key in by_nerve:
        pairs = zip(by_nerve[key], by_muscle[key], labels, strict=True)
        values.append(statistics.mean(100 * n / m for n, m, keep in pairs if keep))
    differences = [
        abs(a - reported[key]) for key, a in zip(by_nerve, values, strict=True)
    ]
    return {
        "rows": sum(labels),
        "recalculated_pct": summary(values),
        "within_half_last_decimal": sum(error <= 0.005 for error in differences),
        "mean_abs_difference_pp": number(statistics.mean(differences)),
        "maximum_abs_difference_pp": number(max(differences)),
    }


def tables(sheets):
    b, c, d = sheets["4B"], sheets["4C"], sheets["4D"]
    rb, rc = range(8, 43, 2), range(10, 45, 2)
    axis = [b[f"B{i}"] for i in rb]
    require(axis == [c[f"C{i}"] for i in rc], "Rows not aligned across B,C")
    require(
        axis[0] == 5 and axis[10] == 100 and len(set(axis)) == 18, "Unexpected axis"
    )
    by_nerve = {
        "vehicle": identified(b, 5, rb, 3, 9, "T", "U"),
        "treated": identified(b, 5, rb, 11, 17, "W", "X"),
    }
    by_muscle = {
        "vehicle": identified(c, 7, rc, 4, 11, "X", "Y"),
        "treated": identified(c, 7, rc, 14, 21, "AA", "AB"),
    }
    require(
        not by_muscle["vehicle"].keys() & by_muscle["treated"].keys(), "Repeated ID"
    )
    return by_nerve, by_muscle, d, axis


def contrast(n, m, size, keep=None):
    """Separate absolute changes. Rows from an animal are not independent."""
    outcomes = {}
    for g in ("treated", "vehicle"):
        labels = [v for v in n[g] if keep is None or v in keep]
        require(set(labels) <= m[g].keys(), "Missing paired measurement")
        nv = [statistics.mean(n[g][v][:size]) for v in labels]
        mv = [statistics.mean(m[g][v][:size]) for v in labels]
        outcomes[g] = {
            "nerve_mN": nv,
            "muscle_mN": mv,
            "gap_mN": [a - b for a, b in zip(mv, nv, strict=True)],
            "mean_row_ratio_pct": [
                statistics.mean(
                    100 * x / y
                    for x, y in zip(n[g][v][:size], m[g][v][:size], strict=True)
                )
                for v in labels
            ],
        }
    out = {}
    for indicator in outcomes["treated"]:
        a = outcomes["treated"][indicator]
        b = outcomes["vehicle"][indicator]
        diff = statistics.mean(a) - statistics.mean(b)
        sub = [
            statistics.mean(a[:i] + a[i + 1 :]) - statistics.mean(b)
            for i in range(len(a))
        ]
        sub.extend(
            statistics.mean(a) - statistics.mean(b[:j] + b[j + 1 :])
            for j in range(len(b))
        )
        out[indicator] = {
            "treated": summary(a),
            "vehicle": summary(b),
            "treated_minus_vehicle": number(diff),
            "leave_one_animal_out_delta": [number(min(sub)), number(max(sub))],
            "treated_greater": sum(v > w for v in a for w in b),
            "ties": sum(v == w for v in a for w in b),
            "comparisons": len(a) * len(b),
        }
    return out


def figure4(sheets):
    by_nerve, by_muscle, d, axis = tables(sheets)
    limits = [5 <= v <= 100 for v in axis]
    require(sum(limits) == 11, "Unexpected panel 4D denominator")
    result = {}
    for group, column in [("vehicle", "D"), ("treated", "E")]:
        n, m = by_nerve[group], by_muscle[group]
        reported = {
            d[f"C{i}"]: d[f"{column}{i}"] for i in range(5, 20) if f"{column}{i}" in d
        }
        require(n.keys() <= reported.keys() <= m.keys(), "Unexpected ID overlap")
        require(
            all(v > 0 for row in m.values() for v in row), "Nonpositive denominator"
        )
        published = summary(list(reported.values()))
        require(published["n"] == d[column + "22"], "4D sample count mismatch")
        require(abs(published["mean"] - d[column + "28"]) <= 0.005, "4D mean mismatch")
        require(abs(published["sem"] - d[column + "30"]) <= 0.0005, "4D SEM mismatch")

        def band_mean(measurements, common):
            # Exactly the common labels from 4B and 4C, one result per animal.
            return summary(
                [
                    statistics.mean(
                        v
                        for v, keep in zip(measurements[i], limits, strict=True)
                        if keep
                    )
                    for i in common
                ]
            )

        result[group] = {
            "4B_n": len(n),
            "4C_n": len(m),
            "4B_and_4C_common_n": len(n.keys() & m.keys()),
            "4B_4C_mean_and_sem_verified_rows_each": len(axis),
            "4B_common_band_mean_mN": band_mean(n, n),
            "4C_common_band_mean_mN": band_mean(m, n),
            "4D_as_tabulated_pct": published,
            "4D_matched_labels_pct": summary([reported[i] for i in n]),
            "4D_inclusive_reported_band": ratio_check(n, m, reported, limits),
            # An exploratory discrepancy check. Do not replace the published definition.
            "4D_omitting_band_endpoint": ratio_check(
                n, m, reported, [5 <= v < 100 for v in axis]
            ),
        }
    result["group_contrasts"] = {
        str(s): contrast(by_nerve, by_muscle, s) for s in [10, 11, 18]
    }
    return result


def analyze(path2, path4):
    return {**figure2(workbook(path2, 2)), "4B_4C_4D": figure4(workbook(path4, 4))}
