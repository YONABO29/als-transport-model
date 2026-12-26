"""Numerical concordance of published tables for panels 4I and 4K.

E. Tremblay et al., iScience, doi:10.1016/j.isci.2026.115565.
Input by E. Tremblay et al., doi:10.17632/tj888d7mt7.1, version 1.
Data CC BY 4.0 https://creativecommons.org/licenses/by/4.0/
Changes are aggregate table comparisons. No trace or individual row output.

Run "python -m strength --task timing --download" on the public file
identified in tremblay.py. Python 3.12 standard library only. Source URL:
https://data.mendeley.com/public-files/datasets/tj888d7mt7/files/1e6acf5b-4d3b-4c80-a1c3-ffdf64b7d7c6/file_downloaded

The row shifts tested here are positions in a table. Numerical matches do
not establish acquisition times, which recordings were selected, or causes.
"""

import hashlib
import math
import re
from io import BytesIO
from itertools import combinations
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SIZE = 65176771
DIGEST = "cb7c7a59cb9398e7751aef75061b74876e169c80e482a03585fb1a2857f49dde"
SUPPORT = "Figure 4/Supporting Data Values Figure 4.xlsx"
FILE = re.compile(
    r"Figure 4/Analysis files/(Darifenacin|Vehicle)/([0-9]+)[^/\\]*\.xlsx"
)
GROUPS = {"Darifenacin": "treated", "Vehicle": "vehicle"}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def member(z, key, limit=100000):
    require(z.namelist().count(key) == 1, "Ambiguous ZIP member")
    require(z.getinfo(key).file_size <= limit, "Oversized ZIP member")
    with z.open(key) as f:
        b = f.read(limit + 1)
    require(len(b) <= limit, "Uncompressed data too large")
    return b


def xml(z, key):
    b = member(z, key)
    require(b"<!DOCTYPE" not in b and b"<!ENTITY" not in b, "Unexpected DTD")
    return ET.fromstring(b)


def sheet(book, index, expected):
    """Only numeric cells, including cached numeric results. Never run formulas."""
    names = xml(book, "xl/workbook.xml").findall(".//{*}sheet")
    require(names[index - 1].get("name") == expected, "Workbook order changed")
    root = xml(book, f"xl/worksheets/sheet{index}.xml")
    cells = {}
    for c in root.findall(".//{*}c"):
        val = c.findtext("{*}v")
        if c.get("t", "n") == "n" and val:
            x = float(val)
            require(math.isfinite(x), "Nonfinite number")
            cells[c.get("r")] = x
    return cells


def published(source, panel):
    if panel == "4I":
        title = 3
        vehicle = "U V W X Y Z AA"
    elif panel == "4K":
        title = 4
        vehicle = "U V W X Y Z AA AB"
    else:
        raise ValueError("Unknown panel")
    start = title + 1
    rows = [*range(start, start + 18), *range(start + 20, start + 33)]
    times = [source[f"J{i}"] for i in rows]
    require(times == [source[f"T{i}"] for i in rows], "Group timing labels differ")
    require(
        len(times) == 31 and times == sorted(set(times)), "Unexpected row positions"
    )
    groups = {"wt": "D E F G H", "treated": "K L M N O P Q R", "vehicle": vehicle}
    columns = {}
    for name, letters in groups.items():
        for c in letters.split():
            key = (name, source[c + str(title)])
            require(key not in columns, "Duplicate label within a panel")
            columns[key] = [source.get(c + str(i)) for i in rows]
    return times, columns


def analysis(s):
    """Reconstruct the source workbook's block indices and its two denominators."""
    require(all(s[f"F{i}"] == i - 9 for i in range(10, 188)), "Unexpected record index")
    peaks = [s.get(f"G{i}") for i in range(10, 188)]
    muscle = s["G2"]
    nerve = s["G3"]
    require(muscle > 0 and nerve > 0, "Nonpositive reference")

    # The cached C values point to every tenth peak, starting with record 8.
    # Each preceding block has 7 entries at the beginning, then 9 entries.
    left = 0
    ratios = []
    d = []
    implied = []
    incomplete = 0
    for n, right in enumerate(range(7, len(peaks), 10)):
        high = peaks[right]
        require(high == s[f"C{10 + n}"], "Peak index mismatch")
        rel = 100 * high / muscle
        require(abs(rel - s[f"D{10 + n}"]) < 1e-9, "Cached percentage mismatch")
        d.append(rel)
        early = [v for v in peaks[left:right] if v is not None]
        incomplete += int(len(early) != right - left)
        require(early and high > 0, "Unusable block")
        ratios.append(100 * mean(early) / nerve)
        implied.append(max(0.0, 100 * (1 - mean(early) / high)))
        left = right + 1
    require(len(d) == 18 and left == len(peaks), "Unexpected number of records")

    # Two later series have their own repeated 1–13 index. Columns vary across files.
    starts = [
        j
        for j, c in enumerate("PQRS")
        if all(
            s.get(c + str(base + t)) == t + 1 for base in (10, 30) for t in range(13)
        )
    ]
    require(len(starts) == 1, "Cannot identify later record labels")
    c = "QRST"[starts[0]]
    after_i = [100 * s[f"{c}{i}"] / nerve for i in range(10, 23)]
    after_k = [100 * s[f"{c}{i}"] / muscle for i in range(30, 43)]
    return {
        "4I": (ratios, after_i),
        "4K": (d, after_k),
        "peaks": peaks,
        "raw_reference": (muscle, nerve),
        "raw_later": (
            [s[f"{c}{i}"] for i in range(10, 23)],
            [s[f"{c}{i}"] for i in range(30, 43)],
        ),
        "4G": implied,
        "incomplete": incomplete,
    }


def read(path):
    with Path(path).open("rb") as f:
        data = f.read(SIZE + 1)
    require(
        len(data) == SIZE and hashlib.sha256(data).hexdigest() == DIGEST,
        "File hash or size mismatch",
    )
    files = {}
    with ZipFile(BytesIO(data)) as z:
        with ZipFile(BytesIO(member(z, SUPPORT))) as book:
            i_axis, tab_i = published(sheet(book, 6, "4I"), "4I")
            k_axis, tab_k = published(sheet(book, 7, "4K"), "4K")
            tab_g = sheet(book, 5, "4G")
        require(i_axis == k_axis, "Different printed axes")
        for name in z.namelist():
            match = FILE.fullmatch(name)
            if match is None:
                continue
            key = (GROUPS[match[1]], int(match[2]))
            require(
                key not in files and key in tab_i and key in tab_k,
                "Unexpected file label",
            )
            with ZipFile(BytesIO(member(z, name))) as book:
                files[key] = analysis(sheet(book, 1, "Feuil1"))
    require(len(files) == 14, "Unexpected book count")
    return files, i_axis, {"4I": tab_i, "4K": tab_k}, tab_g


def align(files, table, panel, phase, shift, tolerance):
    """A positive shift compares source position j to later printed position j+shift."""
    observed = matches = complete = consistent = 0
    slots = 0
    length = (18, 13)[phase] - abs(shift)
    for key, book in files.items():
        y = table[key][:18] if phase == 0 else table[key][18:]
        errors = [
            abs(x - y[j + shift])
            for j, x in enumerate(book[panel][phase])
            if 0 <= j + shift < len(y) and y[j + shift] is not None
        ]
        hits = sum(error <= tolerance for error in errors)
        consistent += int(len(errors) > 0 and len(errors) == hits)
        complete += int(hits == length)
        observed += len(errors)
        matches += hits
        slots += length
    return {
        "positions": slots,
        "observed": observed,
        "within_tolerance": matches,
        "all_observed_agree_books": consistent,
        "all_positions_agree_books": complete,
    }


def coverage(table):
    out = {}
    for group in ("wt", "treated", "vehicle"):
        cols = [v for (g, _), v in table.items() if g == group]
        keep = [[v for v in row if v is not None] for row in zip(*cols, strict=True)]
        out[group] = {
            "labels": len(cols),
            "n_by_row": [len(r) for r in keep],
            "mean_pct_at_block_boundaries": [
                round(mean(keep[j]), 5) for j in (0, 17, 18, 30)
            ],
        }
    return out


def repeated(files):
    same = partial = 0
    for a, b in combinations(files.values(), 2):
        pairs = list(zip(a["peaks"], b["peaks"], strict=True))
        joint = [(x, y) for x, y in pairs if x is not None and y is not None]
        if joint and all(x == y for x, y in joint):
            if len(joint) == len(pairs):
                same += 1
            else:
                partial += 1
    return {
        "fully_equal_178_position_pairs": same,
        "equal_where_observed_with_missing_entries_pairs": partial,
        "incomplete_blocks": sum(b["incomplete"] for b in files.values()),
        "missing_peak_entries": sum(b["peaks"].count(None) for b in files.values()),
    }


def crosscheck_g(files, g, k):
    # This comparison does not rename a label or impute a value.
    matches = same = equal_other = 0
    for group, letters in (
        ("vehicle", "K L M N O P Q"),
        ("treated", "U V W X Y Z AA AB"),
    ):
        for col in letters.split():
            published_id = g[col + "5"]
            y = [g[col + str(i)] for i in range(6, 24)]
            hits = {
                idx
                for (arm, idx), book in files.items()
                if arm == group
                and all(abs(a - b) < 0.005 for a, b in zip(y, book["4G"], strict=True))
            }
            matches += int(bool(hits))
            same += int(published_id in hits)
            equal_other += int(any(y == values[:18] for values in k.values()))
    return {
        "columns": 15,
        "whole_sequences_matching_any_same_group_book": matches,
        "whole_sequences_matching_same_label_book": same,
        "whole_sequences_equal_to_any_4K_column": equal_other,
    }


def common_positions(files, table, panel, phase):
    """Compare the same source positions for each shift and remove repeated peak pairs."""
    excluded = set()
    for (ka, a), (kb, b) in combinations(files.items(), 2):
        joint = [
            (x, y)
            for x, y in zip(a["peaks"], b["peaks"], strict=True)
            if x is not None and y is not None
        ]
        if joint and all(x == y for x, y in joint):
            excluded.update((ka, kb))
    shifts = (-1, 0, 1)
    aggregate = [0, 0, 0]
    support = 0
    retained = 0
    for key, book in files.items():
        if key in excluded:
            continue
        retained += 1
        target = table[key][:18] if phase == 0 else table[key][18:]
        reference = book[panel][phase]
        for j in range(1, len(reference) - 1):
            if any(target[j + s] is None for s in shifts):
                continue
            support += 1
            for k, s in enumerate(shifts):
                aggregate[k] += int(abs(reference[j] - target[j + s]) <= 0.005)
    return {
        "books_after_excluding_both_in_each_equal_peak_pair": retained,
        "positions_shared_by_all_three_shifts": support,
        "agreements_at_minus_one_zero_plus_one": aggregate,
    }


def analyze(path):
    files, times, tables, g = read(path)
    result = {
        "books": len(files),
        "table_axis_s": times,
        "peak_cells": repeated(files),
        "4G_consistency_only": crosscheck_g(files, g, tables["4K"]),
    }
    for panel, table in tables.items():
        item = {"coverage": coverage(table)}
        for phase, label in enumerate(("initial_18", "later_13")):
            item[label] = {
                str(shift): align(files, table, panel, phase, shift, 0.005)
                for shift in (-1, 0, 1)
            }
            item[label]["common_positions"] = common_positions(
                files, table, panel, phase
            )
            item[label]["strict_agreements_by_shift"] = [
                align(files, table, panel, phase, s, 0.0001)["all_observed_agree_books"]
                for s in (-1, 0, 1)
            ]
        result[panel] = item
    result["first_4K_values_equal_to_100"] = sum(
        v[0] == 100 for v in tables["4K"].values()
    )
    return result
