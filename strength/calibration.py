"""Aggregate audit of two links in the 4B/C source, without estimating forces.

Data CC BY 4.0 https://creativecommons.org/licenses/by/4.0/
E. Tremblay et al., doi:10.17632/tj888d7mt7.1. Article doi:10.1016/j.isci.2026.115565.
Changes are aggregate numerical consistency checks on the published files.
https://data.mendeley.com/public-files/datasets/tj888d7mt7/files/1e6acf5b-4d3b-4c80-a1c3-ffdf64b7d7c6/file_downloaded

Run python -m strength --task calibration --download.
Python 3.12 and NumPy. No extraction or formula execution. Only cached mN
values from a workbook are compared with published mN entries. Multipliers
are read from that workbook and never applied to any WCP record.
Header conventions checked against WinWCP 5.3.2, FILEIO.PAS lines 1196-1216,
1262-1273 and 1540-1551, MEASURE.PAS lines 984-989 and 1064-1089, at
https://github.com/johndempster/WinWCPXE/tree/d02229448553378ef342c52a7ca7398d0c9cf8b8
"""

import hashlib
import re
from collections import Counter
from datetime import datetime
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from . import timing as tab

check = tab.require
RAW = re.compile(r"Figure 4/Raw data/(Darifenacin|Vehicle)/(\d+)[^/]+/([^/.]+)\.wcp")
LETTERS = ["Z", "AA", "AB", "AC", "AD", "AE", "AF", "AG", "AH", "AI"]
MONTHS = {"MAI": 5, "JUIN": 6, "NOV": 11, "DEC": 12}
BAND = [5, 10, 20, 30, 40, 50, 60, 70, 80, 90]


def published(z):
    with ZipFile(BytesIO(tab.member(z, tab.SUPPORT))) as book:
        b = tab.sheet(book, 1, "4B")
        c = tab.sheet(book, 2, "4C")
    for i, freq in enumerate(BAND):
        check(b[f"B{8 + 2 * i}"] == c[f"C{10 + 2 * i}"] == freq, "Axis mismatch")
    out = {}
    for arm, nb, mc in [
        ("Vehicle", "CDEFGHI", "DEFGHIJK"),
        ("Darifenacin", "KLMNOPQ", "NOPQRSTU"),
    ]:
        for col in nb:
            lab = b[col + "5"]
            (partner,) = [p for p in mc if c[p + "7"] == lab]
            pairs = [
                [b[f"{col}{8 + 2 * i}"], c[f"{partner}{10 + 2 * i}"]] for i in range(10)
            ]
            out[arm, int(lab)] = np.asarray(pairs).ravel()
    check(len(out) == 14, "Unexpected paired table size")
    return out


def references(z, bookname):
    with ZipFile(BytesIO(tab.member(z, bookname))) as book:
        numeric = tab.sheet(book, 1, "Feuil1")
        shared = [
            "".join(node.itertext())
            for node in tab.xml(book, "xl/sharedStrings.xml").findall("{*}si")
        ]
        parts = tab.xml(book, "xl/worksheets/sheet1.xml").findall(".//{*}c")
        text = {
            p.get("r"): shared[int(p.findtext("{*}v"))]
            for p in parts
            if p.get("t") == "s"
        }
        forms = {p.get("r"): p.find("{*}f") for p in parts}
        anchors = {
            f.get("si"): (cell, f.text)
            for cell, f in forms.items()
            if f is not None and f.get("t") == "shared" and f.text
        }

    def formula(cell):
        """Resolve only shared same-column expressions referring to their own row."""
        f = forms[cell]
        check(f is not None, "Missing formula")
        if f.text:
            return f.text
        master, text_formula = anchors[f.get("si")]
        m = re.fullmatch(r"([A-Z]+)(\d+)", master)
        t = re.fullmatch(m[1] + r"(\d+)", cell)
        ref = re.fullmatch(r"([A-Z]+)" + m[2] + r"(\*[0-9.]+/1000)?", text_formula)
        check(t is not None and ref is not None, "Unsupported shared formula")
        return ref[1] + t[1] + (ref[2] or "")

    (j,) = [
        k for k, col in enumerate(LETTERS) if text.get(col + "7") == "FORCE FRÉQUENCE"
    ]
    check(
        text[LETTERS[j] + "8"] == "Record" and text[LETTERS[j + 1] + "8"] == "Peak(a)",
        "Unexpected labels",
    )
    result = []
    for row in range(10, 30):
        cols = [c + str(row) for c in LETTERS[j:]]
        if row % 2 == 0:
            freq = text[("Y" if j == 0 else LETTERS[j - 1]) + str(row)]
            check(
                int(re.match(r"\d+", freq)[0]) == BAND[(row - 10) // 2],
                "Unexpected frequency label",
            )
        record, peak = numeric[cols[0]], numeric[cols[1]]
        check(record.is_integer() and record > 0 and peak > 0, "Bad record or peak")
        intermediate = cols[3 + row % 2]
        output = cols[5 + row % 2]
        check(formula(intermediate) == cols[1], "Peak reference changed")
        f = re.fullmatch(intermediate + r"\*([0-9.]+)/1000", formula(output))
        check(f is not None, "Unsupported conversion syntax")
        coefficient = float(f[1]) / 1000
        check(
            abs(numeric[output] - peak * coefficient) < 1e-8,
            "Unconfirmed cached output",
        )
        result.append([record, peak, numeric[output], coefficient])
    ids, mv, mn, coef = np.array(result).T
    check(
        len(set(coef)) == 1 and len(set(ids)) == 20,
        "Mixed coefficients or repeated indices",
    )
    return ids.astype(int) - 1, mv, mn, coef[0]


def strict_names(wcp, book, header):
    def date(name):
        m = re.search(r"_(\d{1,2})(MAI|JUIN|NOV|DEC)(\d{2,4})\.", name.upper())
        return (
            None
            if not m
            else datetime(2000 + int(m[3]) % 100, MONTHS[m[2]], int(m[1])).date()
        )

    def age(name):
        m = re.search(r"_P(\d+)_", name.upper())
        return None if not m else m[1]

    actual = datetime.strptime(header["RTIME"], "%d/%m/%Y %H:%M:%S").date()
    check(
        date(wcp) == actual and date(book) in (None, actual), "Conflicting file dates"
    )
    return (
        date(book) == actual
        and "EDLGAUCHE" in wcp
        and "EDLGAUCHE" in book
        and age(wcp) is not None
        and age(wcp) == age(book)
    )


def wcp(z, name, ids):
    data = tab.member(z, name, limit=4_000_000)
    lines = data[:1024].split(b"\0", 1)[0].decode("latin1").splitlines()
    h = dict(s.split("=", 1) for s in lines if "=" in s)
    expected = {
        "VER": "9",
        "VERPROG": "V5.3.2",
        "NC": "1",
        "NBH": "1024",
        "NBA": "2",
        "NBD": "39",
        "YO0": "0",
        "YU0": "mV",
        "ADCMAX": "32767",
    }
    check(h.items() >= expected.items(), "Unexpected WCP layout")
    points = 256 * int(h["NBD"])
    stride = 1024 + 2 * points
    count = int(h["NR"])
    check(
        len(data) == 1024 + count * stride and max(ids) < count,
        "Unexpected record extent",
    )
    rec = np.dtype(
        {
            "names": ["status", "vmax", "raw"],
            "formats": ["S12", "<f4", ("<i2", points)],
            "offsets": [0, 24, 1024],
            "itemsize": stride,
        }
    )
    rows = np.frombuffer(data, dtype=rec, count=count, offset=1024)[ids]
    check(
        np.all(rows["status"] == b"ACCEPTEDTEST") and np.all(rows["vmax"] == 10),
        "Unexpected records",
    )
    raw = rows["raw"].astype(float)
    gain = float(h["YG0"].replace(",", "."))
    scale = rows["vmax"].astype(float) / ((int(h["ADCMAX"]) + 1) * gain)
    return h, raw, gain, scale


def agreement(raw, scale, h, target):
    """Header check and a separate exploratory search for a common zero convention."""
    peak = raw.max(1)
    half = 0.5 * 10 ** (np.floor(np.log10(target)) - 3)

    def fit(zero):
        return np.abs((peak - zero) * scale - target) <= half + 1e-9

    ref = int(h["YR0"])
    check(ref < 0 or int(h["NZ"]) == 1, "Unsupported reference averaging")
    recorded = fit(int(h["YZ0"]) if ref < 0 else raw[:, ref])
    # Search using the first ten rows only. An alternative zero may be
    # an integer count or a common sample position in the first 100 points.
    lo, hi = (
        (peak - (target + half) / scale)[:10],
        (peak - (target - half) / scale)[:10],
    )
    bottom, top = int(np.ceil(lo.max() - 1e-8)), int(np.floor(hi.min() + 1e-8))
    fixed = [fit(c) for c in range(bottom, top + 1)]
    choices = fixed + [fit(raw[:, p]) for p in range(100)]
    candidates = [v for v in choices if v[:10].all()]
    held = int(candidates[0][10:].sum()) if len(candidates) == 1 else None
    return int(recorded.sum()), held


def compare(z):
    tables = published(z)
    books = {
        (m[1], int(m[2])): name
        for name in z.namelist()
        if (m := tab.FILE.fullmatch(name))
    }
    check(set(books) == set(tables), "Unexpected book labels")
    traces = {
        (m[1], int(m[2])): name for name in z.namelist() if (m := RAW.fullmatch(name))
    }
    check(
        len(traces) == 10 and traces.keys() <= tables.keys(), "Unexpected WCP overlap"
    )
    by_setting = {}
    for key, trace in traces.items():
        book = books[key]
        ids, peaks, mn, coefficient = references(z, book)
        h, x, gain, scale = wcp(z, trace, ids)
        strict = strict_names(trace, book, h)
        header, held = agreement(x, scale, h, peaks)
        published_matches = int((np.abs(tables[key] - mn) <= 0.0001).sum())
        label = f"YG0={gain:g}_workbook_multiplier={coefficient:g}"
        for sub in ["all_folders", label] + (
            ["date_side_and_age_labels_agree"] if strict else []
        ):
            counts = by_setting.setdefault(sub, Counter())
            counts["folders"] += 1
            counts["cells"] += len(mn)
            counts["cached_mN_matched_cells"] += published_matches
            counts["header_peak_mV_matched_cells"] += header
            counts["all_cells_mN_match_folders"] += int(published_matches == 20)
            counts["all_cells_header_and_mN_match_folders"] += int(
                header == published_matches == 20
            )
            counts["one_exploratory_candidate_folders"] += int(held is not None)
            counts["all_last_ten_exploratory_mV_match_folders"] += int(held == 10)
            counts["all_cells_exploratory_and_mN_match_folders"] += int(
                held == 10 and published_matches == 20
            )
    return {
        "paired_table_labels": len(tables),
        "published_band_first_ten_rows": BAND,
        "mN_tolerance": 0.0001,
        "mV_tolerance": "half the last place at 4 significant digits, inclusive",
        "summary": by_setting,
    }


def analyze(path):
    with Path(path).open("rb") as f:
        data = f.read(tab.SIZE + 1)
    check(
        len(data) == tab.SIZE and hashlib.sha256(data).hexdigest() == tab.DIGEST,
        "Archive hash or size mismatch",
    )
    with ZipFile(BytesIO(data)) as z:
        return compare(z)
