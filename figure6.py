"""Beccari et al. Figure 6 and the separate Figure 7E endpoint (CC BY 4.0)."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from math import exp, fsum
from pathlib import Path
from statistics import mean, median
from urllib.request import urlopen
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np
from PIL import Image
from scipy.optimize import brentq

from kymographs import describe


SOURCE = json.loads(Path(__file__).with_name("figure6_sources.json").read_text("utf-8"))
BASE = "https://zenodo.org/api/records/15346391/files/"
WORKBOOK = "Beccari_et_al_RawData.xlsx"


def verified_file(folder, name, download=False):
    """Never execute workbook code, overwrite user files, or access other URLs."""
    expected = SOURCE["sha256"][name]
    path = Path(folder) / name
    if path.exists():
        raw = path.read_bytes()
    elif download:
        with urlopen(BASE + name + "/content", timeout=60) as response:
            raw = response.read(2_000_000)
        if sha256(raw).hexdigest() != expected:
            raise ValueError(f"Download failed SHA-256 verification: {name}")
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as handle:
            handle.write(raw)
    else:
        raise FileNotFoundError(f"{path} missing. Supply the dataset or use --download.")
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"Local file differs from the pinned version: {name}")
    return raw


def numeric_cells(raw, sheet="Figure6"):
    """Read only specified sheets of the pinned XLSX. Preserve source decimals."""
    index = {"Figure 1 - Behavioral": 1, "Figure6": 7, "Figure7": 8}[sheet]
    with ZipFile(BytesIO(raw)) as archive:
        wb = ElementTree.fromstring(archive.read("xl/workbook.xml"))
        if wb.findall(".//{*}sheet")[index-1].get("name") != sheet:
            raise ValueError("Unexpected workbook layout.")
        xml = ElementTree.fromstring(archive.read(f"xl/worksheets/sheet{index}.xml"))
        return {c.get("r"): Fraction(c.findtext("{*}v")) for c in xml.findall(".//{*}c")
                if c.get("t", "n") == "n" and c.findtext("{*}v") is not None}


def derivative_certificate(wt, ko):
    """Count sign runs of the exact piecewise-linear transform in METHODS.md."""
    jumps = defaultdict(Fraction)
    for speeds, sign in ((ko, 1), (wt, -1)):
        for speed in speeds:
            if speed <= 0:
                raise ValueError("All recorded speeds must be positive.")
            u = Fraction(1) / speed
            jumps[u] += sign * u / len(speeds)
    height = slope = previous = Fraction(0)
    signs, counts = [], [0, 0, 0]
    for t, jump in sorted(jumps.items()):
        height += slope * (t - previous)
        direction = int(height > 0) - int(height < 0)
        counts[direction + 1] += 1
        if direction and (not signs or direction != signs[-1]):
            signs.append(direction)
        previous, slope = t, slope + jump
    # Beyond the last knot the function is affine. Its only crossing may
    # be in this tail, e.g. when replacing each group by its mean.
    if slope > 0 and signs and signs[-1] < 0:
        signs.append(1)
    if signs != [-1, 1] or slope <= 0:
        raise ValueError("Could not certify a single peak for this input.")
    return dict(negative_zero_positive_knots=counts, tail_slope=float(slope))


def peak_score(wt, ko):
    """Scenario only. Weight each anterograde speed record equally."""
    result = derivative_certificate(wt, ko)
    u, v = ([1 / float(x) for x in values] for values in (wt, ko))

    def average(xs, s, order):
        return fsum(x**order * exp(-s*x) for x in xs) / len(xs)

    def derivative(s):
        return average(v, s, 1) - average(u, s, 1)

    upper = 1.0
    while derivative(upper) > 0:
        upper *= 2
    peak = brentq(derivative, 0, upper)
    return dict(**result, s_um_s=peak,
                difference=average(u, peak, 0) - average(v, peak, 0))


def worksheet(raw):
    cells = numeric_cells(raw)

    def speeds(column, end):
        return [cells[f"{column}{i}"] for i in range(3, end+1)]

    def values(row, cols="GHIJ"):
        return [float(cells[f"{c}{row}"]) for c in cols]

    def summary(xs):
        return dict(records=len(xs), mean=float(mean(xs)), median=float(median(xs)))

    wt, ko = speeds("A", 507), speeds("B", 209)
    groups = {}
    for i, (group, forward, reverse) in enumerate(
            (("WT", wt, speeds("C", 220)), ("KO", ko, speeds("D", 98)))):
        moving, paused = values(7+i), values(7+i, "KLMN")
        if any(abs(m+p-100) > 1e-8 for m, p in zip(moving, paused)):
            raise ValueError("Moving and paused fractions should be complementary.")
        groups[group] = dict(moving_pct=moving, mean_moving_pct=mean(moving),
                             mean_paused_pct=mean(paused), mean_forward_pct=mean(values(3+i)),
                             forward_um_s=summary(forward), reverse_um_s=summary(reverse))
    x, y = values(7), values(8)
    omitted = [mean(x[:i]+x[i+1:])-mean(y[:j]+y[j+1:]) for i, j in product(range(4), repeat=2)]
    return dict(groups=groups, moving_WT_minus_KO_pp=mean(x)-mean(y),
                omit_one_each_pp=[min(omitted), max(omitted)],
                speed_scenarios=dict(empirical=peak_score(wt, ko),
                                     means_only=peak_score([mean(wt)], [mean(ko)]),
                                     rescaled_KO=peak_score([v*mean(wt)/mean(ko) for v in ko], ko)))


def growth_ceiling(wt_regrowth, ko_stall, ko_fragment):
    """Fixed-denominator arithmetic only. Units are percentage points."""
    if (not wt_regrowth or len(ko_stall) != len(ko_fragment) or not ko_stall
            or any(not 0 <= x <= 100 for x in wt_regrowth)
            or any(not (0 < s <= 100 and 0 <= f <= 100-s)
                   for s, f in zip(ko_stall, ko_fragment))):
        raise ValueError("Expected valid percentages with nonzero stalled fractions.")
    upper = [100-s for s in ko_stall]
    # Do not assume that columns in different groups form matched pairs.
    ranges = []
    for converted in (0., .25, .5, .75, 1.):
        required = [max(0., (target-(100-s-(1-converted)*f))/s)
                    for target, (s, f) in product(wt_regrowth, zip(ko_stall, ko_fragment))]
        ranges.append(dict(fragmented_to_growing_fraction=converted,
                           stalled_to_growing_fraction_range=[min(required), max(required)]))
    return dict(growth_upper_pct_if_stalls_fixed=upper,
                minimum_WT_minus_upper_pp=min(wt_regrowth)-max(upper),
                conditional_requirements=ranges)


def figure7(raw):
    """Growth at 0–24 h after axotomy, a different assay from Figure 6."""
    cells = numeric_cells(raw, "Figure7")
    groups = {}
    for row, name in enumerate(("WT", "KO", "KO_TBN", "KO_WT_STMN2"), 3):
        values = {key: [float(cells[f"{col}{row}"]) for col in cols]
                  for key, cols in (("growing", "KL"), ("stalled", "MN"),
                                    ("fragmented", "OP"))}
        if any(abs(sum(triplet)-100) > .0151 for triplet in zip(*values.values())):
            raise ValueError("Growth categories must sum to 100 within rounding.")
        groups[name] = values
    ceiling = growth_ceiling(groups["WT"]["growing"], groups["KO"]["stalled"],
                             groups["KO"]["fragmented"])
    return dict(groups_pct=groups, **ceiling)


def analyze(folder, download=False):
    raw_book = verified_file(folder, WORKBOOK, download)
    book = worksheet(raw_book)
    images = {}
    for name in SOURCE["sha256"]:
        if name.endswith(".tif"):
            raw = verified_file(folder, name, download)
            with Image.open(BytesIO(raw)) as im:
                images[name] = np.array(im, dtype=np.float64)
    return dict(source=SOURCE, worksheet=book, kymographs=describe(images),
                separate_Fig7E_24h=figure7(raw_book))
