"""Ordinal mouse grasping records, separate from cultured-neuron assays."""
from figure6 import WORKBOOK, numeric_cells, verified_file


def overlap_bounds(n, a, b):
    """Sharp intersection bounds for two subsets of the SAME n units."""
    if (not all(type(x) is int for x in (n, a, b)) or n < 1
            or not 0 <= a <= n or not 0 <= b <= n):
        raise ValueError("Require integer counts in a common nonempty cohort.")
    return [max(0, a+b-n), min(a, b)]


def thresholds(scores):
    """Nested counts, without assuming equal spacing of categories."""
    scores = list(scores)
    if not scores or any(x not in (0, 1, 2, 3) for x in scores):
        raise ValueError("Expected a nonempty set of grasping scores from 0 to 3.")
    return [sum(x >= k for x in scores) for k in (1, 2, 3)]


def _column(index):
    if index <= 26:
        return chr(64+index)
    hi, lo = divmod(index-1, 26)
    return chr(64+hi) + chr(65+lo)


def summarize(folder):
    """The order of columns is not used as a longitudinal matching key."""
    raw = verified_file(folder, WORKBOOK)
    cells = numeric_cells(raw, "Figure 1 - Behavioral")
    groups = {}
    for label, offset, n in (("WT", 2, 12), ("Het", 16, 14), ("KO", 30, 12)):
        series = []
        for row in range(3, 10):
            sides = []
            for start in (offset, offset+42):
                values = [cells.get(_column(j)+str(row)) for j in range(start, start+14)]
                if any(v is None for v in values[:n]) or any(v is not None for v in values[n:]):
                    raise ValueError("Unexpected block of scores.")
                sides.append(thresholds(values[:n]))
            if sides[1] != [n]*3 or row == 3 and sides[0] != [n]*3:
                raise ValueError("Check right-side and baseline scores.")
            series.append(sides[0])
        both = [overlap_bounds(n, a, b) for a, b in zip(series[5], series[6])]
        groups[label] = dict(n_records_per_week=n, left_counts=series,
                             weeks_5_and_6_if_same_units=both)
    return dict(sheet="Figure 1 - Behavioral, grasping score (Fig. 1D)",
                status="Records only. No identifiers for pairing. No treatment comparison.",
                weeks=["baseline", 1, 2, 3, 4, 5, 6],
                thresholds=["at least slight curl", "at least weak grip", "normal grip"],
                right_control="All recorded scores are 3.", groups=groups)
