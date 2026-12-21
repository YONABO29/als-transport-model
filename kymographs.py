"""Spatial recurrence and continuous brightness in a kymograph.

These are position statistics of a binary image. They do not identify
individual vesicles, enzyme activity, direction or an arrival flux.
"""
from itertools import permutations, product
from math import comb, fsum, isfinite
from statistics import mean

import numpy as np
from scipy.ndimage import gaussian_filter1d


def bright_pixels(image, fraction=0.1, smooth=1.5, background=12.0, *,
                  center=False, crop=0):
    """Select the top k columns per row. Filtering never mixes time points."""
    x = np.asarray(image, dtype=np.float64)
    if (x.ndim != 2 or not np.isfinite(x).all() or not 0 < fraction < 1
            or not (isfinite(smooth) and isfinite(background))
            or min(smooth, background, crop) < 0 or 2 * crop >= x.shape[1]):
        raise ValueError("Invalid image or filter settings.")
    signals = gaussian_filter1d(x, smooth, axis=1) if smooth else x.copy()
    if background:
        signals -= gaussian_filter1d(x, background, axis=1)
    if crop:
        signals = signals[:, crop:-crop]
    if center:
        signals -= np.median(signals, axis=0, keepdims=True)
    n = signals.shape[1]
    k = round(n * fraction)
    if not 0 < k < n:
        raise ValueError("Top fraction rounds to an empty or full row.")
    edges = np.partition(signals, (n-k-1, n-k), axis=1)
    if np.any(edges[:, n-k-1] == edges[:, n-k]):
        raise ValueError("A tie at the cutoff would require a tie-breaking rule.")
    return signals >= edges[:, n-k, None]


def _shape(mask, gap):
    if (mask.ndim != 2 or mask.dtype != np.bool_
            or not isinstance(gap, int) or not 0 < gap < len(mask)):
        raise ValueError("Expected a 2D boolean mask and a valid positive lag.")
    rows, width = mask.shape
    k = int(mask[0].sum())
    if not 0 < k < width or np.any(mask.sum(axis=1) != k):
        raise ValueError("Select an equal, nontrivial count in every row.")
    return rows, k, k / width


def _continuous(mask, gap, k):
    """Fraction of selected starts present in all gap+1 rows, same column."""
    # Prepending zero makes the first interval start at row zero.
    cumulative = np.pad(mask.cumsum(axis=0), ((1, 0), (0, 0)))
    w = gap + 1
    hits = np.count_nonzero(cumulative[w:] - cumulative[:-w] == w)
    return hits / ((len(mask) - gap) * k)


def measures(mask, gap=64):
    """Two endpoint statistics and a whole-window control vs random row order."""
    n, k, p = _shape(mask, gap)
    counts = mask.sum(axis=0)
    any_pair = float(counts @ (counts - 1)) / (n * (n - 1) * k)
    lagged = int((mask[gap:] & mask[:-gap]).sum()) / ((n-gap) * k)
    h = (any_pair - p) / (1-p)
    h_lag = (lagged - p) / (1-p)
    observed = _continuous(mask, gap, k)
    choose = comb(n, gap + 1)
    expected = fsum(comb(int(c), gap + 1) / choose for c in counts) / k
    return dict(H=h, H_lag=h_lag, H_lag_minus_H=h_lag-h,
                continuous=observed, shuffled=expected, excess=observed-expected)


def block_excess(mask, *, tail=False):
    """All 120 permutations of five intact 32-row blocks, gap fixed at 64."""
    if len(mask) < 160:
        raise ValueError("Need at least 160 rows.")
    _, k, _ = _shape(mask, 64)
    cut = mask[-160:] if tail else mask[:160]
    blocks = cut.reshape(5, 32, -1)
    # Each window intersects exactly three adjacent blocks. Each ordered
    # triple occurs equally often over all 120 orders and starting blocks.
    expected = mean(_continuous(blocks[list(order)].reshape(96, -1), 64, k)
                    for order in permutations(range(5), 3))
    return _continuous(cut, 64, k) - expected


def describe(images):
    """Summarize the deposited examples, never treating pixels as replicates."""
    groups = ("WT", "KO")
    rows = []
    for name, image in sorted(images.items()):
        group, _, field, suffix = name.removeprefix("Fig6_Kymo_NMNAT2_").split("_")
        if group not in groups:
            raise ValueError("Unrecognized image group.")
        mask = bright_pixels(image)
        row = dict(file=name, group=group, field=field, rows=mask.shape[0],
                   width=mask.shape[1], **measures(mask))
        row["block_first"] = block_excess(mask)
        row["block_last"] = block_excess(mask, tail=True)
        for gap in (8, 16, 32, 96):
            row[f"excess_{gap+1}"] = measures(mask, gap)["excess"]
        for label, options in (("centered", dict(center=True)), ("cropped", dict(crop=32))):
            row[label] = measures(bright_pixels(image, **options))["excess"]
        rows.append(row)

    def group_average(records, key, group, by_field=False):
        items = [r for r in records if r["group"] == group]
        if not by_field:
            return mean(r[key] for r in items)
        return mean(mean(r[key] for r in items if r["field"] == field)
                    for field in sorted({r["field"] for r in items}))

    metadata = {"file", "group", "field", "rows", "width"}
    metrics = [key for key in rows[0] if key not in metadata]
    means = {g: {m: group_average(rows, m, g) for m in metrics} for g in groups}
    diff = {m: means["KO"][m] - means["WT"][m] for m in metrics}
    fields = {m: group_average(rows, m, "KO", True) - group_average(rows, m, "WT", True)
              for m in metrics}
    sweep = []
    for frac, smooth, bg in product((.05, .1, .2), (0, 1.5, 3), (0, 12, 24)):
        records = []
        for row in rows:
            mask = bright_pixels(images[row["file"]], frac, smooth, bg)
            records.append(dict(group=row["group"], **measures(mask)))
        change = {m: group_average(records, m, "KO") - group_average(records, m, "WT")
                  for m in records[0] if m != "group"}
        sweep.append(dict(fraction=frac, smooth=smooth, background=bg, **change))
    return dict(by_image=rows, means=means, KO_minus_WT=diff,
                group_filename_numbers_equally=fields, filter_grid_KO_minus_WT=sweep)
