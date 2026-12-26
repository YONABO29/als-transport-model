"""Ogura et al. 2018, doi:10.15082/jsnt.35.2_118, pp. 119–120.

Read score categories in Fig. 1, not elapsed times, grip or Fig. 2.
Each row is an item, not a participant. Retain a separate residual status
when a mark falls beyond 1. Zero is used only to reconcile the total score.
The earlier report (2017) may overlap. Do not combine participant counts.
"""

import re
from itertools import product

import numpy as np
import pymupdf

from junction.sources import require


def article_totals(doc):
    a, b = ["".join(doc[i].get_text().split()) for i in (1, 2)]
    require(
        "Lightblueline:righthandscoreafter" in a and "Pinkline:lefthandscoreafter" in a,
        "Check legend",
    )
    # The printed sentence spans two pages and is interrupted by the figure legend.
    text = a.split("ABFig.1")[0] + b.split("歩行評価")[0]
    values = re.findall(
        r"症例[12]において，評価初回（右）(\d+)点（左）(\d+)点最終（右）(\d+)点（左）(\d+)点",
        text,
    )
    require(len(values) == 2, "Check Japanese totals")
    return np.array(values, dtype=int).reshape(2, 2, 2).transpose(0, 2, 1)


def cells(image, index, side, x_offset, y_offset):
    """Sample the two colored marks in each of ten rows for one hand."""
    # B-R for the right hand, R-B for the left hand. Cast before subtraction.
    chroma = image[:, :, 2] - image[:, :, 0]
    if side == 1:
        chroma = -chroma
    # A score-10 cell starts near x = 590. The far right residual has width
    # similar to the remaining cells. The plates have subtly different grids.
    roi = []
    for i in range(10):
        row = []
        y = round(117 + (2 * i + side) * 44.9) + y_offset
        for j in range(11):
            x = round(590 + 2 * index + j * 90) + x_offset
            row.append(chroma[y - 18 : y + 17, x - 20 : x + 21])
        roi.append(row)
    return np.stack(roi)


def read(roi, side, min_chroma, min_count):
    """A single marked cell means equal item scores. Check against totals later."""
    scores = []
    for row in roi:
        counts = (row > min_chroma).sum(axis=(1, 2))
        candidates = np.flatnonzero(counts > min_count)
        require(len(candidates) in (1, 2), "Ambiguous item markers")
        if len(candidates) == 1:
            before = after = int(candidates[0])
        else:
            # Blue vs light blue, red vs pink. Select independently of
            # printed totals and without assuming a direction of change.
            colors = np.percentile(row[candidates], 96, axis=(1, 2))
            require(abs(colors[0] - colors[1]) > 15, "Inspect color separation")
            channel_order = np.argsort(colors)
            if side == 1:
                channel_order = channel_order[::-1]
            before, after = candidates[channel_order]
        scores.append([10 - before, 10 - after])
    return np.array(scores, int)


def summary(scores):
    b, a = scores[..., 0], scores[..., 1]
    up = (a > b).sum(axis=-1)
    down = (a < b).sum(axis=-1)
    same = (a == b).sum(axis=-1)
    return {
        "totals_rose": int((a.sum(axis=-1) > b.sum(axis=-1)).sum()),
        "hands_with_any_loss": int((down > 0).sum()),
        "hands_with_any_gain": int((up > 0).sum()),
        "by_panel_and_hand_in_print_order": {
            "up": up.tolist(),
            "down": down.tolist(),
            "same": same.tolist(),
        },
        "all_item_hands": {
            "up": int(up.sum()),
            "down": int(down.sum()),
            "same": int(same.sum()),
            "from_residual_to_numbered": int(((b == 0) & (a > 0)).sum()),
            "from_numbered_to_residual": int(((b > 0) & (a == 0)).sum()),
            "residual_both": int(((b == 0) & (a == 0)).sum()),
        },
        "item_numbers_with_loss_on_both_sides_in_same_panel": (
            np.flatnonzero(((a < b).all(axis=1)).any(axis=0)) + 1
        ).tolist(),
    }


def analyze(path):
    with pymupdf.open(path) as doc:
        totals = article_totals(doc)
        images = []
        for item in doc[1].get_images():
            p = pymupdf.Pixmap(doc, item[0])
            images.append(
                np.frombuffer(p.samples, dtype=np.uint8)
                .reshape(p.height, p.width, 3)
                .astype(np.int16)
            )
    require(
        [im.shape[:2] for im in images] == [(999, 1628), (1001, 1629)],
        "Check plate sizes",
    )
    reads = []
    for dx, dy in product([-2, 0, 2], repeat=2):
        regions = [
            [cells(img, i, side, dx, dy) for side in (0, 1)]
            for i, img in enumerate(images)
        ]
        for cut, n in product([32, 35, 38], [48, 55, 62]):
            s = np.array(
                [
                    [read(r, side, cut, n) for side, r in enumerate(pair)]
                    for pair in regions
                ]
            )
            reads.append(s)
    require(np.array_equal(reads[0].sum(axis=2), totals), "Check printed totals")
    return {
        "doi": "10.15082/jsnt.35.2_118",
        "checks": len(reads),
        "all_item_scores_agree": sum(np.array_equal(s, reads[0]) for s in reads),
        "all_eight_totals_agree": sum(
            np.array_equal(s.sum(axis=2), totals) for s in reads
        ),
        "results": summary(reads[0]),
    }
