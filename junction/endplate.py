"""Fig. 6d,e of Picchiarelli et al. (2019). Human muscle x neuron combinations.

The numbers transcribed here are the printed *lower* two stack percentages, plus
endplate counts from Supplementary Table 4. Compare against raster boundaries
independently. Labels do not sum exactly to 100. No raw measurements are inferred.
"""

import io
import re

import numpy as np

from .sources import require

# Each tuple: myotube, motor neuron, diffuse %, aligned %, endplate N, bar center x
# (x on the 800-pixel preview, scaled back to the published 1400-pixel raster).
PANELS = {
    "6d": [
        ("CNTL1", "CNTL1", 12, 15, 99, 567),
        ("CNTL1", "FUS1", 16, 50, 74, 601),
        ("FUS1", "CNTL1", 50, 18, 226, 635),
        ("FUS1", "FUS1", 69, 29, 52, 668),
        ("CNTL1", "FUS2", 29, 6, 35, 702),
        ("FUS2", "CNTL1", 42, 16, 19, 736),
        ("FUS2", "FUS2", 38, 23, 93, 769),
    ],
    "6e": [
        ("CNTL3", "CNTL3", 25, 30, 273, 130),
        ("CNTL3", "FUS1", 61, 28, 73, 178),
        ("FUS1", "CNTL3", 65, 29, 381, 226),
        ("FUS1", "FUS1", 90, 8, 285, 274),
    ],
}
# Horizontal axis of the 100% stacked chart as (top row, bottom row), in source pixels.
SCALES = {"6d": (886, 1214), "6e": (1512, 1843)}


def read_bar_boundaries(image, tag, preview_x):
    """Measure the two lowest internal black separators, independently of label values."""
    top, bottom = SCALES[tag]
    x = int(preview_x * 1.75)
    interior = image[top + 3 : bottom - 3, x - 15 : x + 16]
    dark = np.quantile(interior.mean(2), 0.80, axis=1) < 60
    ys = np.flatnonzero(dark) + 3
    cuts = [np.mean(group) for group in np.split(ys, np.where(np.diff(ys) > 1)[0] + 1) if len(group)]
    require(cuts, "Expected at least one separator")
    # The thinnest upper stack of the double-mutant 6e bar merges with its top border.
    return 100 * cuts[-1] / (bottom - top), (
        100 * cuts[-2] / (bottom - top) if len(cuts) > 1 else None
    )


def contrasts(vals, label_radius):
    """Order CC, C-muscle/mutant-neuron, mutant-muscle/C-neuron, both mutant."""
    cc, muscle_control, neuron_control, mm = vals
    gap = cc - max(muscle_control, neuron_control)
    return {
        "both_control": cc,
        "only_muscle_control": muscle_control,
        "only_neuron_control": neuron_control,
        "both_mutant": mm,
        "both_minus_higher_mixed_pp": gap,
        "lower_gap_label_stress_pp": gap - 2 * label_radius,
        "additive_interaction_pp": cc - muscle_control - neuron_control + mm,
    }


def analyze(path, notes):
    import pymupdf
    from PIL import Image

    with pymupdf.open(notes) as supp:
        text = "".join("".join(supp[p].get_text().split()) for p in (7, 8))
    sizes = [
        (a, b, int(n))
        for a, b, n in re.findall(r"((?:CNTL|FUS)\d)MT\+((?:CNTL|FUS)\d)MN\(3-(\d+)\)", text)
    ]
    with pymupdf.open(path) as doc:
        page = doc[36]
        require("Figure 6." in page.get_text(), "Unexpected figure page")
        ids = [im[0] for im in page.get_images() if im[2:4] == (1400, 2100)]
        require(len(ids) == 1, "Figure 6 raster missing")
        raw = doc.extract_image(ids[0])["image"]
    with Image.open(io.BytesIO(raw)) as im:
        image = np.asarray(im.convert("RGB"))

    bars = {}
    panels = {}
    for tag, entries in PANELS.items():
        series = []
        for mt, mn, diffuse, aligned, n, x in entries:
            require(sizes.pop(0) == (mt, mn, n), "Unexpected Table 4 count or label")
            loose, strict = 100 - diffuse, 100 - diffuse - aligned
            a, b = read_bar_boundaries(image, tag, x)
            require(abs(a - loose) <= 1.2, "Check lower separator against diffuse label")
            if b is None:
                require(tag == "6e" and mt == mn == "FUS1", "Missing upper separator")
            else:
                require(abs(b - strict) <= 2.1, "Check upper separator against aligned label")
            series.append(
                {
                    "muscle": mt,
                    "neuron": mn,
                    "endplates": n,
                    "cultures": 3,
                    "diffuse_label": diffuse,
                    "aligned_label": aligned,
                    "non_diffuse": loose,
                    "dense_or_complex_by_complement": strict,
                    "non_diffuse_raster": a,
                    "dense_or_complex_raster": b,
                }
            )
        bars[tag] = series
        for k, indices in enumerate(
            ((0, 1, 2, 3), (0, 4, 5, 6)) if tag == "6d" else ((0, 1, 2, 3),)
        ):
            result = {}
            for field, r in (("non_diffuse", 1), ("dense_or_complex_by_complement", 2)):
                result[field] = contrasts([series[i][field] for i in indices], r)
            result["min_gap_under_any_aligned_weight_pp"] = min(
                v["lower_gap_label_stress_pp"] for v in result.values()
            )
            panels[f"{tag}_FUS{k + 1}"] = result
    # Sum the visible upper printed values as a separate reading convention.
    upper = [39 + 5, 9, 4, 0.5]
    for r, u in zip(bars["6e"], upper, strict=True):
        r["upper_printed_sum"] = u
        r["all_displayed_sum"] = u + r["diffuse_label"] + r["aligned_label"]
    panels["6e_FUS1"]["upper_printed_gap_pp"] = upper[0] - max(upper[1:3])
    return {
        "source": ["endplate", "endplate_notes"],
        "unit": "approximate percent of endplates",
        "bars": bars,
        "contrasts": panels,
    }
