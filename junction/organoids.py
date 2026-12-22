"""Vector-plot estimates, Gao et al. (2024), Document S2, pp. 5, 10 and 30.

The source is a published figure, not the underlying dataset. Group summary
estimates from the bar tops are primary. Marker reconstruction is a sensitivity
analysis with thresholds chosen after inspection. No paired observations
between panels, drug specificity or independent patient sampling are assumed.
"""

import math
from statistics import mean, median, stdev

from .sources import require

# panel, left edge of tick stroke, y origin, top labelled frequency.
PANELS = (
    ("H", 251.57, 553.30, 15),
    ("I", 379.05, 552.66, 20),
    ("J", 251.26, 689.44, 15),
    ("K", 379.28, 688.39, 25),
)
COLORS = ("black", "cyan", "orange", "white")
CONDITIONS = ("vehicle", "G6414_1", "G6414_2", "G6414_3")


def color_name(fill):
    if fill is None:
        return None
    r, g, b = fill[:3]
    if max(fill) < 0.08:
        return "black"
    if min(fill) > 0.95:
        return "white"
    if r < 0.08 and 0.65 < g < 0.85 and b > 0.85:
        return "cyan"
    if r > 0.9 and 0.50 < g < 0.65 and b < 0.20:
        return "orange"
    return None


def extract(panel, tick_x, bottom, top, paths):
    ticks = []
    for p in paths:
        r = p["rect"]
        if (
            abs(r.x0 - tick_x) < 0.05
            and 2.5 < r.width < 3
            and r.height < 0.01
            and bottom - 69 < r.y0 < bottom + 0.1
            and p["type"] == "s"
        ):
            ticks.append(r.y0)
    ticks.sort(reverse=True)
    require(len(ticks) == 1 + top // 5, f"Fig 5{panel}: tick count")
    origin = ticks[0]
    scale = (origin - ticks[-1]) / top
    require(
        abs(origin - bottom) < 0.02
        and max(abs((origin - y) / scale - 5 * i) for i, y in enumerate(ticks)) < 0.002,
        f"Fig 5{panel}: tick alignment",
    )
    bars = []
    for path in paths:
        r = path["rect"]
        color = color_name(path["fill"])
        # Ignore the black frame around each white bar, which is a separate path.
        if (
            tick_x + 5 < r.x0 < tick_x + 97
            and 6.7 < r.width < 7.5
            and abs(r.y1 - origin) < 0.61
            and 2.3 < r.height < 31
            and color is not None
            and not (color == "black" and len(path["items"]) > 1)
        ):
            bars.append((r, color))
    bars.sort(key=lambda rc: rc[0].x0)
    require(tuple(x[1] for x in bars) == COLORS * 2, f"Fig 5{panel}: bar order {bars}")
    for i, (r, color) in enumerate(bars):
        # Independent graphical check against the midpoint of the symmetric SEM marks.
        # These are from the same figure, not independent observations.
        candidates = []
        for p in paths:
            e = p["rect"]
            if (
                3.3 < e.width < 3.75
                and abs(e.x0 + e.x1 - r.x0 - r.x1) < 0.2
                and abs(e.y0 + e.y1 - 2 * r.y0) < 0.32
                and color_name(p["fill"] or p["color"]) == "black"
                and len(p["items"]) in (5, 18)
            ):
                candidates.append((e.y0 + e.y1) / 2)
        require(len(candidates) == 1, f"Fig 5{panel}: error mark {i}")
        estimate = (origin - r.y0) / scale
        mid_estimate = (origin - candidates[0]) / scale
        require(abs(estimate - mid_estimate) < 0.05, f"Fig 5{panel}: midpoint {i}")
        yield {
            "panel": "5" + panel,
            "model": ("C9ISO", "C9ALS")[i // 4],
            "group": CONDITIONS[i % 4],
            "color": color,
            "tick_zero_pt": origin,
            "pt_per_unit": scale,
            "bar_top_pt": r.y0,
            "contractions_per_min_est": estimate,
            "sem_center_readback": mid_estimate,
        }


def contrasts_from_bars(rows, field):
    a = {(x["panel"], x["model"], x["group"]): x[field] for x in rows}
    for time, base, glu in (("18h", "5H", "5I"), ("5d", "5J", "5K")):
        for model in ("C9ISO", "C9ALS"):
            for group in CONDITIONS:
                b, g = a[base, model, group], a[glu, model, group]
                bv, gv = a[base, model, "vehicle"], a[glu, model, "vehicle"]
                yield {
                    "duration": time,
                    "model": model,
                    "group": group,
                    "baseline_est": b,
                    "glu_est": g,
                    "glu_minus_baseline_est": g - b,
                    "baseline_minus_vehicle_est": b - bv,
                    "glu_minus_vehicle_est": g - gv,
                    "increment_minus_vehicle_increment_est": (g - b) - (gv - bv),
                }


BLUE = "C9n1"
RED = "C9n6"
GREEN = "C9n3"


def bar_centers(paths, x0, origin):
    positions = []
    for p in paths:
        r = p["rect"]
        color = color_name(p["fill"])
        if (
            x0 + 5 < r.x0 < x0 + 97
            and abs(r.y1 - origin) < 0.61
            and 6.7 < r.width < 7.5
            and 2.3 < r.height < 31
            and color is not None
            and not (color == "black" and len(p["items"]) > 1)
        ):
            positions.append((r.x0 + r.x1) / 2)
    require(len(positions) == 8, "Expected 8 bar centers")
    return sorted(positions)


def published_sem(paths, xc, top, scale):
    # Black SEM marks have 0.592 pt cap thickness except one line-only path.
    out = []
    for p in paths:
        r = p["rect"]
        if (
            3.3 < r.width < 3.75
            and abs((r.x0 + r.x1) / 2 - xc) < 0.10
            and abs((r.y0 + r.y1) / 2 - top) < 0.16
            and color_name(p["fill"] or p["color"]) == "black"
            and len(p["items"]) in (5, 18)
        ):
            cap = 0.592 if p["type"] == "f" else 0
            out.append((r.height - cap) / (2 * scale))
    require(len(out) == 1, "Expected one SEM mark")
    return out[0]


def candidates(group, j, center, origin, scale, radius):
    # Complete red circles. The blue/green markers are flattened transparency
    # fragments. Their colors can be mixtures reflecting the bar underneath.
    # PDF drawing sequence is blue, red, green per bar. Group is in paint order.
    red = [
        i
        for i, p, c in group
        if c[0] > 0.9
        and c[1] < 0.4
        and len(p["items"]) == 4
        and all(item[0] == "c" for item in p["items"])
    ]
    require(red, "No red markers for this bar")
    clusters = []
    for i, p, c in group:
        if min(red) <= i <= max(red) + 1 and c[0] > 0.9 and c[1] < 0.4:
            if i in red:
                rect = p["rect"]
                xx, yy = (rect.x0 + rect.x1) / 2, (rect.y0 + rect.y1) / 2
                require(abs(rect.width - 2 * radius) < 0.02, "Red circle radius changed")
                clusters.append([(xx, yy, RED, i, 2 * math.pi)])
            continue
        # Isogenic controls use hollow blue markers, whose outer radius is 4/3
        # the size of filled markers. Other circles are the same size as red.
        r = radius if j >= 4 else radius * 4 / 3
        layer = BLUE if i < min(red) else GREEN
        for it in p["items"]:
            if it[0] not in ("l", "c"):
                continue
            u, v = it[1], it[-1]
            dx, dy = v.x - u.x, v.y - u.y
            length = math.hypot(dx, dy)
            # Most polygon chords span pi/16. Discard very short edges, long
            # straight cuts and impossible Bezier chords. Estimate a center
            # using the chord and the known radius from the red marks.
            if not 0.09 * r < length < (0.235 * r if it[0] == "l" else 1.65 * r):
                continue
            h = math.sqrt(r * r / (length * length) - 0.25)
            xx = (u.x + v.x) * 0.5 - dy * h
            yy = (u.y + v.y) * 0.5 + dx * h
            if abs(xx - center) > 3.75:
                continue
            cluster = next(
                (
                    g
                    for g in clusters
                    if g[0][2] == layer and math.hypot(g[0][0] - xx, g[0][1] - yy) < 0.16
                ),
                None,
            )
            if cluster is None:
                cluster = []
                clusters.append(cluster)
            cluster.append((xx, yy, layer, i, length / r))
    result = []
    for cluster in clusters:
        score = sum(v[4] for v in cluster)
        if score < 1.3:
            continue
        x = median([k[0] for k in cluster])
        y = median([k[1] for k in cluster])
        line = cluster[0][2] + ("ISO" if j < 4 else "")
        # Score is total supporting chord length in radii across all flattened
        # components, not a probability. Duplicate edges can add to the score.
        result.append(
            {
                "line": line,
                "x_offset_pt": x - center,
                "contractions_per_min_est": (origin - y) / scale,
                "chord_score": score,
                "first_path": min(k[3] for k in cluster),
                "last_path": max(k[3] for k in cluster),
            }
        )
    return result


def select_options(all_candidates, blue_min=4.0, green_min=10.0):
    accepted = []
    for p in sorted(all_candidates, key=lambda p: -p["chord_score"]):
        target = {BLUE: blue_min, RED: 6.0, GREEN: green_min}[p["line"].removesuffix("ISO")]
        if p["chord_score"] < target:
            continue
        if any(
            abs(p["contractions_per_min_est"] - k["contractions_per_min_est"]) < 0.05
            and abs(p["x_offset_pt"] - k["x_offset_pt"]) < 0.12
            for k in accepted
        ):
            continue
        accepted.append(p)
    return sorted(accepted, key=lambda p: p["first_path"])


def recover(paths, pn):
    panel, x0, _bottom, top = pn
    rows = list(extract(*pn, paths))
    radius = {"H": 0.990, "I": 0.9395, "J": 0.990, "K": 0.996}[panel]
    scale = rows[0]["pt_per_unit"]
    origin = rows[0]["tick_zero_pt"]
    centers = bar_centers(paths, x0, origin)
    groups = [[] for _ in range(8)]
    for i, p in enumerate(paths):
        r = p["rect"]
        c = p["fill"] or p["color"]
        if not (
            x0 + 3 < r.x0 < x0 + 101
            and origin - scale * top - 2 < r.y0 < origin + 2
            and max(r.width, r.height) < 3.2
            and max(c) - min(c) > 0.02
        ):
            continue
        j = min(range(8), key=lambda j: abs(centers[j] - (r.x0 + r.x1) / 2))
        if abs(centers[j] - (r.x0 + r.x1) / 2) <= 5:
            groups[j].append((i, p, c))
    for j, group in enumerate(groups):
        row = rows[j]
        all_candidates = candidates(group, j, centers[j], origin, scale, radius)
        dots = select_options(all_candidates)
        key = {k: row[k] for k in ("panel", "model", "group")}
        line_data = []
        for line in (BLUE + "ISO", RED + "ISO") if j < 4 else (BLUE, RED, GREEN):
            rates = [p["contractions_per_min_est"] for p in dots if p["line"] == line]
            require(rates, f"{panel} {j} missing {line}")
            line_data.append(
                dict(
                    **key,
                    line=line,
                    marker_count=len(rates),
                    mean_est=mean(rates),
                    median_est=median(rates),
                )
            )
        require(sum(k["marker_count"] for k in line_data) == len(dots), "Line assignment")
        vals = [p["contractions_per_min_est"] for p in dots]
        sem = published_sem(paths, centers[j], row["bar_top_pt"], scale)
        gap = mean(vals) - row["contractions_per_min_est"]
        err = stdev(vals) / math.sqrt(len(vals)) - sem
        require(abs(gap) < 0.030 and abs(err) < 0.015, f"Review {panel} {j} {gap} {err}")
        counts = [
            len(select_options(all_candidates, b, g))
            for b in (3.5, 4.0, 5.0)
            for g in (8.0, 10.0, 12.0)
        ]
        out = dict(
            **key,
            n_markers=len(vals),
            min_markers=min(counts),
            max_markers=max(counts),
            caption_n_max=16 if panel in "HI" else 14,
            point_mean_est=mean(vals),
            bar_mean_est=row["contractions_per_min_est"],
            point_minus_bar_mean_est=gap,
            point_sem_est=sem + err,
            bar_sem_est=sem,
            point_minus_bar_sem_est=err,
            line_equal_mean_est=mean(x["mean_est"] for x in line_data),
        )
        yield [dict(**key, **p) for p in dots], line_data, out


def contrasts_from_markers(line_data):
    subset = {(x["panel"], x["group"], x["line"]): x["mean_est"] for x in line_data}
    for duration, baseline, glu in (("18h", "5H", "5I"), ("5d", "5J", "5K")):
        for group in CONDITIONS[1:]:
            for model, lines in (
                ("C9ALS", [BLUE, RED, GREEN]),
                ("C9ISO", [BLUE + "ISO", RED + "ISO"]),
            ):
                individual = []
                for line in lines:
                    bdiff = subset[baseline, group, line] - subset[baseline, "vehicle", line]
                    gdiff = subset[glu, group, line] - subset[glu, "vehicle", line]
                    item = {
                        "duration": duration,
                        "group": group,
                        "model": model,
                        "line": line,
                        "delta_baseline_est": bdiff,
                        "delta_glu_est": gdiff,
                        "delta_increment_est": gdiff - bdiff,
                    }
                    yield item
                    individual.append(item)
                for selection, chosen in (
                    ("all_equal", individual),
                    ("n1_n6_equal", individual[:2]),
                ):
                    if selection == "n1_n6_equal" and model == "C9ISO":
                        continue
                    yield dict(
                        duration=duration,
                        group=group,
                        model=model,
                        line=selection,
                        **{k: mean(t[k] for t in chosen) for k in item if k.startswith("delta")},
                    )


# Leftmost x in horizontal-axis path for each panel. Values in PDF points.
BLOCKADE_PANELS = (
    ("C9n1ISO", 30.88, 8),
    ("C9n6ISO", 109.36, 8),
    ("C9n1", 189.41, 3),
    ("C9n6", 271.47, 6),
    ("C9n3", 355.45, 5),
)


def blockade(paths, label, x_left, top):
    anchors = [
        i
        for i, p in enumerate(paths)
        if 576 < p["rect"].y0 < 583
        and p["type"] == "s"
        and len(p["items"]) == 4
        and p["items"][-1][0] == "l"
        and abs(p["items"][-1][1].x - x_left) < 0.07
    ]
    require(len(anchors) == 1, "axis not uniquely identified")
    idx = anchors[0]
    x = [v[1].x for v in paths[idx]["items"][:3]]  # curare, Glu, baseline
    ticks = [v[1].y for v in paths[idx + 1]["items"][:-1]]
    y_zero = ticks[-1]
    scale = (ticks[-1] - ticks[0]) / top
    require(abs(y_zero - paths[idx]["rect"].y0) < 0.003, f"{label} origin")
    require(
        max(
            abs(y - ticks[0] - j * (y_zero - ticks[0]) / (len(ticks) - 1))
            for j, y in enumerate(ticks)
        )
        < 0.003,
        f"{label} tick alignment",
    )
    idx += 2
    segments = []
    while paths[idx]["type"] == "s" and len(paths[idx]["items"]) == 1:
        item = paths[idx]["items"][0]
        require(item[0] == "l", f"{label}: unexpected point form")
        segments.append(item[1:])
        idx += 1
    n = len(segments) // 2
    require(len(segments) == 2 * n and 7 <= n <= 9, f"{label} number of paths")
    markers = []
    while paths[idx]["type"] == "s" and len(paths[idx]["items"]) == 4:
        markers.append(paths[idx])
        idx += 1
    require(len(markers) == 3 * n, f"{label}: marker count {len(markers)}")
    for j in range(n):
        (c, g2), (g1, b) = segments[j], segments[n + j]
        require(abs(g1.y - g2.y) < 0.003 and abs(g1.x - g2.x) < 0.003, f"{label} join")
        colors = []
        for col, v in enumerate((c, g1, b)):
            sym = markers[col * n + j]
            rect = sym["rect"]
            require(
                abs(rect.x0 + rect.x1 - 2 * v.x) < 0.008
                and abs(rect.y0 + rect.y1 - 2 * v.y) < 0.008
                and abs(x[col] - v.x) < 0.006,
                f"{label}: line-to-marker mismatch {col}/{j}",
            )
            colors.append(sym["color"])
        require(len(set(colors)) == 1, f"{label}: inconsistent batch color")
        red, green, _blue = colors[0]
        batch = 2 if green > 0.80 else 1 if red < 0.3 else 3
        base, glu, curare = [(y_zero - v.y) / scale for v in (b, g1, c)]
        yield {
            "source_panel": "S3F",
            "line": label,
            "drawn_line_index": j + 1,
            "batch": batch,
            "baseline_est": base,
            "glu_est": glu,
            "curare_est": curare,
            "glu_minus_baseline_est": glu - base,
        }


def marker_sensitivity(dots):
    """Contrast = Glu(t)-Glu(v)-spontaneous(t)+spontaneous(v), in a single line."""
    values = {}
    for d in dots:
        key = (d["panel"], d["group"], d["line"])
        values.setdefault(key, []).append(d["contractions_per_min_est"])
    for time, base, glu in (("18h", "5H", "5I"), ("5d", "5J", "5K")):
        for group in CONDITIONS[1:]:
            for line in (BLUE, RED, GREEN):
                keys = ((glu, group), (glu, "vehicle"), (base, group), (base, "vehicle"))
                parts = [values[p, g, line] for p, g in keys]
                signs = (1, -1, -1, 1)
                estimates = [s * mean(v) for s, v in zip(signs, parts)]
                shifts = []
                for s, v, term in zip(signs, parts, estimates):
                    require(len(v) > 1, "Cannot drop a single marker")
                    changes = [s * (sum(v) - x) / (len(v) - 1) - term for x in v]
                    shifts.append((min(changes), max(changes)))
                yield {
                    "duration": time,
                    "group": group,
                    "line": line,
                    "difference_of_medians": sum(s * median(v) for s, v in zip(signs, parts)),
                    "min_drop_one_total": sum(estimates) + min(change[0] for change in shifts),
                    "min_drop_one_each": sum(estimates) + sum(change[0] for change in shifts),
                    "max_drop_one_each": sum(estimates) + sum(change[1] for change in shifts),
                    "min_glu_drop_one_each": sum(estimates[:2])
                    + sum(change[0] for change in shifts[:2]),
                }


def day100_points(paths, idx, top, nticks, line, metric):
    panel = "2J" if line == "C9n1" else "2K"
    ticks = [p["rect"].y0 for p in paths[idx - nticks : idx]]
    scale = (ticks[-1] - ticks[0]) / top
    require(
        all(
            abs(ticks[i] - ticks[0] - (ticks[-1] - ticks[0]) * i / (nticks - 1)) < 0.005
            for i in range(nticks)
        ),
        "tick check",
    )
    bars = sorted(
        [(p["rect"].x0 + p["rect"].x1) / 2, p["rect"].y0]
        for p in paths[idx - 60 : idx]
        if p["type"] == "f"
        and len(p["items"]) == 1
        and 690 < p["rect"].y1 < 700
        and p["rect"].width > 8
        and p["rect"].height > 4
    )
    require(len(bars) == 4, "bar count")
    groups = [[] for _ in bars]
    for p in paths[idx + 1 : idx + 29]:
        r = p["rect"]
        xc, yc = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        require(
            p["type"] == "s" and len(p["items"]) == 4 and abs(r.width - 3.11) < 0.02,
            "unexpected marker",
        )
        j = min(range(4), key=lambda k: abs(xc - bars[k][0]))
        require(abs(xc - bars[j][0]) < 4, "marker alignment")
        red, green, _blue = p["color"]
        batch = 2 if green > 0.70 else 3 if red > 0.70 else 1
        groups[j].append(
            {
                "panel": panel,
                "metric": metric,
                "line": line if j % 2 else line + "ISO",
                "stimulus": "Glu" if j >= 2 else "baseline",
                "batch": batch,
                "value_est": (ticks[-1] - yc) / scale,
            }
        )
    for j, group in enumerate(groups):
        require(len(group) == 7, "panel count")
        gap = mean(v["value_est"] for v in group) - (ticks[-1] - bars[j][1]) / scale
        require(abs(gap) < top * 0.0025, f"{panel} {metric} bar mismatch {gap}")
        yield from group


def phenotype(p):
    data = []
    for s in [
        (1578, 15, 4, "C9n1", "frequency"),
        (1372, 0.4, 5, "C9n1", "index"),
        (1467, 15, 4, "C9n6", "frequency"),
        (1699, 0.8, 5, "C9n6", "index"),
    ]:
        data.extend(day100_points(p, *s))
    results = []
    for line in ["C9n1", "C9n6"]:
        for metric in ["frequency", "index"]:
            for batch in [0, 1, 2, 3]:

                def take(model, stim, metric=metric, batch=batch):
                    return mean(
                        v["value_est"]
                        for v in data
                        if v["line"] == model
                        and v["metric"] == metric
                        and v["stimulus"] == stim
                        and (not batch or batch == v["batch"])
                    )

                cb, cg, ab, ag = [
                    take(model, stim)
                    for model in (line + "ISO", line)
                    for stim in ("baseline", "Glu")
                ]
                results.append(
                    {
                        "line": line,
                        "metric": metric,
                        "batch": batch or "all",
                        "iso_base": cb,
                        "iso_glu": cg,
                        "als_base": ab,
                        "als_glu": ag,
                        "base_diff": ab - cb,
                        "glu_diff": ag - cg,
                        "increment_diff": ag - ab - cg + cb,
                    }
                )
    return results


def analyze(path):
    import pymupdf

    with pymupdf.open(path) as doc:
        paths = doc[9].get_drawings()
        day100 = phenotype(doc[4].get_drawings())
        panel_s3 = doc[29].get_drawings()
    bars = [row for p in PANELS for row in extract(*p, paths)]
    data = list(contrasts_from_bars(bars, "contractions_per_min_est"))
    cross = list(contrasts_from_bars(bars, "sem_center_readback"))
    delta = "increment_minus_vehicle_increment_est"
    net_gap = max(abs(a[delta] - b[delta]) for a, b in zip(data, cross, strict=True))
    dots, lines, checks = [], [], []
    for p in PANELS:
        for candidates_in_bar, line_means, summary in recover(paths, p):
            dots.extend(candidates_in_bar)
            lines.extend(line_means)
            checks.append(summary)
    require(len(bars) == len(checks) == 32 and len(lines) == 80, "Incomplete Fig. 5")
    blockade_summary = {}
    for panel in BLOCKADE_PANELS:
        vals = list(blockade(panel_s3, *panel))
        blockade_summary[panel[0]] = {
            "n_drawn": len(vals),
            "glu_higher_than_baseline": sum(d["glu_minus_baseline_est"] > 0.01 for d in vals),
            "max_abs_after_blockade": max(abs(d["curare_est"]) for d in vals),
        }
    return {
        "source": "organoids",
        "unit": "estimated contractions/min from the printed plots",
        "condition_order": list(CONDITIONS),
        "bars": data,
        "max_contrast_gap_from_errorbar_centres": net_gap,
        "marker_count": len(dots),
        "marker_checks": checks,
        "line_estimates": lines,
        "line_contrasts": list(contrasts_from_markers(lines)),
        "deletion_stress": list(marker_sensitivity(dots)),
        "day50_S3F_separate": blockade_summary,
        "day100_Fig2_separate": day100,
    }
