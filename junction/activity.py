"""FUS R244RR. Independent units of analysis for motion, LDH, and molecular data."""

import csv
import io
from collections import Counter
from statistics import mean, median
from zipfile import ZipFile

from .sources import Workbook, require

DATES = {"27.10.23": 45, "31.10.23": 49, "02.11.23": 51}
GROUPS = {"273": "Isogenic", "277": "FUSR244RR", "myoD": "myoDalone"}
# Chosen after inspecting the tables. No inference by ranking or pathway enrichment.
GENES = (
    "FUS",
    "SLITRK2",
    "SLC5A7",
    "STMN2",
    "NMNAT2",
    "ELAVL4",
    "CHAT",
    "SLC18A3",
    "UNC13A",
    "UNC13B",
    "UNC13C",
    "SYP",
    "STX1A",
    "SNAP25",
    "SV2A",
    "SYT1",
    "VAMP2",
    "AGRN",
    "SYN1",
    "SYN2",
    "SYN3",
    "GAP43",
    "NEFL",
    "NEFM",
    "STX1B",
    "EPHA4",
    "ACHE",
)


def rows(archive, key):
    files = [x for x in archive.namelist() if x.startswith(f"Table_S{key}_")]
    require(len(files) == 1, "Nonunique supplementary table")
    with archive.open(files[0]) as fh:
        yield from csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8-sig"))


def flat(frames):
    return [x for r in frames for x in r]


def positive(values):
    return [v for v in values if v > 0]


def rate(frames):
    return mean(map(sum, frames)) / 2


def gap_bounds(control, mutant, metric):
    """Extremes after deleting one *entire* frame per arm, no pairing inferred."""
    a, b = [
        [metric(group[:i] + group[i + 1 :]) for i in range(len(group))]
        for group in (control, mutant)
    ]
    return [min(a) - max(b), max(a) - min(b)]


def describe(frames, tags):
    values = flat(frames)
    active = positive(values)
    # Report literal annotations, with no numerical ordering of subjective categories.
    return {
        "frames": len(frames),
        "zero_frames": sum(sum(r) == 0 for r in frames),
        "total_count": sum(values),
        "sum_per_min": rate(frames),
        "median_frame_per_min": median(map(sum, frames)) / 2,
        "max_column_per_frame_per_min": mean(map(max, frames)) / 2,
        "bins": len(values),
        "positive_bins": len(active),
        "mean_per_positive_bin_per_min": mean(active) / 2 if active else None,
        "twitch_tags": dict(Counter(tags)),
    }


def bin_gap(control, mutant):
    return mean(positive(flat(control))) / 2 - mean(positive(flat(mutant))) / 2


def scenarios(control, mutant):
    """A data-range stress test on recorded counts. It cannot identify innervation."""
    require(len(control) == len(mutant), "Frame totals must have equal denominators")
    cap = max(flat(control + mutant))
    gaps = rate(control) - rate(mutant)
    n_zeros = flat(mutant).count(0)
    result = []
    for t in range(5):
        alt = [[cap if v <= t else v for v in frame] for frame in mutant]
        result.append(
            {
                "replace_counts_leq": t,
                "altered_bins": sum(x <= t for x in flat(mutant)),
                "filled_rate_per_min": rate(alt),
                "remaining_control_gap_per_min": rate(control) - rate(alt),
                "gap_drop_one_frame_each_fixed_cap": gap_bounds(control, alt, rate),
            }
        )
    lower = sum(map(max, control))
    upper = sum(flat(control))
    other = sum(flat(mutant))
    return {
        "minimum_extra_distinct_control_counts": max(0, other - lower + 1),
        "possible_extra_control_counts": upper - lower,
        "control_if_fully_overlapping": lower,
        "mutant_if_disjoint": other,
        "observed_control_gap_per_min": gaps,
        "cap_count_in_two_minutes": cap,
        "needed_mean_count_per_zero_in_two_minutes": (
            (sum(flat(control)) - sum(flat(mutant))) / n_zeros if n_zeros else None
        ),
        "replace_with_day_max": result,
        "positive_only_control_gap_per_min_by_column": [
            bin_gap([list(x)], [list(y)]) for x, y in zip(zip(*control), zip(*mutant), strict=True)
        ],
        "gap_drop_one_frame_each": gap_bounds(control, mutant, rate),
        "positive_only_gap_drop_one_frame_each": gap_bounds(
            control, mutant, lambda g: mean(positive(flat(g))) / 2
        ),
        "hypothetical_distinct_events_gap_per_min": [
            mean(map(max, control)) / 2 - rate(mutant),
            rate(control) - mean(map(max, mutant)) / 2,
        ],
    }


def contractions(archive, twitch):
    by_group = {}
    tags = {}
    seen = set()
    with twitch.open(encoding="utf-8-sig", newline="") as f:
        for a, b in zip(rows(archive, 5), csv.DictReader(f), strict=True):
            day, group = DATES[b["date"]], GROUPS[b["line"]]
            frame = int(a["frame"])
            key = (day, group)
            require(
                (int(a["day.of.myoD.culture"]), a["iMN.cellline"], frame)
                == (day, group, int(b["frame"])),
                "Table S5 and Figshare labels differ",
            )
            require((key, frame) not in seen, "Duplicate date, series, frame")
            seen.add((key, frame))
            counts = [int(a[f"sub_frame_{j}"]) for j in range(1, 5)]
            require(
                counts == [int(b[f"sub_frame_{j}"]) for j in range(1, 5)] and min(counts) >= 0,
                "Count mismatch",
            )
            require(float(a["time.min"]) == float(b["time.min"]) == 2, "Unexpected duration")
            require(
                sum(counts) == int(a["twitches.total"]) == int(b["twitches.total"]), "Unexpected sum"
            )
            require(
                sum(counts) / 2 == float(a["contractions.per.min"]) == float(b["twitches.per.min"]),
                "Unexpected rate",
            )
            by_group.setdefault(key, []).append(counts)
            tags.setdefault(key, []).append(b["type.twitch"].strip() or "(blank)")
    out = {}
    for day in DATES.values():
        report = {g: describe(by_group[day, g], tags[day, g]) for g in GROUPS.values()}
        report["comparisons"] = scenarios(by_group[day, "Isogenic"], by_group[day, "FUSR244RR"])
        out[str(day)] = report
    return {"matching_frame_rows": len(seen), "by_myoD_day": out}


def ldh(path):
    data = Workbook(path).read("Sheet1")
    require(list(data.pop(1).values()) == ["day", "Iso_273", "Mut_277"], "LDH labels changed")
    out = {}
    for d in sorted({r["A"] for r in data.values()}):
        report = {}
        for col, name in zip("BC", ("Isogenic", "FUSR244RR")):
            v = [r[col] for r in data.values() if r["A"] == d and col in r]
            report[name] = {"mean": mean(v), "median": median(v), "n": len(v)}
        out[str(int(d))] = report
    return out


def analyze(path, twitch, ldh_path):
    with ZipFile(path) as archive:
        return {
            "source": ["activity", "twitch", "ldh"],
            "contractions": contractions(archive, twitch),
            "ldh_separate_cultures_day": ldh(ldh_path),
            "unit": "Two-minute counts in four sub_frame entries per frame. LDH is separate.",
        }


def protein(archive, path):
    original = {}
    total = None
    with path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            if r["cellline"] != "R244RR":
                continue
            if r["compartment"] in ("Axon", "Soma"):
                original[r["gene_id"], r["compartment"]] = r
            elif r["compartment"] == "Total" and r["gene_name"] == "SLC5A7":
                total = {
                    "log2Ratio": float(r["log2Ratio"]),
                    "padj": float(r["padj"]),
                    "Delta_NS": float(r["Delta_NS"]),
                    "author_label": r["significance_delta_NS"],
                }
    require(total is not None, "SLC5A7 total missing")
    estimates = {g: {"axon": None, "soma": None} for g in GENES}
    by_tissue = {"Axon": [], "Soma": []}
    by_id = {"Axon": {}, "Soma": {}}
    matched = {"Axon": 0, "Soma": 0}
    for r in rows(archive, 6):
        c = r["compartment"]
        g = r["gene_name"]
        v = original.pop((r["gene_id"], c))
        require(r["gene_name"] == v["gene_name"], "Gene labels changed")
        matched[c] += int(float(r["padj"]) == float(v["padj"]))
        s6, fig = float(r["log2Ratio"]), float(v["log2Ratio"])
        by_tissue[c].append((s6, fig))
        by_id[c][r["gene_id"]] = s6
        if g in estimates:
            require(estimates[g][c.lower()] is None, "Duplicate protein row")
            estimates[g][c.lower()] = {
                "id": r["gene_id"],
                "log2_S6": s6,
                "log2_Figshare": fig,
                "padj_both": float(r["padj"]),
                "median_LFQ_mutant": float(r["median_LFQMut"]),
                "median_LFQ_isogenic": float(r["median_LFQIsoCtrl"]),
            }
    require(not original, "Unmatched axonal or somatodendritic proteins")
    audit = {}
    for c, entries in by_tissue.items():
        delta = [a - b for a, b in entries]
        require(matched[c] == len(entries), "Unmatched p values")
        audit[c.lower()] = {
            "matched": len(delta),
            "S6_minus_Figshare_log2_min_max": [min(delta), max(delta)],
            "padj_identical": matched[c],
            "median_log2_S6": median(x for x, _ in entries),
            "median_log2_Figshare": median(y for _, y in entries),
            "opposite_signs": sum(a * b < 0 for a, b in entries),
            "S6_above_zero": sum(a > 0 for a, b in entries),
            "Figshare_above_zero": sum(b > 0 for a, b in entries),
        }
    diffs = {
        g: by_id["Axon"][g] - by_id["Soma"][g] for g in by_id["Axon"].keys() & by_id["Soma"].keys()
    }
    anchor = diffs[estimates["SLC5A7"]["axon"]["id"]]
    comparison = {
        "matched_genes": len(diffs),
        "smaller_than_SLC5A7": sum(x < anchor for x in diffs.values()),
        "same_as_SLC5A7": sum(x == anchor for x in diffs.values()),
    }
    return {
        "SLC5A7_Figshare_total": total,
        "source_comparison": audit,
        "by_gene": estimates,
        "axon_minus_soma_log2": comparison,
    }


def transcripts(archive, axonal):
    estimates = {g: {"axon": None, "soma": None} for g in GENES}
    id_map = {}
    for r in rows(archive, 8):
        g = r["geneName"]
        if g not in estimates:
            continue
        c = r["compartment"]
        require(estimates[g][c] is None, "Duplicate transcript")
        estimates[g][c] = {k: float(r[k]) for k in ("log2FoldChange", "padj", "baseMean", "pvalue")}
        id_map[r["gene_id"]] = g
    require(
        len(id_map) == len(GENES) and set(id_map.values()) == set(GENES),
        "Non-unique Ensembl mapping",
    )
    book = Workbook(axonal)
    other = {}
    for label in book.sheets:
        current = dict.fromkeys(GENES)
        table = book.read(label)
        require(table[1]["C"] == "log2FoldChange" and table[1]["G"] == "padj", "DEG header changed")
        for j, r in table.items():
            if r.get("A") in id_map:
                g = id_map[r["A"]]
                require(current[g] is None, "Gene ID is not unique")
                current[g] = {
                    "row": j,
                    "baseMean": r["B"],
                    "log2FoldChange": r["C"],
                    "pvalue": r["F"],
                    "padj": r.get("G"),
                }
        other[label] = current
    return {
        "ids": {g: i for i, g in id_map.items()},
        "R244RR_S8": estimates,
        "de_Jongh_axons": other,
    }


def compartment_contrast(target, comparator):
    """Relative enrichment in axon versus soma, mutant versus isogenic, on the log2 scale."""
    a = target["axon"] - comparator["axon"]
    s = target["soma"] - comparator["soma"]
    return {"axon": a, "soma": s, "axon_minus_soma": a - s, "relative_factor": 2 ** (a - s)}


def choline_contrasts(proteins, rna):
    # Use all eligible comparators from the reported panel, with no p-value filter.
    summary = {}
    for gene, comp in proteins.items():
        if gene == "SLC5A7" or any(v is None for v in comp.values()):
            continue
        row = {}
        for name in ("log2_S6", "log2_Figshare", "median_LFQ", "RNA_S8"):
            values = []
            for g in ("SLC5A7", gene):
                sub = {}
                for key in ("axon", "soma"):
                    rec = proteins[g][key]
                    if name == "median_LFQ":
                        sub[key] = rec["median_LFQ_mutant"] - rec["median_LFQ_isogenic"]
                    elif name == "RNA_S8":
                        sub[key] = rna[g][key]["log2FoldChange"]
                    else:
                        sub[key] = rec[name]
                values.append(sub)
            row[name] = compartment_contrast(*values)
        summary[gene] = row
    return summary


def localization(path, full, axonal):
    with ZipFile(path) as archive:
        prot = protein(archive, full)
        rna = transcripts(archive, axonal)
    for gene, compartments in prot["by_gene"].items():
        for rec in compartments.values():
            if rec is not None:
                require(rec["id"] == rna["ids"][gene], "Protein and RNA IDs differ")
    return {
        "source": ["activity", "full_protein", "axonal"],
        "protein": prot,
        "SLC5A7_relative_to": choline_contrasts(prot["by_gene"], rna["R244RR_S8"]),
        "transcripts": rna,
        "unit": "Published log2 ratios and adjusted p values. No tests of between-compartment differences.",
    }


def hud(path):
    """Keep intervention panels separate from functional assay characterization."""
    b = Workbook(path)
    out = {}
    groups = ["nontargeting", "HuD", "NRN1", "GAP43"]
    for tag, start, cols, label in [
        ("Fig_5C", 4, "DEFG", "alpha_BTX_pct"),
        ("Fig_5D", 5, "DEFG", "CC3"),
        ("Fig_S8B", 6, "BC", "alpha_BTX_pct"),
        ("Fig_S8B", 17, "BC", "CC3"),
    ]:
        block = b.read(tag)
        obs = [[block[j][c] for j in range(start, start + 3)] for c in cols]
        require("hud" in block[start - 1][cols[1]].lower(), "HuD labels changed")
        out.setdefault(tag, {})[label] = {
            g: {
                "n": len(v),
                "mean": mean(v),
                "median": median(v),
                "diff_vs_nontargeting": mean(v) - mean(obs[0]),
                "all_pair_differences": [min(v) - max(obs[0]), max(v) - min(obs[0])],
            }
            for g, v in zip(groups, obs)
        }
    base = b.read("Fig_1E")
    out["Fig_1E_separate_co_culture"] = {
        tag: [mean(base[j][c] for j in (7, 8, 9)) for c in cols]
        for tag, cols in zip(("NT", "GLU", "GLU_TC"), ("DJP", "EKQ", "FLR"))
    }
    return {
        "source": "hud",
        "panels": out,
        "unit": "Batch summaries. CC3 in mixed culture. Fig. 1E has separate validation fields.",
    }
