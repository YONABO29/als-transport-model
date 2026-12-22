"""Recalculate selected panels from the pinned public inputs or display the saved results."""

import argparse
import json
from pathlib import Path

from .sources import CATALOG, source

ROOT = Path(__file__).resolve().parent.parent
REFERENCE = ROOT / "evidence"
TASKS = (
    "activity",
    "localization",
    "human",
    "clinical",
    "hud",
    "musk",
    "endplate",
    "fus",
    "expression",
    "organoids",
    "motion",
    "local",
    "evoked",
    "spontaneous",
    "motor",
)


def calculate(task, folder, download=False):
    from . import (
        activity,
        clinical,
        endplate,
        fus,
        human,
        motion,
        musk,
        organoids,
        recovery,
        tdp,
    )

    def fetch(key):
        return source(folder, key, download)

    if task == "activity":
        return activity.analyze(fetch("activity"), fetch("twitch"), fetch("ldh"))
    if task == "localization":
        return activity.localization(fetch("activity"), fetch("full_protein"), fetch("axonal"))
    if task == "clinical":
        return clinical.analyze(fetch("rns_als"), fetch("rns_mixed"))
    if task == "human":
        return human.analyze(fetch("motor_cells"), fetch("motor_contrast"), fetch("slope"))
    if task == "endplate":
        return endplate.analyze(fetch("endplate"), fetch("endplate_notes"))
    if task == "motion":
        return {key: motion.analyze(fetch(key), key) for key in ("s4", "s5", "s6")}
    if task in ("evoked", "spontaneous"):
        return tdp.synapse(fetch(task), task)
    return {
        "fus": fus.analyze,
        "hud": activity.hud,
        "musk": musk.analyze,
        "expression": fus.expression,
        "organoids": organoids.analyze,
        "local": tdp.local,
        "motor": recovery.analyze,
    }[task](fetch(task))


def tidy(data):
    """Keep 10 significant digits, retaining small p values from the source."""
    if isinstance(data, dict):
        return {k: tidy(v) for k, v in data.items()}
    if isinstance(data, (tuple, list)):
        return [tidy(x) for x in data]
    if isinstance(data, float):
        return float(format(data, ".10g"))
    return data


def serialize(data):
    return (
        json.dumps(tidy(data), sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )


def load_results(folder=REFERENCE):
    return {k: json.loads((folder / f"{k}.json").read_text(encoding="utf8")) for k in TASKS}


def show(d):
    print("R244RR co-cultures, movements/min. Mutant, replace zero entries by day max, isogenic.")
    for label, r in d["activity"]["contractions"]["by_myoD_day"].items():
        print(
            label,
            *(
                f"{x:.2f}"
                for x in (
                    r["FUSR244RR"]["sum_per_min"],
                    r["comparisons"]["replace_with_day_max"][0]["filled_rate_per_min"],
                    r["Isogenic"]["sum_per_min"],
                )
            ),
        )
    paired = d["clinical"]["ALS_only_study"]["combined_preserving_onset_groups"]
    print(
        "ALS study, at least this many paired records with deltoid decrement alone vs trapezius",
        paired["first_positive_second_negative"][0],
        "of",
        paired["paired_n"],
    )
    cells = d["human"]["measurement_coverage"]
    print(
        "Postmortem spinal motor neurons with both CHT and ChAT values, CTL and ALS",
        *(f"{v['both']}/{v['cells']}" for v in [cells["CTL"]["all"], cells["ALS"]["all"]]),
    )
    print(
        "C9 poly-GR mouse model, Fig. 7E, equal-mouse gap in 10th/first potential ratio (pp)",
        *(f"{x:.2f}" for x in d["musk"]["x17_minus_gr"]["mouse_mean"]),
    )
    e = d["endplate"]["contrasts"]["6e_FUS1"]["non_diffuse"]
    print("Isogenic FUS, non-diffuse endplates (%) in separate cultures, MM, neuron C, muscle C, CC")
    print(
        *(
            e[k]
            for k in ("both_mutant", "only_neuron_control", "only_muscle_control", "both_control")
        )
    )
    f = d["fus"]["muscle_sh_minus_scr"]
    print("FUS lines 1 / 2 / 3, sh minus scr, baseline-adjusted calcium fluorescence")
    for key in ("early_peak", "early", "late", "minute"):
        print(key, *(f"{f[key][line]['mean']:+.3f}" for line in ("FUS-1", "FUS-2", "FUS-3")))
    print("C9 organoids, estimated contractions/min, Fig. 5 middle condition vs vehicle")
    for r in d["organoids"]["bars"]:
        if r["model"] == "C9ALS" and r["group"] == "G6414_2":
            print(
                r["duration"],
                "Glu",
                f"{r['glu_minus_vehicle_est']:+.2f}",
                "change beyond spontaneous",
                f"{r['increment_minus_vehicle_increment_est']:+.2f}",
            )
    print("Movie S4 blue annotations", d["motion"]["s4"]["marker_count"])
    print(
        "TDP mouse co-cultures, difference in contracting fraction (pp)",
        round(d["local"]["mouse_TDP_8f"]["change_pp"], 2),
    )
    print("These are separate model systems. No clinical treatment effect was estimated.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Download missing public inputs")
    parser.add_argument("--data", type=Path, help="Read inputs from this folder")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "junction")
    parser.add_argument("--only", nargs="+", choices=TASKS, help="Recalculate a subset")
    parser.add_argument("--check", action="store_true", help="Compare recomputed JSON to evidence/")
    args = parser.parse_args()
    if not args.download and args.data is None:
        if args.only or args.check:
            parser.error("--only and --check require --data or --download")
        print("Reading the committed summaries offline.")
        show(load_results())
        return
    if args.out.resolve() == REFERENCE:
        parser.error("Choose a separate output folder to preserve the comparison data")
    folder = args.data if args.data is not None else args.out / "inputs"
    args.out.mkdir(exist_ok=True, parents=True)
    if args.download:
        print(
            "Public source manifest at junction/sources.json.",
            f"All inputs total {sum(x['bytes'] for x in CATALOG.values()):,} bytes.",
        )
    for task in dict.fromkeys(args.only or TASKS):
        print(f"Recalculating {task}...", flush=True)
        data = serialize(calculate(task, folder, args.download))
        file = f"{task}.json"
        (args.out / file).write_text(data, encoding="utf8", newline="\n")
        if args.check:
            reference = (REFERENCE / file).read_text(encoding="utf8")
            if data != reference:
                raise ValueError(f"{file} differs. Inspect {args.out / file}")
            print(f"Verified {file}")
    if not args.only:
        show(load_results(args.out))


if __name__ == "__main__":
    main()
