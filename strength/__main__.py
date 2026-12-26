"""Inspect checked-in summaries, or independently recompute them from public sources."""

import argparse
import json
from pathlib import Path

from junction.__main__ import serialize
from junction.sources import source

from . import CATALOG, REFERENCE, ROOT

TASKS = (
    "route",
    "rat",
    "wan",
    "valor",
    "smith",
    "iceland",
    "osaki",
    "fibers",
    "intent",
    "ehime",
    "ogura",
    "hu",
    "shiga",
    "switch",
    "musaro",
    "hayden",
    "walk",
    "jensen",
    "chen",
    "chen_mouse",
    "morioka",
    "tremblay",
    "timing",
    "calibration",
    "soleus",
    "soleus_check",
    "rest",
    "repeat",
    "innervation",
    "wave",
)


def load(folder=REFERENCE):
    return {
        key: json.loads((folder / f"{key}.json").read_text(encoding="utf8"))
        for key in TASKS
    }


def compute(key, folder, download=False):
    def fetch(item):
        return source(folder, item, download, CATALOG)

    if key == "route":
        from .route import analyze

        return analyze(fetch("forces"), fetch("prism"))
    if key == "innervation":
        from .innervation import analyze
        from .innervation_source import obtain

        return analyze(fetch("mt4"), obtain(folder, download, CATALOG["mt6"]))
    if key == "repeat":
        from .repeat import analyze

        return analyze(fetch("mt4"))
    if key == "soleus":
        from .soleus import analyze

        return analyze(fetch("mt5"))
    if key == "soleus_check":
        from .soleus_check import analyze

        return analyze(fetch("mt4"), fetch("mt5"), fetch("mts6"), fetch("mtstats"))
    if key == "calibration":
        from .calibration import analyze

        return analyze(fetch("mt4"))
    if key == "rest":
        from .rest import analyze

        return analyze(fetch("mt4"))
    if key == "timing":
        from .timing import analyze

        return analyze(fetch("mt4"))
    if key == "tremblay":
        from .tremblay import analyze

        return analyze(fetch("mt2"), fetch("mt4"))
    if key == "walk":
        from .walk import analyze

        return analyze(fetch("iwanaga"), fetch("jinno_fac"), fetch("jinno_walk"))
    if key == "wave":
        from .wave import analyze

        return analyze(fetch)
    if key == "valor":
        from .valor import analyze

        return analyze()
    if key not in TASKS:
        raise ValueError(key)
    from importlib import import_module

    module = import_module(
        "." + ("cheesbrough" if key == "fibers" else key), package="strength"
    )
    return module.analyze(fetch(key))


def print_summary(d):
    info = d["hayden"]
    q = info["testability"]["both_unable_but_tapped"]
    print(
        "Grip and peg assigned failure, tap recorded:",
        q["hands"],
        "hands in",
        q["people_either"],
        "people.",
    )
    for which in ("primary", "complete"):
        err = info["peg"][which]
        print(
            "Concurrent peg estimate, held-out patient MAE, 9/time:",
            which,
            err["people"],
            "people.",
            err["base_mae"],
            "to",
            err["plus_mae"],
        )
    w = d["walk"]["three_visits"]
    print(
        "One report, regained fraction of earlier decline, quadriceps and distance (%):",
        w["mean_quadriceps_kgf"]["regained_pct_loss"],
        w["two_min_m"]["regained_pct_loss"],
    )
    q = d["chen"]["first_to_last"]
    print(
        "SOD1 phase 1, at least one knee grade higher, with / without walk tables:",
        q["knee_grade_with_walk"]["any_up"],
        "of",
        q["knee_grade_with_walk"]["people"],
        "/",
        q["knee_grade_without_walk"]["any_up"],
        "of",
        q["knee_grade_without_walk"]["people"],
    )
    contrast = d["tremblay"]["4B_4C_4D"]["group_contrasts"]["11"]
    print(
        "SOD1 model EDL, treated minus vehicle, nerve and direct (mN):",
        *(
            round(contrast[name]["treated_minus_vehicle"], 2)
            for name in ["nerve_mN", "muscle_mN"]
        ),
    )
    profile = d["repeat"]["measures"]["peak"]["profiles"]["fixed"]["medians"]
    print("Within-file medians vs recorded event 8 set to 100, treated and vehicle:")
    for name in ("treated", "vehicle"):
        print(
            name,
            "opening",
            round(profile[name][0], 2),
            "end",
            round(profile[name][-1], 2),
        )
    m = d["innervation"]["fully_innervated_pct"]["comparisons"]["nerve_mN"]
    print(
        "Positive correlations with full coverage across all group-preserving reassignments:",
        m["positive_assignments"],
        "/",
        m["assignments_including_observed"],
    )
    z = d["route"]["by_setting"]["20Hz"]
    for label in ("isolated", "combined"):
        a = z[label]
        print(
            "UCL, nominal column O or T,",
            label,
            "untrained vs trained (g)",
            *(f"{a[k]['mean']:.3f}" for k in ["untrained", "trained"]),
        )
    print(
        "Cycle peaks, first 10 vs last 10 medians, g. Event index aligned within each file."
    )
    for a in d["wave"]["long"].values():
        b = a["channels"]["1"]["windows"]["peak"]
        print(a["file_id"], a["region"], "channel 1", b["first10"], b["last10"])
    for label, v in d["rat"]["read_off"].items():
        print(
            "Rat model, approximate group means at weeks 0, 4 and 8",
            label,
            *(round(v["means"][i]) for i in [0, 4, 5]),
            v["unit"],
        )
    for k, v in d["valor"]["arms"].items():
        x = v["by_margin_allowance_pp"]["0.05"]["overlap"]
        print(
            "Conditional HHD & ALSFRS-R joint improvement range (%), week 148,",
            k,
            *(round(p, 2) for p in x),
        )
    h = d["ehime"]
    print(
        "STEF higher while grip lower (hands / two people)",
        h["hands_stef_up_grip_down"],
        "/",
        h["hands"],
    )
    for label in ("adaptive", "released", "cnn_als"):
        v = d["intent"]["label_clock"][label]
        print(
            "EMG, one participant",
            label,
            "marks hit",
            v["marks_hit"],
            "/",
            v["marks"],
            "both hit and intervening gap quiet",
            v["both_hit_gap_no_run_at_least_1"],
            "/",
            v["gaps"],
        )
    print(
        "Exploratory secondary analyses. Different scales and models. No treatment recommendation."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--data", type=Path, default=ROOT / "results" / "strength" / "inputs"
    )
    p.add_argument(
        "--output", type=Path, default=ROOT / "results" / "strength" / "recomputed"
    )
    p.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing public inputs for the tasks selected.",
    )
    p.add_argument(
        "--recompute",
        action="store_true",
        help="Run the default analyses, excluding LabChart.",
    )
    p.add_argument(
        "--waveforms",
        action="store_true",
        help="Also process raw LabChart files. Requires Windows and adi-reader.",
    )
    p.add_argument(
        "--task",
        choices=TASKS,
        action="append",
        help="Select one or more specific analyses instead.",
    )
    args = p.parse_args()
    tasks = list(args.task or [])
    if not tasks and (args.recompute or args.download):
        tasks = list(TASKS[:-1])
    if args.waveforms and "wave" not in tasks:
        tasks.append("wave")
    if not tasks:
        print_summary(load())
        return
    if args.output.resolve() == REFERENCE.resolve():
        p.error(
            "Use a separate output directory so committed references remain intact."
        )
    args.output.mkdir(parents=True, exist_ok=True)
    for key in tasks:
        result = serialize(compute(key, args.data, args.download))
        target = args.output / f"{key}.json"
        target.write_text(result, encoding="utf8", newline="\n")
        canonical = REFERENCE / target.name
        if canonical.exists() and canonical.read_text(encoding="utf8") != result:
            raise ValueError(f"{key}: differs from reference, see {target}")
        print(key, "matches reference" if canonical.exists() else "written", flush=True)


if __name__ == "__main__":
    main()
