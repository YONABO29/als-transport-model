"""Build a standalone Japanese reader from the derived, checked-in summaries."""

import json
from argparse import ArgumentParser
from pathlib import Path

from . import ROOT
from .__main__ import load


def html(data):
    chart = {}
    for k, r in data["wave"]["long"].items():
        c = r["channels"]["1"]
        chart[k] = {
            "id": r["file_id"],
            "labels": r["region"],
            "limits": [
                min(a["higher_and_later"][0] for a in c["paired_robustness"].values()),
                max(a["higher_and_later"][1] for a in c["paired_robustness"].values()),
            ],
            "stricter": c["first_vs_last_pairs"],
            "block": c["block_choice"],
            "next": c["before_next"],
            "phase": r.get("phase_check"),
            "p": c["by_10_median_g"],
            "h": c["by_10_hold_g"],
            "t": c["by_10_median_to_half_ms"],
            "ratio": c["last_over_first_median_pct"],
            "q": [
                c["hold_g_and_low_ms_relative_and_fixed"][key]
                for key in ["first10", "last10"]
            ],
        }
    clinical = data["valor"]["arms"]
    rat = data["rat"]
    wan = data["wan"]["panels"]
    out = {
        "waves": chart,
        "repair": {
            key: data["rest"][key]
            for key in ("main", "without_missing_end", "hold_100ms")
        },
        "fatigue": data["repeat"]["measures"],
        "signs": data["rest"]["published_joint"]["treated"]["both_below_and_ratio_up"],
        "observed_s": data["rest"]["observed"][
            "paired_sweep_seconds_from_first_min_max"
        ],
        "labels": data["innervation"]["fully_innervated_pct"]["comparisons"],
        "jensen": data["jensen"]["endpoint_error_pt"],
        "ogura": data["ogura"]["results"]["all_item_hands"],
        "dex": data["hayden"],
        "chen": data["chen"],
        "order": {
            k: v
            for k, v in data["soleus_check"]["force_sensitivity"]["force_order"].items()
            if isinstance(v, dict) and len(v.get("by_mean_allowance_mN", {})) > 1
        },
        "strictMatch": data["innervation"]["file_consistency"][
            "same_number_10_or_11_rows_both_routes"
        ]["after_also_omitting_bilateral_and_conflicting_side"],
        "walk": data["walk"],
        "gait": data["morioka"],
        "hand": data["ehime"],
        "peg": data["hu"],
        "intent": data["intent"]["label_clock"],
        "clock": data["intent"]["amplitude_matched_clock"],
        "review": data["intent"]["released_review"],
        "musaro": data["musaro"],
        "shiga": data["shiga"],
        "click": data["switch"],
        "clinical": {k: v["by_margin_allowance_pp"] for k, v in clinical.items()},
        "rat": rat["read_off"],
        "bounds": {
            a: {
                k: [b["joint_lower_by_common_membership_0_through_7"] for b in v[k]]
                for k in ["tests", "common_axis_sensitivity"]
            }
            for a, v in rat["by_marker_and_cap_px"].items()
        },
        "wan": {
            p: {
                k: {
                    day: [
                        v["mean"],
                        v["change"],
                        vals["difference_of_changes_from_first_day"].get(day),
                    ]
                    for day, v in vals["treated"]["days"].items()
                }
                for k, vals in tasks.items()
                if k in ["grip_g", "rotarod_s"]
            }
            for p, tasks in wan.items()
        },
        "hhd": data["smith"]["A_B_C_matching_plot_order"][
            "sensitivity_strictly_above_pct"
        ],
        "route": data["route"]["by_setting"],
        "sensor": data["wave"]["force_channel_sensitivity"],
    }
    raw = json.dumps(
        out, allow_nan=False, ensure_ascii=False, separators=(",", ":")
    ).replace("<", r"\u003c")
    return (
        Path(__file__)
        .with_name("reader.html")
        .read_text(encoding="utf8")
        .replace("/*__DATA__*/", raw)
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, default=ROOT / "results" / "strength" / "index.html"
    )
    a = parser.parse_args()
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(html(load()), encoding="utf8", newline="\n")
    print(a.output)


if __name__ == "__main__":
    main()
