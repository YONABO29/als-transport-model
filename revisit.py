"""Reproduce the matched-output comparison and optional Figure 1D, 6 and 7E reanalysis."""
import argparse
import csv
from dataclasses import asdict
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figure6 import analyze
from grasping import summarize
from multiple_pauses import two_stops
from pause_model import PauseModel
from selection import EXAMPLES, comparison, exponential


def matched_example():
    """Four-point counterexample with the same mean wait and both plateaus."""
    work = np.array([.25, .5, 2.5, 3.])
    moments = np.vstack([np.ones_like(work), work, np.exp(-work/2), np.exp(-work)])
    mass = np.linalg.solve(moments, [1, 1, 2/3, 1/2])
    return list(zip(work.tolist(), mass.tolist()))


def example(out):
    model = PauseModel()
    steady = model.plateau()
    waits = matched_example()
    ts = np.linspace(0, 5, 501)
    rows = [[t, *model.flux(t), *model.distal(t, 1), *model.distal(t, 2),
             *model.mixture(t, waits)] for t in ts]
    with (out / "withdrawal.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow("t,J_S,J_R,N_S_d1,N_R_d1,N_S_d2,N_R_d2,J_S_mix,J_R_mix".split(","))
        writer.writerows(rows)
    table = np.array(rows)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.7), layout="constrained")
    for ax, col, title, reference in zip(
            axes, (1, 3, 5), ("Active outflow", "Distal amount, d = 1",
                               "Distal amount, d = 2"), (.7, .7, .35)):
        ax.axhline(reference, color="#556780", linestyle=":", label="Baseline")
        ax.plot(ts, table[:, col], color="#006F67", lw=2.5, label="S: less loss")
        ax.plot(ts, table[:, col+1], "--", color="#A44022", lw=2.5, label="R: faster exit")
        ax.set_title(title, loc="left", fontsize=11)
        ax.set_xlabel("Time since support ended")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(0, 4)
        ax.grid(axis="y", alpha=.18)
    axes[1].legend(frameon=False, loc="upper right", fontsize=8.5)
    fig.suptitle("Matched steady output, different transients    |    Dimensionless examples",
                 fontsize=13)
    fig.savefig(out / "withdrawal.png", dpi=170)
    plt.close(fig)
    return dict(status="Illustrations only. No fitted rates or clinical predictions.",
                inputs=dict(**asdict(model), rate=1.0), stationary=steady._asdict(),
                flux_at_zero=model.flux(0)._asdict(),
                largest_gain_wait=model.largest_gain_wait(),
                minimum_input_ratio_for_equal_flux=steady.baseline/steady.supported,
                four_point_waits=waits, R_exponential_at_06=model.flux(.6).r,
                R_four_point_at_06=model.mixture(.6, waits).r)


def _save(path, report):
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def route_example(out):
    """Save the two-stop calculation with one-sided limits at the jumps."""
    route = two_stops()
    windows = []
    for lo, hi in [(0., 1.), (1., 3.), (0., 3.)]:
        area = route.gap_area(lo, hi)
        drop = route.flux(lo).s - route.flux(hi).s
        windows.append(dict(start=lo, end=hi, area=area, drop=drop, ratio=drop/area))
    _save(out / "two_stops.json", dict(
        status="Illustrative, fixed routes. No biological time scale.",
        stages=[asdict(s) for s in route.stages], windows=windows))
    edges = [x for start, end, _ in route.windows for x in (start, end)]
    times = sorted(set(np.linspace(0., 3., 601)) |
                   {np.nextafter(t, 0.) for t in edges} | set(edges))
    values = np.array([route.flux(t) for t in times])
    fig, ax = plt.subplots(figsize=(8.8, 3.8), layout="constrained")
    ax.axhline(route.baseline, color="#556780", linestyle=":", label="Baseline")
    ax.plot(times, values[:, 0], color="#006F67", lw=2.7, label="S: less loss")
    ax.plot(times, values[:, 1], "--", color="#A44022", lw=2.2, label="R: faster exit")
    for (start, end, stage), label in zip(route.windows, ("Near outlet", "Near source")):
        ax.axvspan(start, end, color="#E5F3F0", zorder=-1)
        ax.text((start+end)/2, .53, f"{label}\nk = {stage.loss:g}", ha="center",
                va="center", color="#235766", fontsize=9)
    ax.set(xlim=(0, 3), ylim=(.1, .58), xlabel="Time since support ended (dimensionless)",
           ylabel="Active outflow", title="Two waits separated by travel  |  Illustrative model")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper right", fontsize=8.5)
    fig.savefig(out / "two_stops.png", dpi=165)
    plt.close(fig)


def selection_example(out):
    """Two exit-time populations with the same overall mean as a single class."""
    report = comparison()
    _save(out / "selection.json", report)
    fig, axes = plt.subplots(1, 2, figsize=(9.7, 3.85), layout="constrained", sharey=True)
    b = report["retained_at_trigger"]
    ts = np.linspace(0, 1.6, 401)
    for axis, key, title in zip(axes, ["one", "mixed"],
                               ["One class, mean 0.4", "80% mean 0.1, 20% mean 1.6"]):
        axis.axhline(0., color="#53647C", lw=1., linestyle=":")
        for noisy, style, color, label in [(False, "-", "#006F67", "Fixed delay"),
                                           (True, "--", "#9C3A1D", "Random delay")]:
            vals = np.array([exponential(EXAMPLES[key], b, t, random_delay=noisy) for t in ts])
            gains = 100*(vals[:, 1]-vals[:, 0])
            axis.plot(ts, gains, style, color=color, lw=2.45, label=label)
            t = report["delay"]
            i = np.argmin(abs(ts-t))
            axis.plot(t, gains[i], "o", color=color, ms=4.8)
        axis.set_title(title, loc="left", fontsize=11)
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=.14)
        axis.set(xlim=(0., max(ts)), ylim=(-3.4, 1.6),
                 xlabel="Mean time to activation (activity half-lives)")
    axes[0].set_ylabel("Change in active arrivals (pp of input)")
    axes[0].legend(frameon=False, loc="lower right", fontsize=9)
    axes[1].text(.96, .09, "Dots mark delay 0.5", ha="right", va="bottom",
                 transform=axes[1].transAxes, color="#53647C", fontsize=9)
    fig.suptitle("Protect only cargo still waiting  |  Exponential waits, 90% retained at activation",
                 fontsize=12.4)
    fig.savefig(out / "selection.png", dpi=170)
    plt.close(fig)


def grasping_example(out, folder):
    """Keep ordinal counts independent of the grip force and NMJ tables."""
    obj = summarize(folder)
    _save(out / "grasping.json", obj)
    fig, axs = plt.subplots(1, 3, figsize=(10.8, 4.35), sharey=True, layout="constrained")
    colors = ["#216695", "#006F67", "#A44022"]
    for ax, (label, item) in zip(axs, obj["groups"].items()):
        n = item["n_records_per_week"]
        rows = np.array(item["left_counts"])
        for i, (name, c) in enumerate(zip(obj["thresholds"], colors)):
            ax.plot(range(7), rows[:, i]/n*100, color=c, lw=2, ls=("-", "--", ":")[i],
                    marker=("o", "s", "^")[i], ms=5.2, mec="white", mew=.65, label=name)
        ax.set(xticks=range(7), xticklabels=["Pre", "1", "2", "3", "4", "5", "6"],
               yticks=[0, 25, 50, 75, 100], ylim=(-5, 105), xlabel="Week after injury")
        ax.set_title(f"{label}   |   {n} records per week", loc="left", fontsize=10.5)
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=.21)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("Percentage of records")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", frameon=False,
               ncols=3, fontsize=9.5)
    fig.suptitle("Mouse grasping after nerve injury   |   Separate thresholds on one ordinal scale",
                 fontsize=12.5)
    fig.savefig(out / "grasping.png", dpi=170)
    plt.close(fig)


def continuity_plot(path, images):
    """Show all five fields in each group, not just a difference in means."""
    fig, ax = plt.subplots(figsize=(9.2, 4.3), layout="constrained")
    fields = ["excess", "block_first", "centered"]
    labels = ["Shuffled rows", "32-row blocks\n(first 160 rows)", "Shuffled rows after\ncolumn median removal"]
    for i, (group, color, marker) in enumerate([("WT", "#006F67", "o"), ("KO", "#A44022", "s")]):
        for j, key in enumerate(fields):
            values = [100 * row[key] for row in images["by_image"] if row["group"] == group]
            y = 2 - j + (.15 if i == 0 else -.15)
            x = np.mean(values)
            ax.scatter(values, y + np.linspace(-.11, .11, len(values)), s=30,
                       marker=marker, color=color, edgecolor="white", linewidth=.55,
                       label=("WT" if group == "WT" else "STMN2 KO") if j == 0 else None)
            ax.plot([x, x], [y-.126, y+.126], color="#112A3B", lw=1.4, zorder=.8)
    ax.set_yticks([2, 1, 0], labels)
    ax.set_ylim(-.43, 2.57)
    ax.set_xlim(left=-1)
    ax.set_axisbelow(True)
    ax.grid(axis="x", alpha=.25)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.set_title("65-row continuity of high signal at a fixed position", loc="left", pad=14)
    ax.set_xlabel("Observed minus permutation expectation (percentage points)")
    ax.legend(loc="lower right", frameon=False)
    ax.text(.99, .975, "One symbol per file   |   Dark ticks show means", ha="right",
            va="top", size=8, color="#455969", transform=ax.transAxes)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def generate(out, data=None, download=False):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    report = example(out)
    _save(out / "pause_model.json", report)
    route_example(out)
    selection_example(out)
    print("Dimensionless model:", report["stationary"])
    if data is not None or download:
        folder = data if data is not None else out / "inputs"
        observations = analyze(folder, download)
        grasping_example(out, folder)
        _save(out / "figure6.json", observations)
        continuity_plot(out / "continuity.png", observations["kymographs"])
        print("Figure 6 moving fraction, WT minus KO (pp):",
              observations["worksheet"]["moving_WT_minus_KO_pp"])
        print("Image continuity excess, KO minus WT (pp):",
              100 * observations["kymographs"]["KO_minus_WT"]["excess"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/revisit"))
    parser.add_argument("--data", type=Path, help="folder with the 11 pinned Figure 6 inputs")
    parser.add_argument("--download", action="store_true",
                        help="fetch missing inputs from Zenodo into --data or OUT/inputs")
    options = parser.parse_args()
    generate(options.out, options.data, options.download)
