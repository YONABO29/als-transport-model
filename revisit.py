"""Reproduce the matched-output comparison and optional Figure 6 reanalysis."""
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
from pause_model import PauseModel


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
    print("Dimensionless model:", report["stationary"])
    if data is not None or download:
        observations = analyze(data if data is not None else out / "inputs", download)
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
