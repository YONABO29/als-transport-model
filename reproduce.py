"""Reproduce the two graphs and the sensitivity checks from the research note."""

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from transport import BEFORE, CASES, equilibria, simulate, speed_bound

GREEN, BLUE, RED = "#00736B", "#2256A3", "#A84023"


def graph(path, title, xlabel, ylabel, curves, boundary=None):
    fig, ax = plt.subplots(figsize=(8.5, 4.7), layout="constrained")
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.25)
    for x, y, color, style, label in curves:
        ax.plot(x, y, style, color=color, label=label, linewidth=2.3)
    if boundary is not None:
        ax.axhline(boundary, color="#415972", ls=":", label=f"Unstable equilibrium {boundary:.3f}")
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def generate(out):
    out.mkdir(parents=True, exist_ok=True)
    p = np.linspace(0, 1, 1001)
    gains = [p**q - p for q in (0.8, 0.9)]
    np.savetxt(out / "speed.csv", np.column_stack([p, *gains]), delimiter=",",
               header="arrival_fraction,gain_q08_fraction,gain_q09_fraction", comments="")
    graph(out / "speed.png", "Speed recovery only | theoretical upper bound",
          "Initial active arrival fraction (%)", "Gain (percentage points)",
          [(100 * p, 100 * gains[0], GREEN, "-", "No pauses"),
           (100 * p, 100 * gains[1], BLUE, "--", "Half the original time paused")])

    times = np.r_[np.linspace(0, 20, 401), 60.0]
    paths = {case: simulate(case, times) for case in CASES}
    np.savetxt(out / "recovery.csv", np.column_stack([times, *paths.values()]), delimiter=",",
               header="tau," + ",".join(paths), comments="")
    low, unstable, high = equilibria()
    graph(out / "recovery.png", "After temporary support | illustrative simulation",
          "Time since support ended (dimensionless)", "Active enzyme pool x (dimensionless)",
          [(times[:-1], paths[key][:-1], color, style, label) for key, color, style, label in [
              ("concurrent_1", GREEN, "-", "Concurrent, duration 1.0"),
              ("concurrent_0_8", RED, "-", "Concurrent, duration 0.8"),
              ("prior_1", BLUE, "--", "Prior, duration 1.0")]], unstable)

    report = {
        "status": "Theoretical examples only. No patient data or clinical estimates.",
        "gain_percentage_points": {str(q): 100 * speed_bound(q)[1] for q in (0.8, 0.9)},
        "initial_x": equilibria(BEFORE)[0],
        "steady_x": [low, unstable, high],
        "baseline_x_at_60": {key: float(values[-1]) for key, values in paths.items()},
        "independent_route_r07_steady_x": equilibria(r=0.07),
        "concurrent_1_lag01_x_at_180": float(simulate("concurrent_1", [180], lag=0.1)[0]),
        "conditional_lower_state_exclusion": 1 / math.e,
    }
    text = json.dumps(report, indent=2, allow_nan=False)
    (out / "summary.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    generate(parser.parse_args().out)
