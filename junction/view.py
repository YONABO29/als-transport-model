"""Build the offline Japanese evidence viewer. Requires only the standard library."""

import argparse
import json
from pathlib import Path

from .__main__ import REFERENCE, ROOT, load_results


def prepare(data):
    bars = data["endplate"]["bars"]["6e"]
    cross = {(r["neuron"], r["muscle"]): r for r in bars}
    keys = ("FUS1", "CNTL3")
    orders = [(0, 0), (1, 0), (0, 1), (1, 1)]
    c9 = [x for x in data["organoids"]["bars"] if x["model"] == "C9ALS"]
    return {
        "activity": data["activity"]["contractions"]["by_myoD_day"],
        "endplates": [cross[keys[i], keys[j]] for i, j in orders],
        "calcium": data["fus"]["cumulative_muscle"],
        "c9": [x for x in c9 if x["group"] != "vehicle"],
        "clinical": data["clinical"]["ALS_only_study"],
        "coverage": data["human"]["measurement_coverage"],
        "markers": data["motion"]["s4"]["annotations"],
    }


def render(data):
    raw = Path(__file__).with_name("view.html").read_text(encoding="utf8")
    token = "__RESEARCH_DATA__"
    if raw.count(token) != 1:
        raise ValueError("Missing or duplicate data placeholder")
    text = json.dumps(prepare(data), allow_nan=False, ensure_ascii=False, separators=(",", ":"))
    return raw.replace(token, text.replace("<", r"\u003c"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=REFERENCE, help="Folder with derived JSON files")
    p.add_argument("--output", type=Path, default=ROOT / "results" / "junction" / "index.html")
    args = p.parse_args()
    dest = args.output.resolve()
    if dest.suffix.lower() != ".html" or dest == Path(__file__).with_name("view.html").resolve():
        p.error("Supply a separate output HTML file")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(render(load_results(args.data)), encoding="utf8", newline="\n")
    print("Wrote", args.output)


if __name__ == "__main__":
    main()
