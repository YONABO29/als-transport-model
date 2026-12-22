"""Check two public PRIDE search output files without processing any raw spectra."""

import argparse
import csv
import hashlib
from pathlib import Path

from .__main__ import REFERENCE, ROOT, serialize
from .sources import require


def fingerprint(path):
    with path.open("rb") as f:
        return {"bytes": path.stat().st_size, "sha256": hashlib.file_digest(f, "sha256").hexdigest()}


def compare(first, second, design):
    a, b = map(fingerprint, (first, second))
    with design.open(encoding="utf8", newline="") as f:
        r = csv.DictReader(f)
        require(r.fieldnames == ["Sample", "STAGE ID"], "Unknown sample key")
        labels = list(r)
    names = [rec["Sample"].rsplit("-", 1)[0] for rec in labels]
    classes = {name: names.count(name) for name in sorted(set(names))}
    return {
        "PXD031066": a,
        "PXD054876": b,
        "same_length_and_digest": a == b,
        "assignment_PXD031066": fingerprint(design),
        "sample_labels_PXD031066": classes,
        "interpretation": "Group assessment requires a verified mutant and isogenic sample key. The entries above are inventory checks.",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path, help="PXD031066, txt/proteinGroups.txt inside MQ_output.zip")
    p.add_argument(
        "second",
        type=Path,
        help="PXD054876, mq_output/txt/proteinGroups.txt inside motoneurons_mq-out.tar.gz",
    )
    p.add_argument("design", type=Path, help="PXD031066, rawFile_samples_assignment.csv")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    data = serialize(compare(args.first, args.second, args.design))
    dest = ROOT / "results" / "junction" / "deposits.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(data, encoding="utf8", newline="\n")
    if args.check:
        require(
            data == (REFERENCE / dest.name).read_text("utf8"),
            "The deposited tables or file key differ",
        )
        print("Verified", dest.name)
    else:
        print(data)


if __name__ == "__main__":
    main()
