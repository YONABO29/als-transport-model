"""An optional within-film check for concurrent image changes, without genotype labels.

Process only the first calendar date from the movie deposit. No correspondence to
Table S5 is assumed. No decoded image, individual peak time or original video is
stored in the result. Input movies are separate from the small core download.
"""

import argparse
import itertools
import json
from pathlib import Path

import av
import numpy as np

from .__main__ import REFERENCE, ROOT, serialize
from .sources import require, source

MOVIES = json.loads(Path(__file__).with_name("movies.json").read_text("utf8"))


def changes(path):
    """Within-tile SD and mean absolute intensity change, both on luma only."""
    times, motion = [], []
    previous = None
    with av.open(str(path)) as c:
        stream = c.streams.video[0]
        stream.thread_count = 1
        for image in c.decode(stream):
            require((image.width, image.height) == (1280, 960), "Unexpected dimensions")
            f = image.reformat(width=320, height=240, format="yuv420p", interpolation="AREA")
            p = f.planes[0]
            luma = (
                np.frombuffer(p, dtype=np.uint8, count=p.line_size * 240)
                .reshape(240, -1)[:, :320]
                .astype(np.int16)
            )
            times.append(image.time)
            if previous is not None:
                diff = (luma - previous).reshape(12, 20, 16, 20)
                motion.append([diff.std((1, 3)), np.abs(diff).mean((1, 3))])
            previous = luma
    require(len(motion) >= 1100 and np.allclose(np.diff(times), 0.1), "Need 110 seconds at 10 fps")
    start = (len(motion) - 1100) // 2
    return np.asarray(motion[start : start + 1100]), times[-1] - times[0]


def spatial(m):
    """Four separated patches with one tile of border excluded from each outer edge."""
    regions = []
    for a, b in itertools.product((slice(1, 5), slice(7, 11)), (slice(1, 7), slice(9, 15))):
        regions.append(m[:, a, b].max((1, 2)))
    center = np.median(m, axis=(1, 2))
    return np.asarray(regions).T - center[:, None], center


def occupancy(q, keep, length):
    """Exact expected union size under independent circular shifts in each block.

    Shifts act only on retained slots within each block. They preserve each
    region's count and circular order there. No Monte Carlo or p values.
    """
    q = q & keep[:, None]
    n = keep.reshape(-1, length).sum(1)
    counts = q.reshape(-1, length, 4).sum(1)
    fractions = counts / np.maximum(n[:, None], 1)
    expectation = sum(n * (1 - np.prod(1 - fractions, axis=1)))
    return np.array(
        [keep.sum(), q.sum(), q.any(1).sum(), (q.sum(1) >= 2).sum(), expectation], dtype=float
    )


def conditions(motion):
    for source_name, j in (("sd", 0), ("mad_zero", 1)):
        diff, center = spatial(motion[:, j])
        for trim, threshold, block in itertools.product((True, False), (1, 2, 3, 4), (1, 2, 5, 10)):
            keep = (center <= 1.5) if trim else np.ones(len(diff), bool)
            yield (
                (source_name, trim, threshold, block),
                occupancy(diff > threshold, keep, 10 * block),
            )


def combine(data):
    by_setting = {}
    durations = []
    for motion, seconds in data:
        durations.append(seconds)
        for key, counts in conditions(motion):
            by_setting.setdefault(key, []).append(counts)
    out = []
    for (metric, trim, threshold, block), matrix in by_setting.items():
        vals = np.array(matrix)
        slots, summed, union, multiple, expected = vals.sum(0)
        leave = expected - union - (vals[:, 4] - vals[:, 2])
        out.append(
            {
                "metric": metric,
                "mask_global": trim,
                "threshold": threshold,
                "block_s": block,
                "kept_slots": int(slots),
                "occupied_region_slots": int(summed),
                "occupied_times": int(union),
                "times_multiple": int(multiple),
                "expected_occupied_times_under_shifts": expected,
                "extra_overlap_per_occupied_region_slot": (expected - union) / summed,
                "excess_overlap_drop_one_movie": [min(leave), max(leave)],
            }
        )
    return {
        "input": "junction/movies.json",
        "movies": len(durations),
        "span_s": [min(durations), max(durations)],
        "unit": "0.1-second frame pairs with spatially localized pixel changes",
        "settings": out,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "results/junction/movies")
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    print(f"{len(MOVIES)} movies, {sum(r['bytes'] for r in MOVIES.values()):,} bytes total.")

    def inputs():
        for key in MOVIES:
            print("Reading", key, flush=True)
            yield changes(source(args.data, key, args.download, catalog=MOVIES))

    data = serialize(combine(inputs()))
    dest = ROOT / "results/junction/coincidence.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(data, encoding="utf8", newline="\n")
    if args.check:
        require(data == (REFERENCE / dest.name).read_text("utf8"), "Coincidence summary differs")
        print("Verified", dest.name)
    else:
        print("Wrote", dest)


if __name__ == "__main__":
    main()
