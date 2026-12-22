"""Within-clip movement near blue video annotations in Osaki et al. (2018).

One selected movie per condition. Coordinates and times are in the distributed
videos. Marker onset is not a hardware trigger. Pixel values do not measure force.
"""

import numpy as np
from scipy.ndimage import gaussian_filter1d

from .sources import require


def profiles(path):
    import av

    time, border, bands = [], [], []
    with av.open(str(path)) as movie:
        for frame in movie.decode(video=0):
            time.append(frame.time)
            require((frame.width, frame.height) == (1280, 720), "Unexpected frame size")
            if frame.format.name != "yuv420p":
                frame = frame.reformat(format="yuv420p")

            def plane(index, frame=frame):
                p = frame.planes[index]
                return np.frombuffer(p, dtype=np.uint8).reshape(p.height, p.line_size)[:, : p.width]

            # Detect colour only at the top edge. The interior uses luminance only.
            border.append(np.median(plane(1)[:3, 50:550]))
            bands.append(plane(0)[:, 400:880].reshape(720, 8, 60).mean(axis=2))
    return np.asarray(time), np.asarray(border), np.array(bands)


def markers(border, threshold=158):
    on = border > threshold
    return np.flatnonzero(on & ~np.r_[False, on[:-1]])


def edge(profiles, sigma=2):
    """Locate the steepest darkening in each of eight interior vertical profiles."""
    smooth = gaussian_filter1d(profiles, sigma, axis=1)
    return np.argmin(np.diff(smooth, axis=1)[:, 232:580], axis=1) + 232


def displacements(positions, starts, width=12):
    track = np.median(positions, axis=1)
    return np.array([track[j : j + width].max() - np.median(track[j - 12 : j - 6]) for j in starts])


def intensity_distance(bands, starts, lo=225, hi=580):
    # Complement to the edge estimate: change throughout the interior vs a common
    # within-movie reference. No blue border, labels or title frames included.
    ref_indices = np.concatenate([np.arange(j - 12, j - 6) for j in starts])
    area = bands[:, lo:hi]
    ref = np.median(area[ref_indices], axis=0)
    return np.abs(area - ref).mean(axis=(1, 2))


def analyze(path, key):
    time, border, bands = profiles(path)
    starts = markers(border)
    require(
        starts[0] >= 12 and starts[-1] + (15 if key == "s4" else 12) <= len(time), "Truncated window"
    )
    require(np.all(np.diff(starts) >= 26), "Overlapping marker windows")
    require(np.all(np.diff(time) > 0), "Unordered frames")
    require(
        all(np.array_equal(starts, markers(border, h)) for h in [140, 180, 210]),
        "Marker count depends on threshold",
    )
    require(all(sum(border[j : j + 12] > 158) == 3 for j in starts), "Marker length")
    pos = edge(bands)
    displacement = displacements(pos, starts)
    distance = intensity_distance(bands, starts)
    distances = np.array([distance[j : j + 12].max() for j in starts])
    pre = np.array([distance[j - 12 : j].max() for j in starts])
    out = {
        "source": key,
        "frames": len(time),
        "marker_count": len(starts),
        "median_interval_s": np.median(np.diff(time[starts])),
        "annotations": [
            {
                "index": k + 1,
                "frame": int(j),
                "time_s": time[j],
                "edge_change_px": displacement[k],
                "profile_change": distances[k],
                "prior_profile_change": pre[k],
            }
            for k, j in enumerate(starts)
        ],
    }
    if key == "s4":
        # Post hoc sensitivity checks. These variants are not independent observations.
        variations = []
        for sigma in (1.5, 2, 2.5):
            locations = edge(bands, sigma)
            for first, last in ((0, 8), (0, 4), (4, 8), (2, 6)):
                for width in (10, 12, 15):
                    variation = displacements(locations[:, first:last], starts, width)
                    variations.append(variation)
        variations = np.array(variations)
        ranks = np.argsort(variations, axis=1)[:, :2]
        dark = []
        for lo, hi in ((225, 580), (250, 390), (230, 420)):
            z = intensity_distance(bands, starts, lo, hi)
            dark.append(np.array([z[j : j + 12].max() for j in starts]))
        out["robustness"] = {
            "n_edge_settings": len(variations),
            "min_edge_px": variations.min(0).tolist(),
            "max_edge_px": variations.max(0).tolist(),
            "two_lowest_indices_per_intensity_crop": [
                (np.argsort(x)[:2] + 1).tolist() for x in dark
            ],
            "same_two_lowest_as_intensity": int(
                np.sum((np.sort(ranks, axis=1) == np.sort(np.argsort(distances)[:2])).all(1))
            ),
        }
    return out
