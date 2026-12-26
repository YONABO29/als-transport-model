"""Hayden et al., S1 Data. Concurrent hand tasks, not treatment response.

Aggregate summaries only. The IDs in memory group two hands in one row of a
public workbook. Neither those IDs nor fitted individual values are exported.
"""

from itertools import product

import numpy as np

from junction.sources import Workbook, require


def read(path):
    rows = Workbook(path).read("Raw Data")
    header = rows[1]
    cols = {
        "grip": ("Grip", "LM"),
        "tip": ("Tip", "NO"),
        "palmar": ("Palmar", "PQ"),
        "key": ("Key", "RS"),
        "peg": ("NHPT", "TU"),
        "trial": ("BT", "VW"),
        "time": ("TTC", ("X", "Y")),
        "height": ("AEH", ("Z", "AA")),
        "extension": ("E Speed", ("AT", "AU")),
        "return": ("C Speed", ("AV", "AW")),
    }
    for label, cs in cols.values():
        for col, side in zip(cs, ("D", "ND"), strict=True):
            require(header[col] == label + " " + side, "Check hand order")
    require(
        [header[c] for c in "ABCJK"] == ["Health", "Age", "Sex", "Total", "DASH"],
        "Check columns",
    )
    people = [v for _, v in sorted(rows.items()) if v.get("A") == "P"]
    require(
        len(people) == 51 and all(r["C"] in ("M", "F") for r in people),
        "Check selection",
    )
    require(all(sum(p[c] for c in "GHI") == p["J"] for p in people), "Check item sum")

    def field(c):
        return np.array([p.get(c, np.nan) for p in people], float)

    d = {k: np.column_stack([field(c) for c in v]) for k, (_, v) in cols.items()}
    incomplete = np.isnan(
        np.column_stack([d[k] for k in ("grip", "peg", "tip", "palmar", "key")])
    )
    require(
        np.all(incomplete.any(1) == incomplete.all(1)) and incomplete.all(1).sum() == 1,
        "Review omissions",
    )
    available = ~incomplete.any(1)
    no_tap = d["trial"] == 0
    require(np.array_equal(no_tap, d["time"] == 50000), "Check sentinel")
    require(np.isfinite(d["time"]).all() and (d["time"] > 0).all(), "Missing tap time")
    d["age"] = field("B")
    d["male"] = np.array([int(r["C"] == "M") for r in people])
    d["items"] = field("J")
    d["dash"] = field("K")
    require(np.array_equal(no_tap, d["height"] == 0), "Height mismatch")
    integrity = {
        "total_score_numeric": int(np.isfinite(field("F")).sum()),
        "all_three_item_sums_match": len(people),
        "age_mean_sd": [float(d["age"].mean()), float(d["age"].std(ddof=1))],
        "ttc_scaled_descriptive_only_with_sentinels": {
            k: [float(v.mean() / 1000), float(v.std(ddof=1) / 1000)]
            for k, v in zip(("D", "ND"), d["time"].T, strict=True)
        },
    }
    d = {k: x[available] for k, x in d.items()}
    require(
        np.all((d["peg"] > 0) & (d["peg"] <= 300)) and (d["grip"] >= 0).all(),
        "Check score scale",
    )
    d["rate"] = np.where(d["trial"] > 0, 10000 / d["time"], 0.0)
    d["speed"] = np.where(d["peg"] < 300, 9 / d["peg"], 0.0)
    return d, integrity


def retention(d):
    grip = d["grip"] > 0
    peg = d["peg"] < 300
    tap = d["trial"] > 0

    def count(mask):
        return {
            "hands": int(mask.sum()),
            "D": int(mask[:, 0].sum()),
            "ND": int(mask[:, 1].sum()),
            "people_either": int(mask.any(axis=1).sum()),
            "people_both": int(mask.all(axis=1).sum()),
        }

    return {
        "patients": 51,
        "complete_records": len(grip),
        "grip_unable": count(~grip),
        "peg_unable": count(~peg),
        "tap_unable": count(~tap),
        "grip_unable_but_tapped": count(~grip & tap),
        "peg_unable_but_tapped": count(~peg & tap),
        "both_unable": count(~grip & ~peg),
        "both_unable_but_tapped": count(~grip & ~peg & tap),
        "both_unable_and_tapped_neither": count(~grip & ~peg & ~tap),
        "all_three_completed": count(grip & peg & tap),
        "all_combinations_grip_peg_tap": {
            "".join(map(str, b)): count((grip == b[0]) & (peg == b[1]) & (tap == b[2]))
            for b in product(range(2), repeat=3)
        },
    }


def sides(d, complete):
    """Within one person, does the stronger or faster hand score better on pegs?"""
    g, p, t = (d[k] for k in ("grip", "speed", "rate"))
    use = np.ones(len(g), bool)
    if complete:
        use = ((g > 0) & (p > 0) & (t > 0)).all(axis=1)
    dg, dp, dt = [np.sign(v[:, 0] - v[:, 1]) for v in (g, p, t)]
    no_tie = use & (dg * dp * dt != 0)
    disagree = no_tie & (dg != dt)
    return {
        "eligible_people": int(use.sum()),
        "non_ties": int(no_tie.sum()),
        "grip_correct": int((no_tie & (dg == dp)).sum()),
        "tap_correct": int((no_tie & (dt == dp)).sum()),
        "dominant_faster_peg": int((no_tie & (dp > 0)).sum()),
        "predictions_disagree": int(disagree.sum()),
        "peg_favors_grip": int((disagree & (dp == dg)).sum()),
        "peg_favors_tap": int((disagree & (dp == dt)).sum()),
    }


def errors(x, y, ids, penalty=1, clip=False, frequency=None):
    """Held-person-out ridge errors. frequency is sets of person multiplicities.

    Remove every copy of a held-out person's hands. Center and standardize on
    training observations (population SD), then penalize slopes only. Compute
    the systems in batches from person sums. Rows, not persons, carry equal
    training weights within a fold. Average absolute errors within person first.
    """
    ids = np.asarray(ids)
    _, index = np.unique(ids, return_inverse=True)
    n = index.max() + 1
    require(len(index) == len(x) == len(y) and n > 2 and penalty > 0, "Check design")
    ncol = x.shape[1]
    if frequency is None:
        frequency = np.ones((1, n))
    require(
        frequency.shape[1] == n
        and (frequency >= 0).all()
        and ((frequency > 0).sum(axis=1) > 1).all(),
        "Check resamples",
    )
    a = np.column_stack((np.ones(len(x)), x, y))
    m = np.zeros((n, ncol + 2, ncol + 2))
    np.add.at(m, index, a[:, :, None] * a[:, None, :])
    entire = (frequency @ m.reshape(n, -1)).reshape(-1, 1, ncol + 2, ncol + 2)
    train = entire - frequency[:, :, None, None] * m
    mean = train[:, :, 0, 1:] / train[:, :, 0, :1]
    centered = train[:, :, 1:, 1:] - train[:, :, 1:, 0, None] * mean[:, :, None, :]
    cov = centered[:, :, :-1, :-1]
    var = np.maximum(cov.diagonal(axis1=2, axis2=3) / train[:, :, 0, :1], 0)
    scale = np.sqrt(np.where(var > 1e-13, var, 1))
    R = cov / scale[:, :, :, None] / scale[:, :, None, :]
    rhs = centered[:, :, :-1, -1] / scale
    slopes = (
        np.linalg.solve(R + np.eye(ncol) * penalty, rhs[:, :, :, None])[..., 0] / scale
    )
    fitted = mean[:, index, -1] + ((x - mean[:, index, :-1]) * slopes[:, index, :]).sum(
        -1
    )
    if clip:
        fitted = np.maximum(fitted, 0)
    e = np.abs(fitted - y)
    person = np.zeros((n, len(frequency)))
    np.add.at(person, index, e.T)
    return person.T / np.bincount(index)


def summary(x, z, y, ids, *, penalty=1, clip=False, resample=False):
    def held(frequency=None):
        return [
            errors(v, y, ids, penalty, clip, frequency)
            for v in [x, np.column_stack((x, z))]
        ]

    a, b = [v[0] for v in held()]
    k = len(a)
    out = {
        "people": k,
        "observations": len(y),
        "base_mae": float(a.mean()),
        "plus_mae": float(b.mean()),
        "reduction": float((a - b).mean()),
        "relative_pct": float(100 * (1 - b.mean() / a.mean())),
        "helped": int((a > b + 1e-10).sum()),
        "hurt": int((a < b - 1e-10).sum()),
    }
    if resample:

        def reduction(freq):
            u, v = held(freq)
            return ((u - v) * freq).sum(1) / freq.sum(1)

        d = reduction(1 - np.eye(k))
        rng = np.random.default_rng(741174)
        reps = np.concatenate(
            [reduction(rng.multinomial(k, np.ones(k) / k, 50)) for _ in range(40)]
        )
        out["reduction_dropping_one"] = [float(d.min()), float(d.max())]
        out["reduction_bootstrap_025_50_975"] = np.quantile(
            reps, [0.025, 0.5, 0.975]
        ).tolist()
        out["bootstrap_positive_count_of_2000"] = int((reps > 0).sum())
    return out


def peg_task(
    d,
    *,
    complete=False,
    side=None,
    shape=False,
    pinch=False,
    penalty=1,
    clip=False,
    add_indicator=False,
    resample=False,
    completion_only=False,
    no_age=False,
):
    g, p, t = (d[k] for k in ("grip", "speed", "rate"))
    use = (g > 0) & (p > 0) & (t > 0) if complete else np.ones_like(g, dtype=bool)
    if side is not None:
        use[:, 1 - side] = False
    who, hand = np.nonzero(use)
    x = [d["age"][who], d["male"][who], 1 - hand, g[use]]
    if side is not None:
        del x[2]
    if no_age:
        del x[0]
    if shape:
        x.extend([g[use] ** 2, g[use] == 0])
    if pinch:
        x.extend([d[k][use] for k in ("tip", "palmar", "key")])
    if add_indicator:
        x.append(t[use] == 0)
    z = t[use] if not completion_only else (t[use] > 0)
    return summary(
        np.column_stack(x),
        z,
        p[use],
        who,
        penalty=penalty,
        clip=clip,
        resample=resample,
    )


def choose_inside(x, y, ids, choices):
    """Check a data-dependent choice without using either hand of the outer test person.

    Inner row i of the error array is produced with i's multiplicity fixed at
    zero. For predictions on person j this excludes both i and j. Entries at
    i=j are not used for selection. The first minimum wins ties.
    """
    n = len(np.unique(ids))
    require(n > 3, "Need at least four people")
    others = 1 - np.eye(n)
    train = []
    test = []
    for more in choices.values():
        design = x if more is None else np.column_stack((x, more))
        err = errors(design, y, ids, frequency=others)
        train.append((err * others).sum(axis=1) / (n - 1))
        test.append(errors(design, y, ids)[0])
    which = np.argmin(train, axis=0)
    score = np.asarray(test)[which, np.arange(n)]
    base = test[0]
    return {
        "outer_people": n,
        "base_mae": float(base.mean()),
        "selected_mae": float(score.mean()),
        "relative_pct": float(100 * (1 - score.mean() / base.mean())),
        "better": int((score < base - 1e-10).sum()),
        "worse": int((score > base + 1e-10).sum()),
        "selected": dict(
            zip(
                choices,
                np.bincount(which, minlength=len(choices)).tolist(),
                strict=True,
            )
        ),
    }


def decompose(d, complete):
    """Post hoc. Use only pairs here, including for complete-case sensitivity."""
    grip, task, tap = (d[k] for k in ("grip", "speed", "rate"))
    keep = (
        ((grip > 0) & (task > 0) & (tap > 0)).all(axis=1)
        if complete
        else np.ones(len(grip), bool)
    )
    g, y, t = (v[keep] for v in [grip, task, tap])
    who, hand = np.indices(g.shape).reshape(2, -1)
    own = np.column_stack(
        (d["age"][keep][who], d["male"][keep][who], 1 - hand, g.ravel())
    )
    both = np.column_stack((own, g[:, ::-1].ravel()))
    avg = np.repeat(t.mean(axis=1), 2)
    dev = t.ravel() - avg

    def change(v):
        return v[:, 0] - v[:, 1]

    ext = d["extension"][keep]
    ret = d["return"][keep]
    amp = t * d["height"][keep]
    choices = {
        "grip_base": None,
        "tap_rate": t.ravel(),
        "extension": ext.ravel(),
        "return": ret.ravel(),
        "height_rate": amp.ravel(),
    }
    paired = summary(
        change(g)[:, None], change(t), change(y), np.arange(len(y)), resample=True
    )

    def compare(x, z, refit=False):
        return summary(x, z, y.ravel(), who, resample=refit)

    return {
        "own_grip_own_tap": compare(own, t.ravel()),
        "own_grip_other_tap": compare(own, t[:, ::-1].ravel()),
        "own_grip_mean_tap": compare(own, avg),
        "both_grips_own_tap": compare(both, t.ravel()),
        "both_grips_other_tap": compare(both, t[:, ::-1].ravel()),
        "both_grips_mean_tap": compare(both, avg, True),
        "both_grips_plus_mean_add_deviation": compare(
            np.column_stack((both, avg)), dev, True
        ),
        "within_person_difference": paired,
        "own_grip_extension": compare(own, ext.ravel(), True),
        "own_grip_other_extension": compare(own, ext[:, ::-1].ravel()),
        "given_tap_add_extension": compare(
            np.column_stack((own, t.ravel())), ext.ravel(), True
        ),
        "given_return_add_extension": compare(
            np.column_stack((own, ret.ravel())), ext.ravel(), True
        ),
        "given_extension_add_return": compare(
            np.column_stack((own, ext.ravel())), ret.ravel()
        ),
        "within_person_extension_difference": summary(
            change(g)[:, None], change(ext), change(y), np.arange(len(y)), resample=True
        ),
        "nested_post_hoc": choose_inside(own, y.ravel(), who, choices),
        "own_grip_return": compare(own, d["return"][keep].ravel()),
        "own_grip_height_rate": compare(own, (t * d["height"][keep]).ravel()),
    }


def reports(d, outcome, with_peg=False, feature="rate"):
    y = d[outcome]
    use = np.isfinite(y)
    x = [d["age"], d["male"], d["grip"]]
    if with_peg:
        x.append(d["speed"])
    return summary(
        np.column_stack(x)[use],
        d[feature][use],
        y[use],
        np.flatnonzero(use),
        resample=not with_peg,
    )


def rounded(obj):
    if isinstance(obj, dict):
        return {k: rounded(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [rounded(v) for v in obj]
    if isinstance(obj, float):
        return round(obj, 7)
    return obj


def analyze(path):
    data, integrity = read(path)
    settings = {
        "primary": {"resample": True},
        "complete": {"complete": True, "resample": True},
        "grip_curve": {"shape": True},
        "pinches": {"pinch": True},
        "pinches_curve": {"pinch": True, "shape": True},
        "pinches_complete": {"pinch": True, "complete": True},
        "tap_completion_only": {"completion_only": True},
        "given_tap_completion": {"add_indicator": True},
        "D": {"side": 0},
        "ND": {"side": 1},
        "penalty_0.1": {"penalty": 0.1},
        "penalty_10": {"penalty": 10},
        "nonnegative": {"clip": True},
        "no_age": {"no_age": True},
    }
    return rounded(
        {
            "source": "10.1371/journal.pdig.0000744.s012",
            "scope": "ALS only. Concurrent task association. No future or treatment outcome.",
            "source_audit": integrity,
            "testability": retention(data),
            "sides": {"primary": sides(data, False), "complete": sides(data, True)},
            "peg": {k: peg_task(data, **opt) for k, opt in settings.items()},
            "hand_comparisons": {
                "all": decompose(data, False),
                "both_complete": decompose(data, True),
            },
            "self_report_extension": {
                k: reports(data, k, feature="extension") for k in ["items", "dash"]
            },
            "self_report": {
                k + suffix: reports(data, k, b)
                for k in ["items", "dash"]
                for suffix, b in [("", False), ("_given_peg", True)]
            },
        }
    )
