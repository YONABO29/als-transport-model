"""Three Japanese conference abstracts. Changes are descriptive, not causal."""

import re
import unicodedata
from itertools import product
from statistics import mean

import pymupdf

from junction.sources import require


def page(path, index):
    with pymupdf.open(path) as doc:
        text = unicodedata.normalize("NFKC", doc[index].get_text())
    return re.sub(r"\s+", "", text)


def match(text, pattern, n):
    found = re.findall(pattern, text)
    require(len(found) == n, "Check column boundaries and units against PDF")
    return [float(v) for v in found]


def bounded(first, low, last, tolerance):
    """All readings may move independently. Extremes of a linear fraction are
    attained at corners if the denominator is positive over the entire box."""
    require(tolerance >= 0, "Negative reading allowance")
    if first - low <= 2 * tolerance:
        return None
    f = [
        100 * (z - y) / (x - y)
        for i, j, k in product((-1, 1), repeat=3)
        for x, y, z in [
            (first + i * tolerance, low + j * tolerance, last + k * tolerance)
        ]
    ]
    return [round(min(f), 4), round(max(f), 4)]


def serial(v, levels):
    first, low, last = v
    require(0 < low < last < first, "Check the three visits")
    return {
        "lost": round(first - low, 4),
        "regained": round(last - low, 4),
        "remaining_gap": round(first - last, 4),
        "end_pct_first": round(100 * last / first, 4),
        "regained_pct_loss": round(100 * (last - low) / (first - low), 4),
        "max_per_reading_error_below_which_rebound_positive": round(
            (last - low) / 2, 5
        ),
        "pct_of_loss_by_per_reading_allowance": {
            str(t): bounded(first, low, last, t) for t in levels
        },
    }


def iwanaga(path):
    s = page(path, 0).split("5-1成人中枢神経")[-1]
    require("HAL休止から3ヶ月" in s and "HAL再開から3ヶ月" in s, "Check visits")
    walk = match(s, r"2MWT\)?:([\d.]+)m", 3)
    force = match(s, r"([\d.]+)kgf", 6)
    fast = match(s, r"10MWT\)?:([\d.]+)秒", 2)
    legs = [force[i : i + 2] for i in (0, 2, 4)]
    f = [mean(m) for m in legs]
    # No printed right/left labels. Enumerate all assignments after first visit.
    patterns = []
    for j, k in product((0, 1), repeat=2):
        pairs = [(legs[0][a], legs[1][a ^ j], legs[2][a ^ k]) for a in (0, 1)]
        patterns.append(
            (
                min(x - y for x, y, z in pairs),
                min(z - y for x, y, z in pairs),
                sum(z > x for x, y, z in pairs),
            )
        )
    return {
        "case_reports": 1,
        "visits": [1, 4, 7],
        "mean_quadriceps_kgf": serial(f, [0, 0.1, 0.25, 0.5, 0.625, 1]),
        "two_min_m": serial(walk, [0, 1, 5, 10, 20, 23.3]),
        "ten_m_max_time_delta_s_first_to_last": round(fast[-1] - fast[0], 4),
        "ten_m_max_speed_delta_m_per_s_first_to_last": round(
            10 / fast[-1] - 10 / fast[0], 5
        ),
        "assignment_sensitivity": {
            "possible_orders_after_first": len(patterns),
            "minimum_prior_loss_kgf": round(min(m[0] for m in patterns), 4),
            "minimum_regained_kgf": round(min(m[1] for m in patterns), 4),
            "legs_above_first_at_last_possible": sorted({m[2] for m in patterns}),
        },
    }


def jinno(path_fac, path_walk):
    a = page(path_fac, 439)
    b = page(path_walk, 49)

    def pair(s, pattern):
        found = re.findall(pattern, s)
        require(len(found) == 1, "Review abstract location")
        return list(map(float, found[0]))

    def change(s, pattern):
        x, y = pair(s, pattern)
        return round(y - x, 4)

    return {
        "first_abstract_P2_4A_346": {
            "knee_extension_change_kgf": change(
                a, r"等尺性膝伸展筋力は([\d.]+)kgfから([\d.]+)kgf"
            ),
            "ten_m_time_delta_s": change(a, r"10m歩行時間は([\d.]+)秒から([\d.]+)秒"),
            "fac_change": change(a, r"FACは(\d+)から(\d+)"),
        },
        "separate_abstract_M3_4_05": {
            "two_min_change_m": change(b, r"2分間歩行距離は([\d.]+)mから([\d.]+)m"),
            "ten_m_max_speed_delta_m_per_min": change(
                b, r"10m最大歩行速度は([\d.]+)m/分から([\d.]+)m/分"
            ),
            "knee_extension_changes_kgf_per_kg_sorted": sorted(
                change(b, s + r"は([\d.]+)から([\d.]+)kgf/kg") for s in ["右", "左"]
            ),
            "alsfrs_change": change(b, r"ALSFRS.Rは(\d+)点から(\d+)点"),
        },
    }


def analyze(a, b, c):
    return {"three_visits": iwanaga(a), "two_other_reports": jinno(b, c)}
