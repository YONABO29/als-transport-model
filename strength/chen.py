"""Chen et al., Nat Med (2026), doi:10.1038/s41591-026-04491-7.

Read factual measurements locally, never emit the source material.
Supplement Tables S79–83, S96–97, S100–101, pages 87–91, 104–105,
108–109 in the PDF. Ordinal grades, no force-unit conversion. The final
two visits differ in timing across groups. Comparisons are within person.
"""

import re
from decimal import Decimal
from itertools import combinations

import pymupdf

from junction.sources import require


def grade(token):
    require(re.fullmatch(r"[0-5][+-]?", token), "Check muscle grade")
    return int(token[0]), {"": 0, "-": -1, "+": 1}[token[1:]]


def parse(doc, key, label):
    text = " ".join(doc[key + 7].get_text().split())
    require(f"Table S{key}:" in text and label in text, "Wrong numeric table")
    begin = "Baseline Day 15 Day 29 Day 90 Day 180 / Day 150 Day 240 / Day 210 "
    require(text.count(begin) == 1, "Check visit order")
    block = text.split(begin)[1]
    if key < 90:
        body = block.split(" Cases 1-3 underwent")[0]
        rows = re.findall(r"Case ([1-6]) L ([\d+ -]+) R ([\d+ -]+)", body)
        require([int(r[0]) for r in rows] == list(range(1, 7)), "Muscle labels")
        out = {
            int(i): [tuple(map(grade, a.split())), tuple(map(grade, b.split()))]
            for i, a, b in rows
        }
        require(all(len(z) == 6 for v in out.values() for z in v), "Muscle visits")
    else:
        body = block.split(" Case 1 underwent")[0]
        rows = re.findall(r"Case ([1-6]) ([\d. ]+)", body)
        require([int(r[0]) for r in rows] == [1, 5, 6], "Gait subset changed")
        out = {int(i): tuple(map(Decimal, a.split())) for i, a in rows}
        require(all(len(v) == 6 for v in out.values()), "Gait visits")
    return out


def count(changes):
    """Count people once, allowing opposite changes on the two sides."""
    return {
        "people": len(changes),
        "any_up": sum(max(v) > 0 for v in changes),
        "any_down": sum(min(v) < 0 for v in changes),
        "both_up": sum(min(v) > 0 for v in changes),
        "both_down": sum(max(v) < 0 for v in changes),
        "opposite": sum(min(v) < 0 < max(v) for v in changes),
        "neither_changed": sum(max(v) == min(v) == 0 for v in changes),
    }


def compare(s, visits=(0, 5)):
    a, b = visits
    return int(s[b] > s[a]) - int(s[b] < s[a])


def common_drop(faster, limbs, limit=0, mode="all"):
    """Descriptive search. Match a common interval and two subsequent visits.

    Each endpoint must fall by more than the stated limit and then exceed
    the low reading at BOTH following observations. Grade changes are strict.
    Positive speed changes or negative time changes indicate a faster walk.
    """
    trials = [
        (a, b)
        for a, b in combinations(range(4), 2)
        if mode == "all"
        or (mode == "initial" and a == 0)
        or (mode == "adjacent" and b == a + 1)
    ]
    require(trials, "Unknown scan")
    counts = []
    for i, rate in faster.items():
        hits = 0
        for a, b in trials:
            if (
                rate[a] - rate[b] <= limit
                or min(rate[b + 1], rate[b + 2]) - rate[b] <= limit
            ):
                continue
            if any(min(g[a], g[b + 1], g[b + 2]) > g[b] for g in limbs[i]):
                hits += 1
        counts.append(hits)
    return {
        "people": sum(v > 0 for v in counts),
        "qualifying_intervals": sum(counts),
        "intervals_examined": len(trials) * len(counts),
    }


def analyze(path):
    with pymupdf.open(path) as doc:
        require(
            "Medical Research Council (MRC)" in " ".join(doc[137].get_text().split()),
            "Review scale",
        )
        tables = [
            parse(doc, key, s)
            for key, s in enumerate(
                (
                    "iliopsoas",
                    "quadriceps femoris",
                    "hamstrings",
                    "anterior tibial",
                    "gastrocnemius",
                ),
                start=79,
            )
        ]
        s_gait = parse(doc, 96, "gait speed score")
        chair = parse(doc, 97, "sit-to-Stand score")
        seconds = parse(doc, 100, "mean time (s)")
        speed = parse(doc, 101, "mean speed (m/s)")
    knee = tables[1]
    all_legs = {i: [s for t in tables for s in t[i]] for i in knee}
    extras = set(knee) - set(speed)
    times = {i: tuple(-v for v in row) for i, row in seconds.items()}

    def gains(data, people):
        return {i for i in people if any(compare(s) > 0 for s in data[i])}

    def knees(people):
        return count([[compare(s) for s in knee[i]] for i in people])

    def endpoints(t):
        return {i for i, v in t.items() if compare(v) > 0}

    def scans(legs):
        return {
            "speed": common_drop(speed, legs),
            "speed_adjacent": common_drop(speed, legs, mode="adjacent"),
            "speed_from_initial": common_drop(speed, legs, mode="initial"),
            "speed_over_0.02_m_s": common_drop(speed, legs, Decimal(".02")),
            "speed_over_0.05_m_s": common_drop(speed, legs, Decimal(".05")),
            "time": common_drop(times, legs),
            "chair_score": common_drop(chair, legs),
        }

    faster = endpoints(speed)
    leg_up = gains(all_legs, speed)
    sit = endpoints(chair)
    return {
        "doi": "10.1038/s41591-026-04491-7",
        "visits_per_person": 6,
        "first_to_last": {
            "knee_grade_all": knees(knee),
            "knee_grade_with_walk": knees(speed),
            "knee_grade_without_walk": knees(extras),
            "walk_faster": len(faster),
            "walk_time_shorter": len(endpoints(times)),
            "same_people_speed_and_time": faster == endpoints(times),
            "sppb_gait_up": len(endpoints(s_gait)),
            "chair_score_up": len(sit),
            "chair_score_initial_max": sum(v[0] == 4 for v in chair.values()),
            "walk_faster_and_any_knee_grade_up": len(faster & gains(knee, speed)),
            "walk_faster_and_both_knee_grades_down": sum(
                all(compare(s) < 0 for s in knee[i]) for i in faster
            ),
            "any_of_five_muscle_groups_up_among_walkers": len(leg_up),
            "any_of_five_muscle_groups_down_among_walkers": sum(
                any(compare(s) < 0 for s in all_legs[i]) for i in speed
            ),
            "faster_and_any_of_five_muscle_groups_up": len(faster & leg_up),
        },
        "same_interval_drop_then_two_higher_visits": {
            "knee_only": scans(knee),
            "any_of_five": scans(all_legs),
        },
    }
