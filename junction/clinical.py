"""What published margins imply about repeated electrical responses in humans.

No subject records are used or reconstructed. These are counting constraints,
with no independence assumption and no estimand for a causal treatment effect.
"""

import re
from fractions import Fraction
from xml.etree import ElementTree as ET

from .sources import require


def _plain(element):
    return " ".join("".join(element.itertext()).split())


def _numbers(pattern, text):
    (match,) = re.findall(pattern, text)
    return tuple(map(int, match))


def paired_bounds(total, first_positive, first_measured, second_positive):
    """Test B was recorded for everyone. Test A may be missing for some.

    Among A positives, 0..A+ can have negative B subject to the total B margin.
    For the paired difference, B positives can occur inside or outside the
    observed A subset. The two endpoint tables need not be the same.
    """
    require(
        0 <= first_positive <= first_measured <= total and 0 <= second_positive <= total,
        "Incompatible group sizes",
    )
    missing = total - first_measured
    return {
        "paired_n": first_measured,
        "first_positive_second_negative": [
            max(0, first_positive - second_positive),
            min(first_positive, total - second_positive),
        ],
        "first_negative_second_positive": [
            max(0, first_measured - first_positive + second_positive - total),
            min(first_measured - first_positive, second_positive),
        ],
        "paired_net_positive_count": [
            first_positive - min(second_positive, first_measured),
            first_positive - max(0, second_positive - missing),
        ],
    }


def als(path):
    root = ET.parse(path)
    (table,) = [w for w in root.findall(".//table-wrap") if _plain(w.find("label")) == "Table 2"]
    rows = [[_plain(cell) for cell in row] for row in table.findall(".//tr")]
    require(rows[0][1:4] == ["All patients", "UL onset", "non-UL onset"], "RNS T2 group order")
    strata = ("all", "upper_limb_onset", "other_onset")
    counts = {key: {} for key in strata}
    for i, row in enumerate(rows):
        if row[0] in ("Del", "Trap", "APB"):
            label = row[0]
            require(rows[i + 1][0] == "n" and rows[i + 3][0] == "sensitivity", "RNS T2 labels")
            for j, key in enumerate(strata, 1):
                yes, n = _numbers(r"\((\d+)/(\d+)\)", rows[i + 3][j])
                require(yes <= n == int(rows[i + 1][j]), "RNS denominator")
                counts[key][label] = [yes, n]
    for label in ("Del", "Trap", "APB"):
        require(
            counts["all"][label] == [sum(counts[g][label][k] for g in strata[1:]) for k in (0, 1)],
            "RNS strata",
        )
    n, upper, other = _numbers(
        r"All patients\s*\(n = (\d+)\)UL onset\s*\(n = (\d+)\)non-UL onset\s*\(n = (\d+)\)",
        _plain(root.findall(".//table-wrap")[0]),
    )
    results = {}
    for key, total in zip(strata, (n, upper, other)):
        slot = counts[key]
        trap, n_trap = slot["Trap"]
        require(n_trap == total, "Need complete second muscle")
        results[key] = paired_bounds(total, *slot["Del"], trap)
    joined = {"paired_n": sum(results[g]["paired_n"] for g in strata[1:])}
    for field in (
        "first_positive_second_negative",
        "first_negative_second_positive",
        "paired_net_positive_count",
    ):
        joined[field] = [sum(results[g][field][i] for g in strata[1:]) for i in (0, 1)]
    joined["paired_net_pp"] = [
        100 * x / joined["paired_n"] for x in joined["paired_net_positive_count"]
    ]
    return {
        "table2_positive_over_assessed": counts,
        "deltoid_first_trapezius_second": results,
        "combined_preserving_onset_groups": joined,
        "source": "Fujii 2025, Tables 1 and 2, study criterion >5%",
    }


def mixed(als_n, pma_n, weak, positive_among_weak):
    """Allow all assignments of the PMA count to the three published groups."""
    negative_among_weak = weak - positive_among_weak
    not_weak = als_n + pma_n - weak
    require(
        0 <= positive_among_weak <= weak and not_weak >= 0 and min(als_n, pma_n) >= 0,
        "Incompatible diagnostic margins",
    )
    pairs = set()
    for n in range(min(pma_n, negative_among_weak) + 1):
        for p in range(min(pma_n - n, positive_among_weak) + 1):
            if 0 <= pma_n - n - p <= not_weak and weak > n + p:
                pairs.add((negative_among_weak - n, weak - n - p))
    require(pairs, "No compatible allocation with weakness in the ALS group")
    fractions = sorted(Fraction(a, b) for a, b in pairs)
    return {
        "allocations": len(pairs),
        "ALS_weak_count": [min(b for _, b in pairs), max(b for _, b in pairs)],
        "ALS_weak_without_recorded_decrement_count": [
            min(a for a, _ in pairs),
            max(a for a, _ in pairs),
        ],
        "pct_among_weak_ALS": [100 * float(x) for x in (fractions[0], fractions[-1])],
    }


def mnd(path):
    text = " ".join(_plain(p) for p in ET.parse(path).findall(".//body/sec/p"))
    text = text.replace("Six patients met criteria", "6 patients met criteria")
    text = re.sub(r"Twenty[-‐]two of the", "22 of the", text)
    pma, als_n = _numbers(r"(\d+) patients met criteria for PMA and (\d+) for ALS", text)
    total_pos, total = _numbers(r"at least one muscle was observed in (\d+)/(\d+)", text)
    no_dec, weak = _numbers(
        r"(\d+) of the (\d+) \([\d.]+%\) patients had weakness with no significant decrement", text
    )
    (yes,) = re.findall(r"only (\d+) \([\d.]+%\) of them had abnormal decrement", text)
    require(
        als_n + pma == total and int(yes) + no_dec == weak and total_pos + no_dec == total,
        "MND totals",
    )
    return {
        "source": "Alanazy 2017, Results, study criterion at least 10%",
        "ALS": als_n,
        "PMA": pma,
        "with_hand_weakness": weak,
        "with_weakness_and_decrement": int(yes),
        "with_weakness_without_recorded_decrement": no_dec,
        "compatible": mixed(als_n, pma, weak, int(yes)),
    }


def analyze(als_file, mixed_file):
    return {"ALS_only_study": als(als_file), "mixed_study": mnd(mixed_file)}
