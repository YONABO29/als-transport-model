"""Offline controls. The optional end-to-end test uses only local pinned data."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import log
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from figure6 import WORKBOOK, analyze, growth_ceiling, peak_score, verified_file
from grasping import overlap_bounds, summarize, thresholds
from kymographs import block_excess, bright_pixels, measures


class TestImages(unittest.TestCase):
    def test_permutation_expectations_exhaustively(self):
        mask = np.array([[1, 1, 0, 0], [1, 0, 0, 1], [1, 0, 1, 0],
                         [0, 1, 1, 0], [0, 1, 0, 1]], dtype=bool)
        for gap in (1, 2, 3, 4):
            actual = measures(mask, gap)
            stats = [measures(mask[list(order)], gap) for order in permutations(range(5))]
            self.assertAlmostEqual(actual["H"], np.mean([s["H_lag"] for s in stats]))
            self.assertAlmostEqual(actual["shuffled"], np.mean([s["continuous"] for s in stats]))

    def test_blocks_against_all_orders(self):
        rng = np.random.default_rng(126)
        rows = np.repeat(rng.permutation(np.arange(20) % 3), 8)
        mask = np.column_stack((np.ones(160), np.eye(3)[rows], np.zeros(160))).astype(bool)
        mask[32:112, 1:4] = [True, False, False]
        chunks = mask.reshape(5, 32, -1)

        def brute(m):
            return sum(m[i:i+65].all(axis=0).sum() for i in range(96)) / (96*2)

        expected = np.mean([brute(chunks[list(p)].reshape(160, -1))
                            for p in permutations(range(5))])
        self.assertAlmostEqual(block_excess(mask), brute(mask)-expected)

    def test_fixed_position_is_not_proof_of_a_stalled_particle(self):
        # Same image if the emitter at this site is replaced at each time.
        stats = measures(np.tile([True, False, False], (101, 1)))
        self.assertAlmostEqual(stats["H"], 1)
        self.assertAlmostEqual(stats["continuous"], 1)
        self.assertAlmostEqual(stats["excess"], 0)

    def test_crossing_and_stationary_patterns_differ(self):
        traveling = np.eye(5, dtype=bool)[np.arange(40) % 5]
        stats = measures(traveling, 5)
        self.assertAlmostEqual(stats["H_lag"], 1)
        self.assertAlmostEqual(stats["continuous"], 0)

    def test_brightness_invariance_and_failures(self):
        x = np.random.default_rng(4).normal(size=(14, 63))
        np.testing.assert_array_equal(bright_pixels(x), bright_pixels(4*x+105))
        with self.assertRaises(ValueError):
            bright_pixels(np.ones_like(x))
        with self.assertRaises(ValueError):
            measures(bright_pixels(x), 14)

    def test_one_speed_per_group(self):
        score = peak_score([Fraction(5)], [Fraction(4)])
        self.assertAlmostEqual(score["difference"], .08192)
        self.assertAlmostEqual(score["s_um_s"], -20*log(.8))
        with self.assertRaises(ValueError):
            peak_score([Fraction(1)], [Fraction(1)])

    def test_default_does_not_fetch_or_overwrite(self):
        with TemporaryDirectory() as d:
            with self.assertRaises(FileNotFoundError):
                verified_file(d, WORKBOOK)
            p = Path(d) / WORKBOOK
            p.write_bytes(b"different")
            with self.assertRaises(ValueError):
                verified_file(d, WORKBOOK, download=True)
            self.assertEqual(p.read_bytes(), b"different")

    def test_fixed_stalls_and_conserved_denominator(self):
        bound = growth_ceiling([65], [50], [20])
        self.assertEqual(bound["growth_upper_pct_if_stalls_fixed"], [50])
        self.assertEqual(bound["minimum_WT_minus_upper_pp"], 15)
        for point in bound["conditional_requirements"]:
            f = point["fragmented_to_growing_fraction"]
            low, high = point["stalled_to_growing_fraction_range"]
            self.assertEqual(low, high)
            self.assertAlmostEqual(30 + 20*f + 50*low, 65)
        with self.assertRaises(ValueError):
            growth_ceiling([65], [90], [20])


class TestGrasping(unittest.TestCase):
    def test_weekly_bounds_without_assuming_column_pairing(self):
        for n in range(1, 8):
            for a, b in product(range(n+1), repeat=2):
                possible = [sum(j < a for j in positions)
                            for positions in combinations(range(n), b)]
                self.assertEqual(overlap_bounds(n, a, b), [min(possible), max(possible)])
        for inputs in [(0, 0, 0), (12, 13, 4), (12, -1, 5), (2.1, 0, 1)]:
            with self.assertRaises(ValueError):
                overlap_bounds(*inputs)

    def test_nested_grasping_thresholds(self):
        self.assertEqual(thresholds([0, 1, 1, 1, 2, 2, 3]), [6, 3, 1])
        for row in ([], [-1, 2], [1, 1.5], [2, 4]):
            with self.assertRaises(ValueError):
                thresholds(row)


DATA = Path(os.environ.get("FIGURE6_DATA", "results/revisit/inputs"))


@unittest.skipUnless((DATA / WORKBOOK).is_file(), "optional: run python revisit.py --download")
class TestPinnedInputs(unittest.TestCase):
    def test_deposited_workbook_and_ten_images(self):
        result = analyze(DATA)
        table, images = result["worksheet"], result["kymographs"]
        self.assertAlmostEqual(table["moving_WT_minus_KO_pp"], 27.0175)
        self.assertEqual(table["groups"]["WT"]["forward_um_s"]["records"], 505)
        self.assertEqual(table["groups"]["KO"]["forward_um_s"]["records"], 207)
        empirical = table["speed_scenarios"]["empirical"]
        self.assertEqual(empirical["negative_zero_positive_knots"], [538, 1, 166])
        self.assertAlmostEqual(empirical["difference"], .07867497547)
        self.assertEqual(len(images["by_image"]), 10)
        delta = images["KO_minus_WT"]
        self.assertAlmostEqual(delta["H"], .290739862219)
        self.assertAlmostEqual(delta["H_lag"], .300224218349)
        self.assertAlmostEqual(delta["excess"], .067731295519)
        self.assertAlmostEqual(delta["block_first"], .040054516662)
        self.assertAlmostEqual(delta["block_last"], .036976410684)
        self.assertAlmostEqual(delta["centered"], .0004771362681)
        grid = images["filter_grid_KO_minus_WT"]
        self.assertEqual(len(grid), 27)
        self.assertGreater(min(x["excess"] for x in grid), 0)
        growth = result["separate_Fig7E_24h"]
        self.assertEqual(growth["groups_pct"]["KO_WT_STMN2"]["growing"], [71.59, 70.48])
        self.assertAlmostEqual(growth["minimum_WT_minus_upper_pp"], 14.36)
        bounds = growth["conditional_requirements"][-1]["stalled_to_growing_fraction_range"]
        np.testing.assert_allclose(bounds, [14.36/51.40, 21.49/54.55])
        mouse = summarize(DATA)["groups"]
        self.assertEqual(mouse["KO"]["left_counts"][5:], [[7, 1, 0], [8, 4, 0]])
        self.assertEqual(mouse["WT"]["left_counts"][6], [12, 11, 9])
        self.assertEqual(mouse["Het"]["left_counts"][6], [14, 14, 9])
        self.assertEqual([mouse[g]["weeks_5_and_6_if_same_units"][1]
                          for g in ("WT", "Het", "KO")], [[9, 10], [13, 13], [0, 1]])
