"""Checks on derived ALS evidence, arithmetic invariants and optional full reproduction."""

import itertools
import os
import statistics
import tempfile
import unittest
from pathlib import Path

import numpy as np

from junction import (
    activity,
    clinical,
    coincidence,
    endplate,
    fus,
    human,
    motion,
    musk,
    recovery,
    tdp,
    view,
)
from junction.__main__ import REFERENCE, TASKS, calculate, load_results, serialize
from junction.sources import CATALOG, source

DATA = Path(os.environ.get("JUNCTION_DATA", "results/junction/inputs"))
ALL_INPUTS = all((DATA / x["name"]).is_file() for x in CATALOG.values())


class Arithmetic(unittest.TestCase):
    def test_half_open_time_windows_and_ordinary_frames(self):
        rec = fus.Traces(
            np.array([0, 59, 60, 60, 69, 70, 119, 120]), np.arange(8.0)[:, None], ["B"], {}
        )
        self.assertEqual(rec.interval(60, 70).ravel().tolist(), [2, 3, 4])
        self.assertEqual(rec.interval(70, 120).mean(), 5.5)
        rec.signal[3, 0] = np.nan
        with self.assertRaises(ValueError):
            rec.interval(60, 70)

    def test_drop_one_per_arm_exhaustive(self):
        x, y = np.array([4, 3, 1, -1.0]), np.array([1, 0, 6.0])
        all_values = [
            np.delete(x, i).mean() - np.delete(y, j).mean()
            for i, j in itertools.product(range(4), range(3))
        ]
        self.assertEqual(fus.leave_one(x, y), [min(all_values), max(all_values)])

    def test_subset_bounds_all_subsets(self):
        vals = [1.5, 1.5, 3, 3, 4, 8]
        for m in range(1, 7):
            low, high = recovery.bounds(6, m, statistics.mean(vals), statistics.stdev(vals), 2.0, 0)
            changes = [2.0 - statistics.mean(s) for s in itertools.combinations(vals, m)]
            self.assertLessEqual(low, min(changes) + 1e-12)
            self.assertGreaterEqual(high, max(changes) - 1e-12)
        self.assertAlmostEqual(low, high)
        with self.assertRaises(ValueError):
            recovery.bounds(5, 6, 1, 1, 1)

    def test_subset_extreme_is_attainable(self):
        # Equal values within each of two disjoint subsets give equality.
        vals = [1.0, 1.0, 4.0, 4.0, 4.0]
        low, _ = recovery.bounds(5, 3, statistics.mean(vals), statistics.stdev(vals), 6.0, 0)
        self.assertAlmostEqual(low, 2.0)

    def test_only_ordinary_means_get_subset_bound(self):
        with self.assertRaises(ValueError):
            recovery.sensitivity({"name": "Rotarod", "statistic": "Predicted Mean"}, 1)

    def test_fluorescence_interval_is_not_a_paired_contrast(self):
        x = endplate.contrasts([75, 39, 35, 10], 1)
        self.assertEqual(x["additive_interaction_pp"], (75 - 39) - (35 - 10))
        self.assertEqual(x["lower_gap_label_stress_pp"], 74 - 40)

    def test_empirical_distributions_allow_crossings(self):
        self.assertEqual(
            tdp.threshold_comparison([0, 2], [1, 1]), {"thresholds": 2, "higher": 1, "lower": 1}
        )

    def test_markers_and_static_edge(self):
        b = np.array([128, 205, 205, 128, 128, 200])
        self.assertEqual(motion.markers(b).tolist(), [1, 5])
        positions = np.zeros((60, 8)) + 101
        positions[21:24, :] += 4
        self.assertEqual(motion.displacements(positions, [20, 45]).tolist(), [4.0, 0.0])

    def test_paired_margin_bounds_against_binary_records(self):
        for n in range(1, 7):
            for available in range(n + 1):
                for a in range(available + 1):
                    for b in range(n + 1):
                        # A has a positives, then observed negatives, then missing.
                        counts = []
                        for positions in itertools.combinations(range(n), b):
                            only_a = a - sum(x < a for x in positions)
                            only_b = sum(a <= x < available for x in positions)
                            counts.append((only_a, only_b, only_a - only_b))
                        got = clinical.paired_bounds(n, a, available, b)
                        for k, values in zip(
                            (
                                "first_positive_second_negative",
                                "first_negative_second_positive",
                                "paired_net_positive_count",
                            ),
                            zip(*counts),
                        ):
                            self.assertEqual(got[k], [min(values), max(values)])
        with self.assertRaises(ValueError):
            clinical.paired_bounds(5, 4, 3, 1)

    def test_mixed_bounds_by_enumerating_possible_subsets(self):
        for total, weak, yes, pma in [(8, 5, 2, 3), (7, 4, 4, 2), (6, 5, 0, 1), (8, 7, 3, 3)]:
            ratios = []
            for excluded in itertools.combinations(range(total), pma):
                remaining = set(range(weak)) - set(excluded)
                if remaining:
                    ratios.append(100 * sum(i >= yes for i in remaining) / len(remaining))
            bounds = clinical.mixed(total - pma, pma, weak, yes)["pct_among_weak_ALS"]
            self.assertAlmostEqual(bounds[0], min(ratios))
            self.assertAlmostEqual(bounds[1], max(ratios))

    def test_bad_cache_is_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp) / CATALOG["fus"]["name"]
            p.write_bytes(b"unrecognized")
            with self.assertRaises(ValueError):
                source(temp, "fus", download=True)
            self.assertEqual(p.read_bytes(), b"unrecognized")


class PublishedSummaries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = load_results()

    def test_differences_cancel_a_compartment_offset(self):
        t, c = {"axon": -1.2, "soma": 0.3}, {"axon": 0.8, "soma": 0.25}
        for a, s in ((0.3957177, 0), (-0.08, 1.5)):

            def shift(x, a=a, s=s):
                return {"axon": x["axon"] + a, "soma": x["soma"] + s}

            self.assertAlmostEqual(
                activity.compartment_contrast(t, c)["relative_factor"],
                activity.compartment_contrast(shift(t), shift(c))["relative_factor"],
            )

    def test_muscle_bounds_exhaustive_unknown_pairing(self):
        def pairs(items):
            if not items:
                yield []
                return
            for i in range(1, len(items)):
                for tail in pairs(items[1:i] + items[i + 1 :]):
                    yield [(items[0] + items[i]) / 2] + tail

        for x in ([1.0, 8.0, 4.0, 6.0, 9.0], [9.0, 1.0, 27.0, 13.0, 7.0, -0.4]):
            n = 3
            result = musk.mouse_bounds(x, n)
            mouse = (
                [g for g in pairs(x)]
                if len(x) == 6
                else [[z] + g for i, z in enumerate(x) for g in pairs(x[:i] + x[i + 1 :])]
            )
            for f, field in [
                (statistics.mean, "mean"),
                (lambda y, n=n: statistics.stdev(y) / n**0.5, "sem"),
            ]:
                for end, fun in (("min", min), ("max", max)):
                    self.assertAlmostEqual(result[f"mouse_{field}_{end}"], fun(map(f, mouse)))

    def test_shift_expectation_by_enumeration(self):
        q = np.array([[1, 1, 0, 0], [0, 1, 1, 0], [1, 1, 1, 1], [1, 0, 0, 0]], bool)
        keep = np.array([True, True, False, True])
        x = coincidence.occupancy(q, keep, len(keep))
        counts = []
        for offset in itertools.product(range(3), repeat=4):
            shifted = np.column_stack([np.roll(q[keep, i], n) for i, n in enumerate(offset)])
            counts.append(int(shifted.any(1).sum()))
        self.assertAlmostEqual(x[-1], statistics.mean(counts))
        self.assertEqual(list(x[:4]), [3, 5, 3, 2])

    def test_r244rr_count_scenarios(self):
        d = self.data["activity"]["contractions"]
        self.assertEqual(d["matching_frame_rows"], 164)
        for day, r in d["by_myoD_day"].items():
            for group in ("Isogenic", "FUSR244RR"):
                g = r[group]
                self.assertAlmostEqual(
                    g["sum_per_min"],
                    4 * g["positive_bins"] / g["bins"] * g["mean_per_positive_bin_per_min"],
                    places=7,
                )
            self.assertEqual(r["myoDalone"]["total_count"], 0)
            c = r["comparisons"]
            self.assertGreater(min(c["positive_only_control_gap_per_min_by_column"]), 0)
            self.assertGreater(c["positive_only_gap_drop_one_frame_each"][0], 0)
            lo, hi = c["hypothetical_distinct_events_gap_per_min"]
            self.assertLess(lo, 0)
            self.assertGreater(hi, 0)
            a = c["replace_with_day_max"][0]
            self.assertEqual(a["gap_drop_one_frame_each_fixed_cap"][0] > 0, day != "51")
        r = d["by_myoD_day"]["49"]
        self.assertEqual([r[k]["positive_bins"] for k in ["Isogenic", "FUSR244RR"]], [68, 69])
        a = r["comparisons"]["replace_with_day_max"]
        self.assertAlmostEqual(a[0]["filled_rate_per_min"], (895 + 7 * 78) / 38)
        self.assertLess(a[2]["remaining_control_gap_per_min"], 0)

        self.assertEqual(r["comparisons"]["minimum_extra_distinct_control_counts"], 895 - 848 + 1)
        self.assertEqual(r["comparisons"]["possible_extra_control_counts"], 1717 - 848)

    def test_human_clinical_margins(self):
        z = self.data["clinical"]
        pairing = z["ALS_only_study"]["combined_preserving_onset_groups"]
        self.assertEqual(pairing["paired_n"], 104)
        self.assertEqual(pairing["paired_net_positive_count"], [9, 29])
        self.assertEqual(pairing["first_positive_second_negative"], [9, 49])
        self.assertEqual(pairing["first_negative_second_positive"], [0, 28])
        mix = z["mixed_study"]["compatible"]
        self.assertEqual(mix["allocations"], 13)
        self.assertEqual(mix["ALS_weak_without_recorded_decrement_count"], [16, 22])
        self.assertAlmostEqual(mix["pct_among_weak_ALS"][0], 100 * 16 / 35)
        self.assertAlmostEqual(mix["pct_among_weak_ALS"][1], 100 * 22 / 35)

    def test_human_detection_and_common_signal_are_distinct(self):
        y = human.block(["a", "b", "c"], dict.fromkeys("abc", 1), {"a": 6, "b": 9}, {"a": 2, "c": 6})
        self.assertEqual([y[k] for k in ("donors", "cells", "CHT", "ChAT", "both")], [1, 3, 2, 2, 1])
        self.assertEqual(y["conditional_median_signal_ratio"], 3)
        self.assertIsNone(human.block([], {}, {}, {})["conditional_median_signal_ratio"])

    def test_human_coverage_heterogeneity(self):
        d = self.data["human"]
        for group, total in (("CTL", [2, 25, 16, 16, 15]), ("ALS", [3, 75, 12, 27, 4])):
            z = d["measurement_coverage"][group]
            self.assertEqual(
                [z["all"][k] for k in ("donors", "cells", "CHT", "ChAT", "both")], total
            )
            for k in ("cells", "CHT", "ChAT", "both"):
                self.assertEqual(
                    sum(b[k] for b in z["by_other_recorded_rows_lower_inclusive"].values()),
                    z["all"][k],
                )
        self.assertFalse(d["published_ALS_vs_CTL"]["SLC5A7"]["BH_sig_as_listed"])
        self.assertEqual(d["other_rows_with_same_CTL_count"]["n"], 141)

    def test_screen_hit_is_outside_authors_overlap(self):
        d = self.data["human"]["separate_iPSC_slope_screen"]
        self.assertEqual(
            [d[k] for k in ("fast_control", "slow_control", "fast_slow")], [87, 180, 84]
        )
        self.assertEqual([d["shared_control"], d["prognostic_overlap"]], [21, 41])
        self.assertFalse(d["SLC5A7"]["in_prognostic_overlap"])
        self.assertLess(d["SLC5A7"]["neg_vs_pos_log2_FC"], 0)

    def test_protein_source_comparison(self):
        data = self.data["localization"]
        x = data["protein"]["source_comparison"]
        self.assertEqual([x[k]["padj_identical"] for k in ["axon", "soma"]], [5067, 8227])
        self.assertEqual(x["axon"]["opposite_signs"], 1379)
        self.assertEqual(x["soma"]["opposite_signs"], 0)
        self.assertIsNone(data["protein"]["by_gene"]["SLITRK2"]["axon"])
        for ref in ("CHAT", "SLC18A3"):
            row = data["SLC5A7_relative_to"][ref]
            self.assertEqual(row["log2_S6"], row["log2_Figshare"])
            self.assertAlmostEqual(row["log2_S6"]["relative_factor"], 0.430, places=3)
            self.assertLess(row["median_LFQ"]["relative_factor"], 1)
            self.assertGreater(row["RNA_S8"]["relative_factor"], 1)

    def test_time_and_bar_conventions(self):
        f = self.data["fus"]

        def first(v, k):
            return next(i["duration"] for i in v if i[k][2] < 0)

        self.assertEqual(first(f["cumulative_muscle"], "mean"), 16)
        self.assertEqual(first(f["cumulative_muscle"], "median"), 14)
        self.assertEqual(
            first(f["clock_sensitivity"]["cumulative_on_approximate_clock"], "mean"), 15
        )
        self.assertEqual(sum(f["same_values_across_panels"]["3J_vs_9B"].values()), 15)
        self.assertEqual(self.data["endplate"]["contrasts"]["6e_FUS1"]["upper_printed_gap_pp"], 35)

    def test_structural_and_muscle_summaries(self):
        h = self.data["hud"]["panels"]
        for k in ("Fig_5C", "Fig_S8B"):
            self.assertGreater(h[k]["alpha_BTX_pct"]["HuD"]["all_pair_differences"][0], 0)
        m = self.data["musk"]
        self.assertEqual(m["drawn_marks"], 92)
        self.assertTrue(all(x["x17_minus_gr_pp"] > 5 for x in m["tenth_over_first_40Hz_estimates"]))
        lo, hi = m["x17_minus_gr"]["mouse_mean"]
        self.assertAlmostEqual(lo, 5.703, places=3)
        self.assertAlmostEqual(hi, 7.083, places=3)

    def test_offline_view(self):
        import json

        page = view.render(self.data)
        self.assertNotIn("__RESEARCH_DATA__", page)
        self.assertNotIn("<script src", page)
        content = page.split('id="data">', 1)[1].split("</script>", 1)[0]
        d = json.loads(content)
        self.assertEqual([a["non_diffuse"] for a in d["endplates"]], [10, 35, 39, 75])
        self.assertEqual([len(d[key]) for key in ("calcium", "markers", "c9")], [60, 24, 6])
        self.assertEqual(d["activity"]["49"]["FUSR244RR"]["total_count"], 895)

    def test_optional_movie_summary(self):
        import json

        data = json.loads((REFERENCE / "coincidence.json").read_text("utf8"))
        self.assertEqual(len(coincidence.MOVIES), data["movies"])
        self.assertEqual(len(data["settings"]), 64)
        self.assertGreater(min(x["excess_overlap_drop_one_movie"][0] for x in data["settings"]), 0)
        ref = next(
            x
            for x in data["settings"]
            if x["metric"] == "sd" and x["mask_global"] and x["threshold"] == 2 and x["block_s"] == 5
        )
        self.assertEqual(
            [ref["occupied_region_slots"], ref["occupied_times"], ref["times_multiple"]],
            [3163, 2631, 472],
        )

    def test_isogenic_and_other_controls(self):
        data = self.data["endplate"]
        self.assertEqual([b["endplates"] for b in data["bars"]["6e"]], [273, 73, 381, 285])
        self.assertEqual([b["non_diffuse"] for b in data["bars"]["6e"]], [75, 39, 35, 10])
        for panel in data["contrasts"].values():
            self.assertGreater(panel["min_gap_under_any_aligned_weight_pp"], 0)
        # Do not infer an invariant additive interaction.
        panel = data["contrasts"]["6d_FUS1"]
        self.assertLess(panel["non_diffuse"]["additive_interaction_pp"], 0)
        self.assertGreater(panel["dense_or_complex_by_complement"]["additive_interaction_pp"], 0)

    def test_fus_window_reconstruction_is_distinct(self):
        x = self.data["fus"]
        self.assertEqual(x["overlap"]["identical"], 26)
        self.assertEqual(x["overlap"]["different_7H_9F"], [["AR", "P"]])
        a = x["window_audit"]
        self.assertEqual(a["9F_vs_9G"]["best_post"], {"n": 67, "slices": [[255, 300]]})
        self.assertEqual(a["9F_vs_9G"]["post_256"]["matched"], 0)
        self.assertEqual(a["9C_vs_9D"]["best_post"], {"n": 75, "slices": [[255, 511]]})

    def test_peak_and_late_are_distinct(self):
        f = self.data["fus"]
        c = f["muscle_sh_minus_scr"]
        for line in fus.LINES:
            self.assertGreater(c["early_peak"][line]["drop_one_each"][0], 0)
            self.assertGreater(c["range_above_mean_of_six_ranges"][line]["mean"], 0)
            row = f["traces"]["9F"]
            for a in ("scr", "sh"):
                r = row[a][line]
                self.assertAlmostEqual(
                    r["minute"]["mean"],
                    (42 * r["early"]["mean"] + 213 * r["late"]["mean"]) / 255,
                    places=8,
                )
        self.assertAlmostEqual(c["early"]["FUS-3"]["mean"], 0.2696, places=3)
        self.assertLess(c["minute"]["FUS-3"]["drop_one_each"][1], 0)
        self.assertGreater(c["minute"]["FUS-3"]["drop_three_in_order"][1], 0)
        self.assertGreater(c["late"]["equal_line"]["mean"], 0)
        self.assertLess(c["late"]["equal_line"]["median"], 0)
        self.assertTrue(all(r["late"][2] < 0 for r in f["sensitivity"]))
        self.assertTrue(all(r["mean"][2] < 0 for r in f["cumulative_muscle"][15:]))

    def test_fus_target_check(self):
        pub = self.data["fus"]["published"]
        self.assertLess(pub["5F"]["FUS-2"]["sh_over_scr_geomean"], 1)
        self.assertGreater(pub["9B"]["FUS-2"]["sh_over_scr_geomean"], 1)
        self.assertNotIn("NT", pub["9H"]["FUS-2"])
        e = self.data["expression"]["reported_estimates"]
        self.assertIsNone(e["DEG_MN_FUS_KO"]["SLITRK2"]["padj"])
        self.assertGreater(e["DEG_MN_FUS_P525L_heteroz"]["SLITRK2"]["padj"], 0.5)
        self.assertLess(e["DEG_MN_FUS_P525L_homoz"]["SLITRK2"]["padj"], 1e-70)

    def test_organoid_check_with_sign_reversal(self):
        org = self.data["organoids"]
        self.assertEqual(org["marker_count"], 386)
        self.assertLess(org["max_contrast_gap_from_errorbar_centres"], 0.021)
        self.assertEqual(len(org["marker_checks"]), 32)
        self.assertEqual(sum(d["n_markers"] > d["caption_n_max"] for d in org["marker_checks"]), 2)
        for r in org["bars"]:
            self.assertAlmostEqual(
                r["increment_minus_vehicle_increment_est"],
                r["glu_minus_vehicle_est"] - r["baseline_minus_vehicle_est"],
                places=7,
            )
            if r["duration"] == "5d" and r["model"] == "C9ALS" and r["group"] == "G6414_2":
                self.assertLess(r["glu_minus_vehicle_est"], 0)
                self.assertGreater(r["increment_minus_vehicle_increment_est"], 0)
        rows = [
            r for r in org["deletion_stress"] if r["duration"] == "18h" and r["group"] == "G6414_2"
        ]
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(r["min_glu_drop_one_each"] > 0 for r in rows))
        self.assertEqual(sum(r["min_drop_one_each"] < 0 for r in rows), 2)
        self.assertEqual(sum(r["n_drawn"] for r in org["day50_S3F_separate"].values()), 40)

    def test_movie_single_clip(self):
        m = self.data["motion"]
        self.assertEqual([m[k]["marker_count"] for k in ("s4", "s5", "s6")], [24, 27, 27])
        d = m["s4"]
        self.assertEqual(
            [a["index"] for a in d["annotations"] if a["edge_change_px"] == 0], [14, 24]
        )
        self.assertEqual(d["robustness"]["same_two_lowest_as_intensity"], 36)

    def test_contraction_weighting(self):
        d = self.data["local"]["mouse_TDP_8f"]
        self.assertAlmostEqual(d["change_pp"], 18.846259, places=5)
        self.assertAlmostEqual(d["pooled_change_pp"], 100 * (717 / 944 - 414 / 741))
        self.assertTrue(14 < d["drop_one_each"][0] < d["change_pp"] < d["drop_one_each"][1] < 22)
        trials = self.data["local"]["human_C9_3h"]["trials"]
        self.assertEqual([t["positive_only"]["lower"] for t in trials], [4, 2, 0])

    def test_synapse_distribution(self):
        for key, expected in [("evoked", 1), ("spontaneous", 3)]:
            batches = self.data[key]["batches"]
            self.assertEqual(sum(b["median_difference"] > 0 for b in batches), expected)
            self.assertTrue(all(b["omit_largest_in_both"] > 0 for b in batches))

    def test_functional_recovery_and_relative_preservation(self):
        m = self.data["motor"]
        self.assertLess(m["panels"]["31"]["final_minus_baseline"]["TDP43-Senolytic"], 0)
        self.assertGreater(m["panels"]["31"]["treated_minus_disease"]["Final time point"], 0)
        for key in ("rotarod_sample_SD", "rotarod_population_SD"):
            for time in ("Mid-time point", "Final time point"):
                self.assertGreater(m[key][time]["TDP43-Senolytic"][0], 0)
                self.assertEqual(
                    m[key][time]["difference_of_changes"][0] > 0, time == "Mid-time point"
                )

    @unittest.skipUnless(ALL_INPUTS, "set JUNCTION_DATA or run python -m junction --download")
    def test_reproduce_from_verified_files(self):
        for key in TASKS:
            with self.subTest(key=key):
                ref = (REFERENCE / (key + ".json")).read_text(encoding="utf8")
                self.assertEqual(serialize(calculate(key, DATA)), ref)


if __name__ == "__main__":
    unittest.main()
