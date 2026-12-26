"""Regression tests, independent small counterexamples and optional full-source replays."""

import itertools
import json
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

from junction.__main__ import serialize
from junction.sources import source
from strength import (
    CATALOG,
    REFERENCE,
    calibration,
    force_order,
    hayden,
    innervation,
    innervation_source,
    intent,
    morioka,
    pairs,
    rat,
    repeat,
    rest,
    soleus,
    switch,
    tremblay,
    valor,
    walk,
    wan,
    wave,
)
from strength.__main__ import TASKS, compute, load


class PublishedSummaries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = load()

    def test_published_figure_from_summaries(self):
        from strength import ROOT
        from strength.overview import draw

        recorded = (ROOT / "figures" / "force.svg").read_text(encoding="utf8")
        self.assertEqual(recorded, draw(self.d["ehime"]))

    def test_public_offline_reader_matches_summaries(self):
        from strength import ROOT
        from strength.view import html

        page = (ROOT / "readers" / "ALS-04.html").read_text(encoding="utf8")
        self.assertEqual(page, html(self.d))

    def test_embedded_reader_has_reproducible_data(self):
        from strength.view import html

        text = html(self.d)
        self.assertNotIn("/*__DATA__*/", text)
        self.assertNotIn(" src=", text)
        obj, _ = json.JSONDecoder().raw_decode(text.split("const data=", 1)[1])
        self.assertEqual(obj["peg"], self.d["hu"])
        self.assertEqual(obj["chen"], self.d["chen"])
        self.assertEqual(len(obj["order"]), 6)
        self.assertEqual(
            obj["order"]["first_11"],
            self.d["soleus_check"]["force_sensitivity"]["force_order"]["first_11"],
        )
        self.assertEqual(obj["strictMatch"], {"treated": 3, "vehicle": 0})
        self.assertEqual(obj["fatigue"], self.d["repeat"]["measures"])
        self.assertEqual(
            obj["waves"]["46"]["phase"], self.d["wave"]["long"]["46"]["phase_check"]
        )
        self.assertEqual(obj["intent"], self.d["intent"]["label_clock"])

    def test_hand_tasks_and_inability_codes(self):
        a = self.d["hayden"]
        b = a["testability"]
        self.assertEqual(b["patients"], 51)
        self.assertEqual(b["complete_records"], 50)
        masks = b["all_combinations_grip_peg_tap"]
        self.assertEqual(sum(v["hands"] for v in masks.values()), 100)
        self.assertEqual(b["both_unable_but_tapped"], masks["001"])
        self.assertEqual(masks["001"]["hands"], 9)
        self.assertEqual(masks["001"]["people_either"], 6)
        self.assertEqual(b["both_unable"]["people_either"], 9)
        self.assertEqual(masks["111"]["people_both"], 30)
        self.assertEqual(a["source_audit"]["total_score_numeric"], 48)

    def test_held_people(self):
        x = self.d["hayden"]
        for key, n, h, a, b in [
            ("primary", 50, 100, 0.100954715, 0.089883387),
            ("complete", 42, 72, 0.084744441, 0.077328724),
        ]:
            u = x["peg"][key]
            self.assertEqual((u["people"], u["observations"]), (n, h))
            self.assertAlmostEqual(u["base_mae"], a, 6)
            self.assertAlmostEqual(u["plus_mae"], b, 6)
            lo, _, hi = u["reduction_bootstrap_025_50_975"]
            self.assertLess(lo, 0)
            self.assertGreater(hi, 0)
            self.assertGreater(u["reduction_dropping_one"][0], 0)
        self.assertEqual(x["sides"]["primary"]["peg_favors_grip"], 12)
        self.assertEqual(x["sides"]["complete"]["peg_favors_tap"], 2)
        self.assertLess(x["self_report"]["items"]["reduction"], 0)
        pair = x["hand_comparisons"]["both_complete"]
        self.assertLess(pair["within_person_difference"]["reduction"], 0)
        self.assertGreater(
            pair["own_grip_other_tap"]["relative_pct"],
            pair["own_grip_own_tap"]["relative_pct"],
        )
        self.assertEqual(
            x["hand_comparisons"]["all"]["nested_post_hoc"]["selected"]["extension"], 50
        )

    def test_return_relative_to_known_loss(self):
        m = self.d["walk"]["three_visits"]
        self.assertEqual(m["mean_quadriceps_kgf"]["regained"], 1.25)
        self.assertEqual(m["assignment_sensitivity"]["minimum_regained_kgf"], 0.4)
        self.assertEqual(
            m["assignment_sensitivity"]["legs_above_first_at_last_possible"], [0, 1]
        )
        self.assertAlmostEqual(m["two_min_m"]["end_pct_first"], 12770 / 157.3, 3)
        self.assertAlmostEqual(m["two_min_m"]["regained_pct_loss"], 4660 / 76.2, 3)
        self.assertGreater(m["ten_m_max_time_delta_s_first_to_last"], 0)

    def test_hand_tasks_and_absolute_force(self):
        d = self.d["ehime"]
        self.assertEqual(d["people_with_serial_task"], 2)
        self.assertEqual(d["people_unchanged_alsfrs"], 2)
        self.assertEqual(d["hands_stef_up_grip_down"], 4)
        self.assertEqual(d["hands_stef_up_grip_down_if_abstract"], 4)
        self.assertEqual(d["endpoints_matching_english"], 3)
        self.assertEqual(d["endpoints_matching_figure_increment"], 4)
        self.assertEqual(d["hands_stef_up_both_forces_down"], 2)
        self.assertEqual(d["grip_change_kg"]["range"], [-2.4, -0.2])
        a = d["stef_case_2_both_hands"]
        self.assertEqual(
            a["change_inside_six_marked_periods"]["sum_by_hand_sorted"], [-1, 8]
        )
        self.assertEqual(a["change_between_periods"]["sum_by_hand_sorted"], [-2, 9])
        self.assertEqual(a["final_gain_with_nonpositive_sum_inside"], 1)

    def test_peg_and_grip_use_only_shared_dates(self):
        e = self.d["hu"]
        for k in ("right", "left"):
            p = e[k]
            self.assertEqual(
                (p["printed_date_points_peg"], p["matched_dates"]), (14, 13)
            )
            for r in [
                p["nominal"],
                p["strict"],
                p["strict_omit_both_transitions_touching_position_change"],
            ]:
                self.assertEqual(sum(r.values()), 2 * r["transitions"])
            self.assertEqual(p["strict"]["transitions"], 12)
            self.assertEqual(
                p["strict_omit_both_transitions_touching_position_change"][
                    "transitions"
                ],
                10,
            )
            restricted = p["strict_omit_position_and_incomplete_interval"]
            self.assertEqual(restricted["transitions"], 9)
            self.assertEqual(restricted["grip_up_peg_down"], 2 if k == "right" else 0)
        self.assertEqual(
            e["right"]["strict_counts_over_9_marker_reads"]["grip_up_peg_down"], [2, 2]
        )
        self.assertEqual(
            e["right"]["strict_omit_both_transitions_touching_position_change"][
                "grip_up_peg_down"
            ],
            2,
        )
        self.assertEqual(e["right"]["last_peg_delta_over_9_reads"], [-8, -8])
        self.assertGreater(min(e["right"]["last_grip_delta_kg_over_9_reads"]), 1.6)

    def test_two_separate_hand_studies(self):
        info = self.d["shiga"]
        for k, x in [("inner_bar", 8.9), ("cross", 6.1)]:
            self.assertAlmostEqual(
                info["STEF_training_hand"][k]["change"], x, delta=0.18
            )
            self.assertGreater(info["STEF_comparison_hand"][k]["change"], 1)
        v = self.d["musaro"]
        self.assertGreater(v["real_normalized"][2], 116)
        self.assertLess(v["real_normalized"][3], 86)
        self.assertLess(v["max_absolute_shift_18_reads"], 0.1)
        self.assertLess(v["sham_normalized"][3], 82)

    def test_communication_table_is_not_a_longitudinal_endpoint(self):
        a = self.d["switch"]
        self.assertEqual(a["same_kendall_grade_pairs"], 51)
        self.assertEqual(a["pairs_with_different_counts"], 46)
        self.assertEqual(a["cross_purpose_pairs"], 36)
        self.assertEqual(a["cross_purpose_ordered_clicks"], 1)
        self.assertEqual(a["cross_purpose_ordered_strength"], 1)
        self.assertEqual(switch.concordance([2, 2, 1], [1, 0, 0]), 0.75)
        with self.assertRaises(ValueError):
            switch.concordance([0, 1], [False, False])

    def test_emg_independent_units(self):
        d = self.d["intent"]
        z = d["label_clock"]
        for key, m, out, gap, ok in [
            ("adaptive", 33, 138, 10, 20),
            ("released", 33, 9, 2, 28),
            ("own", 33, 49, 6, 24),
            ("available", 33, 23, 3, 27),
            ("cnn_als", 34, 86, 16, 16),
            ("cnn_healthy", 34, 242, 20, 12),
            ("cnn_healthy_plus_sma", 34, 234, 18, 14),
        ]:
            v = z[key]
            self.assertEqual(
                [v[x] for x in ("windows", "outside", "gap_windows", "marks", "gaps")],
                [4137, 2573, 1742, 34, 32],
            )
            self.assertEqual(
                [
                    v[x]
                    for x in (
                        "marks_hit",
                        "positive_outside",
                        "gaps_with_positive",
                        "both_hit_gap_no_run_at_least_1",
                    )
                ],
                [m, out, gap, ok],
            )
        self.assertEqual(z["released"]["adjacent_pair_both_hit"], 30)
        self.assertEqual(z["released"]["runs_clipped_in_gaps"], 2)
        self.assertEqual(z["adaptive"]["runs_clipped_in_gaps"], 11)
        self.assertEqual(d["paired_first_positives"]["adaptive_earlier"], 29)
        self.assertEqual(d["participants"], 1)

    def test_emg_time_origin_and_masking(self):
        d = self.d["intent"]
        review = d["released_review"]
        self.assertEqual(review["removed"], 129)
        self.assertEqual(
            review["removed"],
            review["own_rest"] + review["other_activity"] + review["other_short"],
        )
        self.assertAlmostEqual(
            review["negative_outside_released_pct"], 100 * 2435 / 2444, 5
        )
        self.assertEqual(sum(z["marks"] for z in d["index_and_time_crosscheck"]), 74)
        self.assertEqual(d["label_clock"]["cnn_als"]["marks_first_before_peak"], 10)
        self.assertAlmostEqual(
            d["label_clock"]["cnn_als"]["first_minus_mark_ms_mean"], -4.9149, 4
        )
        self.assertAlmostEqual(
            d["amplitude_matched_clock"]["cnn_als"]["first_minus_mark_ms_mean"],
            14.6884,
            4,
        )
        self.assertEqual(
            {z["gaps_with_positive"] for z in d["released_boundary_sensitivity"]}, {2}
        )
        self.assertEqual(len(d["released_boundary_sensitivity"]), 9)

    def test_emg_masks_clip_runs_and_keep_blocks_separate(self):
        # A single long run crosses an interior gap and both marked intervals.
        t = np.arange(13, dtype=float)
        labels = np.array([3.0, 9.0])
        flag = (t >= 2) & (t <= 8)
        q, first = intent.tally(t, labels, flag, 1, 1)
        self.assertEqual(q["runs_clipped_in_gaps"], 1)
        self.assertEqual(q["runs_start_in_gaps"], 0)
        self.assertEqual(q["marks_hit"], 2)
        self.assertEqual(q["marks_with_new_run"], 1)
        self.assertEqual(q["both_hit_gap_no_run_at_least_3"], 0)
        self.assertEqual(q["both_hit_gap_no_run_at_least_5"], 1)
        np.testing.assert_array_equal(first, [-1000.0, -1000.0])
        with self.assertRaises(ValueError):
            intent.tally(t, labels, flag, 3, 3)
        with self.assertRaises(ValueError):
            intent.tally(t, np.array([2.0, 5.0]), flag, 1, 1)
        for n in range(1, 7):
            for s in itertools.product([False, True], repeat=n):
                longest = max(map(len, "".join(str(int(i)) for i in s).split("0")))
                self.assertEqual(intent.longest_true(np.asarray(s)), longest)

    def test_both_walking_tasks(self):
        b = self.d["morioka"]
        self.assertEqual(b["paired_test_minimum_up_if_two_sided"]["at_least"], 10)
        for col, low in [("fig2_distance_m", 20), ("fig3_left_speed_m_per_s", 15)]:
            self.assertEqual(b[col]["stable_and_exposed"], 27)
            self.assertEqual(b[col]["counts"]["half_stroke_rounded_up"]["up_min"], low)
        self.assertEqual(
            [
                b["half_stroke_false_lines_per_chart"][str(x)]["both_up"]
                for x in range(4)
            ],
            [[5, 22], [3, 23], [1, 24], [0, 25]],
        )

    def test_measured_pathway_gap(self):
        b = self.d["tremblay"]
        e = b["2B_grip_g"]["treated"]
        self.assertEqual(e["last_above_first_if_same_column"], 0)
        self.assertEqual(e["last_above_first_unknown_matching"], [0, 2])
        x = b["4B_4C_4D"]["group_contrasts"]["11"]
        for key, ref in [("nerve_mN", 54.27), ("muscle_mN", 15.46), ("gap_mN", -38.81)]:
            self.assertAlmostEqual(x[key]["treated_minus_vehicle"], ref, 2)
        for selection in b["4B_4C_4D"]["group_contrasts"].values():
            n, m, g = (
                selection[k]["treated_minus_vehicle"]
                for k in ("nerve_mN", "muscle_mN", "gap_mN")
            )
            self.assertAlmostEqual(n, m - g, 5)
            self.assertLess(selection["gap_mN"]["leave_one_animal_out_delta"][1], 0)

    def test_derived_columns_and_timing(self):
        d = self.d["timing"]
        for k, a, b in [
            ("4I", "initial_18", [0, 160, 0]),
            ("4K", "initial_18", [0, 2, 160]),
        ]:
            self.assertEqual(
                d[k][a]["common_positions"]["agreements_at_minus_one_zero_plus_one"], b
            )
        self.assertEqual(d["peak_cells"]["missing_peak_entries"], 6)
        self.assertEqual(d["peak_cells"]["fully_equal_178_position_pairs"], 1)

    def test_rest_first_and_second_signal(self):
        d = self.d["rest"]
        self.assertEqual(d["number_of_settings"], 54)
        self.assertEqual(d["observed"]["paired_sweeps"], 182)
        self.assertEqual(
            d["observed"]["by_group"], {"treated": 6, "vehicle": 4, "wt": 4}
        )
        for pattern, n in [
            ("main", 24),
            ("hold_100ms", 24),
            ("without_missing_end", 18),
        ]:
            p = d[pattern]
            self.assertEqual(p["first_over_second"]["treated_greater"][-1], n)
            self.assertLess(
                p["first_relative_to_before"]["medians"]["treated"][-1], 100
            )
        self.assertEqual(
            d["changes_by_file"]["main"]["treated"]["ratio_increased_and_both_below"], 4
        )
        self.assertEqual(
            d["changes_by_file"]["ranges"]["treated"]["both_signals_above"], [1, 1]
        )
        self.assertEqual(
            d["candidate_workbook_conventions"]["32768"][
                "pairs_matching_columns_by_half"
            ],
            [78, 73],
        )

    def test_unresolved_cohorts_and_timing(self):
        s = self.d["innervation"]["file_consistency"]
        for name, expected in (
            ("same_number_10_or_11_rows_both_routes", (4, 2, 48)),
            ("same_number_all_11_rows_both_routes", (3, 1, 6)),
        ):
            v = s[name]
            c = v["comparisons"]["nerve_mN"]
            self.assertEqual(
                (v["n_treated"], v["n_vehicle"], c["positive_assignments"]), expected
            )
            self.assertEqual(
                c["positive_assignments"], c["assignments_including_observed"]
            )
            self.assertEqual(
                v["after_also_omitting_bilateral_and_conflicting_side"]["vehicle"], 0
            )
        groups = self.d["chen_mouse"]["groups"]
        self.assertEqual(
            groups["control"]["before_first_endpoint_rounds_after_reference"], 0
        )
        h = groups["late_high"]
        self.assertEqual(h["reference_days"], [149, 150])
        self.assertEqual(h["before_first_endpoint_rounds_after_reference"], 12)
        self.assertEqual(h["onset"]["crossed_by_day_126"], 0)
        self.assertEqual(groups["late_low"]["onset"]["crossed_by_day_126"], 1)
        self.assertEqual(h["onset"]["crossed_by_day_151"], 2)
        for w in ("0", "0.25", "0.5"):
            sub = h["sensitivity_in_pdf_points"][w]
            self.assertEqual(sub["later_both_higher_rounds"], [1, 1])
            self.assertEqual(sub["adjacent_later_pairs_both_higher"], [0, 0])
        self.assertEqual(
            h["sensitivity_in_pdf_points"]["1.5"]["adjacent_later_pairs_both_higher"],
            [0, 2],
        )

    def test_percentage_concordance_and_sign_test(self):
        d = self.d["rest"]
        v = d["software_peaks_vs_percentages"]
        ctrl = v["by_half"]
        for a, m in [("4I", 79), ("4K", 65)]:
            self.assertEqual((ctrl[a]["agree"], ctrl[a]["available"]), (m, 179))
            self.assertEqual(ctrl[a + "_reverse"]["agree"], 0)
        self.assertEqual(sum(v["all_26_by_group"].values()), 5)
        self.assertEqual(v["both_below_ratio_up_among_all_26_matches"], 3)
        a = d["published_joint"]["treated"]
        self.assertEqual(a["paired_ends"], 8)
        self.assertEqual(
            a["same_label_last_classifications"],
            {"n": 6, "yes_in_both": 3, "raw_only": 1, "table_only": 1, "neither": 1},
        )
        for group in d["published_joint"].values():
            count = group["both_below_and_ratio_up"]
            vals = np.array(
                [x["strict_counts_at_margins_pp_0_to_5"] for x in count.values()]
            )
            self.assertTrue((np.diff(vals, axis=0) <= 0).all())
            self.assertTrue((np.diff(vals, axis=1) <= 0).all())
            self.assertLessEqual(vals[0, 0], group["both_below"])

    def test_observed_repetition_limits(self):
        r = self.d["repeat"]
        s = r["sensitivity"]
        self.assertEqual(s["fixed_settings"], 21)
        self.assertEqual(s["first_difference_greater_than_last"], 57)
        self.assertEqual(s["settings_including_earlier_references"], 57)
        lo, hi = s["leave_one_treated_or_vehicle_out_difference_ranges"][-1]
        self.assertLess(lo, 0)
        self.assertGreater(hi, 0)
        for m, (x, y) in zip(
            ("peak", "held", "area"), [(24, 13), (24, 12), (23, 11)], strict=True
        ):
            z = r["measures"][m]
            profile = z["profiles"]["fixed"]
            self.assertEqual(len(profile["medians"]["treated"]), 18)
            self.assertEqual(profile["treated_greater"][0], x)
            self.assertEqual(profile["treated_greater"][-1], y)
            for name, i in [("first_7", 0), ("last_9", -1)]:
                for g, h in profile["medians"].items():
                    self.assertEqual(h[i], z["events"][name]["medians"][g])
            for t in [10, 20, 25, 30, 40, 50, 60, 70]:
                for g, val in z["events"][f"count_ge_{t}"]["medians"].items():
                    self.assertLessEqual(
                        z["events"][f"opening_run_ge_{t}"]["medians"][g], val
                    )
                    self.assertTrue(0 <= val <= 160)

    def test_permuted_innervation(self):
        d = self.d["innervation"]
        self.assertEqual(d["source_sizes"]["all_four"], 8)
        for k in ["nerve_mN", "mean_row_ratio_pct"]:
            x = d["fully_innervated_pct"]["comparisons"][k]
            self.assertEqual(x["positive_assignments"], 720)
            self.assertEqual(x["fully_mismatched"]["positive"], 88)
            self.assertEqual(x["fully_mismatched"]["assignments"], 88)
        self.assertNotEqual(
            d["fully_innervated_pct"]["comparisons"]["direct_mN"][
                "positive_assignments"
            ],
            720,
        )
        self.assertEqual(
            d["raw_last_pair"]["first_over_second"]["positive_assignments"], 720
        )
        self.assertEqual(
            d["raw_last_pair"]["first_relative_to_before"]["positive_assignments"], 0
        )

    def test_manifest_download_guard(self):
        self.assertEqual(len(CATALOG), 48)
        with tempfile.TemporaryDirectory() as td:
            bad = Path(td) / CATALOG["forces"]["name"]
            bad.write_bytes(b"wrong bytes")
            with self.assertRaises(ValueError):
                source(td, "forces", download=True, catalog=CATALOG)
            self.assertEqual(bad.read_bytes(), b"wrong bytes")
            with self.assertRaises(FileNotFoundError):
                source(td, "rat", catalog=CATALOG)

    def test_pair_counts_are_cross_products(self):
        for r in self.d["wave"]["long"].values():
            for z in r["channels"].values():
                p = z["hold_g_and_low_ms_relative_and_fixed"]
                for k, n in [("rel_10", 1), ("fixed_10", 2)]:
                    got = z["first_vs_last_pairs"][k]
                    combos = list(itertools.product(p["first10"], p["last10"]))
                    self.assertEqual(
                        got["higher_and_later"],
                        sum(b[0] > a[0] and b[n] > a[n] for a, b in combos),
                    )
                    self.assertEqual(got["fall_unknown"], 0)
                self.assertEqual(
                    sum(d["settings"] for d in z["paired_robustness"].values()), 216
                )
        a = self.d["wave"]["long"]["46"]["channels"]["1"]
        self.assertEqual(a["first_vs_last_pairs"]["rel_10"]["higher_and_later"], 90)
        self.assertEqual(a["first_vs_last_pairs"]["rel_50"]["higher_and_later"], 87)
        self.assertEqual(
            min(v["higher_and_later"][0] for v in a["paired_robustness"].values()), 92
        )
        self.assertEqual(
            max(v["higher_and_later"][1] for v in a["paired_robustness"].values()), 100
        )
        z = pairs.compare([1, 1, 2, 3], [1, 2, 1, np.nan])
        self.assertEqual(
            (z["fall_tied"], z["fall_earlier"], z["fall_unknown"]), (1, 1, 2)
        )
        with self.assertRaises(ValueError):
            pairs.compare([1, 2, 3], [1, 2, 3])

    def test_wave_block_alignment(self):
        q = self.d["wave"]["long"]
        b = q["46"]["channels"]["1"]["block_choice"]
        v = b["rel_10_blocks_vs_last10"]
        self.assertEqual((v[0], v[3], v[-1]), (90, 12, 15))
        self.assertEqual(b["rel_10_variable_width"]["90"]["higher_and_later"], 5223)
        for f in q.values():
            for k, z in f["channels"].items():
                b = z["block_choice"]
                self.assertEqual(len(b["rel_10_blocks_vs_last10"]), 17)
                self.assertEqual(
                    b["rel_10_blocks_vs_last10"][0],
                    z["first_vs_last_pairs"]["rel_10"]["higher_and_later"],
                )
                self.assertEqual(
                    sum(b["unknown_per_block"]),
                    10 * z["windows"]["low_ms"]["misses_all"],
                )
                if k == "1":
                    self.assertEqual(sum(b["unknown_per_block"]), 0)

    def test_available_next_interval(self):
        q = self.d["wave"]["long"]
        v = q["46"]["channels"]["1"]["before_next"]
        self.assertEqual(v["both"], 179)
        self.assertEqual(v["min_gap_after_confirmation_ms"], 114)
        self.assertEqual(q["47"]["channels"]["2"]["before_next"]["both"], 178)
        ph = q["46"]["phase_check"]
        self.assertEqual(ph["lag"], 135)
        self.assertEqual(ph["full_match"]["higher_and_later_10"], 32)
        self.assertEqual(ph["cycles_31_40"]["higher_and_later_10"], 2)
        self.assertEqual(ph["cycles_31_40"]["higher_and_later_50"], 10)
        self.assertEqual(len(ph["late_only_ch4_trigger_delta_ch1_ch2_g"]), 4)
        for x, y in ph["late_only_ch4_trigger_delta_ch1_ch2_g"]:
            self.assertTrue(-0.16 < x < -0.08 and y > 20)
        a = ph["later_control_and_sensitivity"]
        self.assertEqual(a["n_later_times"], 46)
        self.assertEqual(a["ch1_all_negative_of_21"], 21)
        ratios = ph["illustrative_constant_mixing"]
        self.assertEqual(
            [v["higher_and_later_10"] for v in ratios], [90, 83, 83, 62, 50, 77]
        )
        self.assertEqual(ratios[-1]["rel_10_ms_blocks_1_4_18"], [297, 236, 330])

    def test_hand_direction_sensitivity(self):
        rows = self.d["ehime"]["direction_sensitivity"]
        self.assertEqual(len(rows), 64)
        self.assertEqual(
            [(r["points_per_reading"], r["kg_per_reading"]) for r in rows],
            list(
                itertools.product(
                    [0, 1, 2, 3, 4, 5, 7, 8], [0, 0.1, 0.2, 0.5, 0.7, 0.9, 1, 1.2]
                )
            ),
        )
        self.assertEqual(rows[11]["both"], 3)
        for x, y in itertools.product(rows, repeat=2):
            if (
                x["kg_per_reading"] <= y["kg_per_reading"]
                and x["points_per_reading"] <= y["points_per_reading"]
            ):
                self.assertGreaterEqual(x["both"], y["both"])
                self.assertLessEqual(x["both"], x["both_upper"])

    def test_both_force_scales(self):
        data = self.d["route"]
        self.assertEqual(data["workbook_nonempty_numeric_cells_compared"], 243)
        self.assertLess(data["max_percentage_discrepancy_prism"], 0.0000051)
        at = data["by_setting"]["20Hz"]
        self.assertAlmostEqual(at["isolated_ratio_means"], 9.294, delta=0.003)
        self.assertEqual(at["isolated"]["trained_strictly_higher"], 77)
        self.assertLess(at["combined"]["difference"], -12)
        self.assertGreater(at["combined"]["welch95_descriptive"][1], 0)
        self.assertEqual(data["by_setting"]["80Hz"]["combined"]["trained"]["n"], 5)
        self.assertEqual(
            data["isolated_median_across_four"]["trained_strictly_higher"], 77
        )
        self.assertLess(
            data["isolated_median_across_four"]["untrained"]["max"],
            data["isolated_median_across_four"]["trained"]["min"],
        )

    def test_ratio_definitions(self):
        r = self.d["route"]["at_20Hz"]["trained"]["ratios"]
        self.assertAlmostEqual(
            r["mean_individual_O_over_E_pct"]["mean"], 17.88117, places=4
        )
        self.assertAlmostEqual(
            r["mean_individual_O_over_E_minus_O_pct"]["mean"], 22.72418, places=4
        )
        self.assertAlmostEqual(
            r["mean_O_over_mean_E_minus_mean_O_pct"], 20.846, delta=0.001
        )
        self.assertAlmostEqual(r["mean_O_over_mean_E_pct"], 17.2501, places=3)

    def test_force_channel_dependency(self):
        ch = self.d["wave"]["force_channel_sensitivity"]
        self.assertAlmostEqual(ch["full_difference_T_g"], -12.760909, places=5)
        self.assertAlmostEqual(ch["omit_three_difference_T_g"], 0.27875, places=5)
        self.assertGreater(ch["omit_three_difference_O_g"], 6)
        self.assertEqual(set(ch["readings_by_untrained_row"]), {"32", "33", "34"})
        self.assertTrue(
            all(
                abs(x["later_minus_table_g"]) < 0.3
                for x in ch["readings_by_untrained_row"].values()
            )
        )

    def test_possible_missing_sides(self):
        z = self.d["route"]
        self.assertEqual(
            z["at_20Hz"]["trained"]["possible_lower_if_missing_assigned_either_way"],
            [5, 7],
        )
        self.assertEqual(
            z["at_20Hz"]["untrained"]["possible_lower_if_missing_assigned_either_way"],
            [3, 6],
        )
        d = [
            100 * ((5 + a) / 7 - (3 + b) / 11)
            for a, b in itertools.product(range(3), range(4))
        ]
        np.testing.assert_allclose(
            [min(d), max(d)], z["possible_side_deficit_fraction_difference_pp"]
        )

    def test_waveform_selection(self):
        w = self.d["wave"]
        self.assertEqual(w["recordings_screened"], 19)
        self.assertEqual(len(w["long"]), 5)
        self.assertEqual(sum(len(r["channels"]) for r in w["long"].values()), 8)
        self.assertEqual(w["long"]["47"]["region"], "EDL context")
        self.assertEqual(w["pattern_check"]["short_records"], 40)
        self.assertEqual(w["pattern_check"]["range_trained_higher_pairs"], [75, 76])
        self.assertEqual(sum(map(len, wave.CANDIDATES.values())), 40)
        self.assertNotIn(4, wave.CANDIDATES[24])

    def test_all_waveform_endpoints(self):
        optical = []
        for f in self.d["wave"]["long"].values():
            optical.append(f["channels"]["1"])
            for x in f["channels"].values():
                self.assertEqual(x["total"], 180)
                self.assertEqual(x["largest_peak_cycle"], 1)
                self.assertEqual(len(x["by_10_median_g"]), 18)
                self.assertEqual(
                    x["by_10_median_g"][0], x["windows"]["peak"]["first10"]
                )
                self.assertEqual(
                    x["by_10_median_g"][-1], x["windows"]["peak"]["last10"]
                )
                for series in x["hold_g_and_low_ms_relative_and_fixed"].values():
                    self.assertEqual(len(series), 10)
                    self.assertTrue(
                        all(g > 0 and t >= 0 and f >= 0 for g, t, f in series)
                    )
                np.testing.assert_array_less(x["by_10_hold_g"], x["by_10_median_g"])
        self.assertEqual(
            sum(x["last_over_first_median_pct"]["10"] < 100 for x in optical), 3
        )
        self.assertTrue(
            all(x["last_over_first_median_pct"]["1"] < 100 for x in optical)
        )

    def test_joint_threshold_does_not_assume_success(self):
        v = self.d["wave"]["long"]["46"]["channels"]["1"][
            "hold_g_and_low_ms_relative_and_fixed"
        ]
        for key, n in (("first10", 9), ("last10", 0)):
            self.assertEqual(sum(h >= 1 and t <= 300 for h, t, _ in v[key]), n)
            self.assertEqual(sum(h >= 1 and t <= 500 for h, t, _ in v[key]), 10)

    def test_wan_trajectory(self):
        w = self.d["wan"]["panels"]
        self.assertEqual(w["B"]["grip_g"]["comparator"]["n_columns"], 7)
        self.assertEqual(
            w["B"]["above_first_day_on_two_visits_by_column"]["105_115"]["both"], 1
        )
        t = w["C"]["grip_g"]
        self.assertLess(t["treated"]["days"]["125"]["change"], -14)
        self.assertGreater(t["difference_of_changes_from_first_day"]["125"], 26)
        self.assertEqual(
            t["relabelling"]["115_lower_then_125_135_above_105"],
            {"minimum": 0, "column_order": 5, "maximum": 13},
        )
        self.assertEqual(t["treated"]["days"]["135"]["terminal_run_underway"], 17)

    def test_rat_estimates(self):
        v = self.d["rat"]
        self.assertEqual(v["weeks"][-2:], [4, 8])
        self.assertTrue(60 < v["read_off"]["grip"]["week8_pct_control"] < 63)
        self.assertTrue(86 < v["read_off"]["distance"]["week8_pct_control"] < 89)
        for name, expected in [
            ("tests", [5, 4, 4, 3]),
            ("common_axis_sensitivity", [5, 5, 4, 3]),
        ]:
            a = [
                b[name][0]["joint_lower_by_common_membership_0_through_7"]
                for b in v["by_marker_and_cap_px"].values()
            ]
            self.assertEqual([x[-1] for x in a], expected)
            self.assertTrue(all(x[0] == 0 for x in a))

    def test_human_panels(self):
        z = self.d["smith"]
        self.assertEqual(z["height_check"]["n_labels"], 60)
        self.assertEqual(z["by_panel"]["HHD_sum_lb"]["higher"], 5)
        a = z["A_B_C_matching_plot_order"]
        self.assertEqual(a["all_three_higher"], 3)
        self.assertEqual(
            a["sensitivity_strictly_above_pct"]["10"]["and_alsfrs_r_up"], 0
        )
        self.assertLess(a["hhd_mean_pct_without_two_largest_gains"], 0)
        c = self.d["iceland"]["by_pixel_perturbation"]["4"]
        self.assertEqual(c["higher_R"], [3, 4])
        self.assertEqual(c["higher_L"], [4, 4])

    def test_human_derived_systems(self):
        curves = self.d["osaki"]["force_5K"]
        a, b = curves["ALS_rapamycin"], curves["ALS_rapamycin_bosutinib"]
        self.assertGreater(b["day14_uN"], a["day14_uN"])
        self.assertGreater(a["day14_minus_day7_uN"], b["day14_minus_day7_uN"])
        self.assertTrue(all(z["gap_increase_uN"] > 0 for z in [a, b]))
        panels = self.d["fibers"]["results"]
        for key, threshold in [
            ("5b_iv_estimated_peak_stress_kPa", 0.622),
            ("5d_iii_NMJ_number", 1.448),
        ]:
            m = panels[key]["approximate_means"]
            self.assertAlmostEqual(
                m["G298S_N_high"] / m["corrected"], threshold, delta=0.002
            )


class IndependentCases(unittest.TestCase):
    def test_distinct_denominators(self):
        d = load()["jensen"]
        self.assertEqual(
            d["paths"], {"chair": 4, "knee": 5, "leg_power": 5, "activation": 5}
        )
        self.assertEqual(d["reported"]["knee_Nm"]["means"], [59.6, 54.6, 46.9])
        self.assertEqual(d["reported"]["leg_power_W"]["means"], [93, 101.9, 62.3])
        scenarios = d["endpoint_error_pt"]
        for label, v in scenarios.items():
            self.assertEqual(v["knee"]["down_then_up"], [0, int(float(label) >= 1)])
            self.assertEqual(v["chair"]["down_then_up"], [2, 2])
            self.assertEqual(v["chair"]["down_then_above_initial_if_compound"], [1, 1])
            self.assertEqual(v["activation"]["down_then_up"], [2, 2])
            self.assertEqual(v["leg_power"]["during_down"], [5, 5])
            self.assertEqual(
                v["among_five"]["chair_down_then_up_and_knee_down"], [1, 2]
            )
            self.assertEqual(v["among_five"]["chair_during_up_and_knee_down"], [2, 3])
            self.assertEqual(v["among_five"]["activation_up_and_knee_down"], [1, 2])

    def test_initial_level_and_ambiguous_endpoints(self):
        from strength.jensen import directions, overlap

        paths = [(-50, 75), (-20, 25), (-20, 26), (0, 3)]
        exact = directions(paths, 0, 1)
        self.assertEqual(exact["down_then_up"], [3, 3])
        self.assertEqual(exact["down_then_above_initial_if_compound"], [1, 1])
        wide = directions(paths, 1, 1)
        self.assertEqual(wide["down_then_up"], [3, 4])
        self.assertEqual(wide["down_then_above_initial_if_compound"], [0, 3])
        self.assertEqual(overlap([2, 2], [4, 5]), [1, 2])
        with self.assertRaises(ValueError):
            overlap([2, 2], [4, 6])
        with self.assertRaises(ValueError):
            directions(paths, -1, 1)

    def test_ogura_reported(self):
        d = load()["ogura"]
        for key in ("checks", "all_item_scores_agree", "all_eight_totals_agree"):
            self.assertEqual(d[key], 81)
        r = d["results"]
        self.assertEqual(r["totals_rose"], 4)
        self.assertEqual(r["hands_with_any_loss"], 2)
        self.assertEqual(r["item_numbers_with_loss_on_both_sides_in_same_panel"], [3])
        q = r["all_item_hands"]
        self.assertEqual([q[k] for k in ("up", "down", "same")], [27, 3, 10])
        self.assertEqual(
            [
                q[k]
                for k in (
                    "from_residual_to_numbered",
                    "from_numbered_to_residual",
                    "residual_both",
                )
            ],
            [2, 1, 3],
        )

    def test_worse_right_better_left(self):
        import numpy as np

        from strength.ogura import read, summary

        rows = np.zeros((10, 11, 35, 41))
        rows[:, 0] = 60
        rows[:, 3] = 120
        right = read(rows, 0, 35, 55)
        left = read(rows, 1, 35, 55)
        self.assertEqual(right[0].tolist(), [10, 7])
        self.assertEqual(left[0].tolist(), [7, 10])
        self.assertEqual(summary(np.array([[right, left]]))["totals_rose"], 1)
        rows[0, 1] = 100
        with self.assertRaises(ValueError):
            read(rows, 1, 35, 55)

    def test_hash_rejected_before_parsing(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "test.zip"
            f.write_bytes(b"invalid archive")
            with self.assertRaisesRegex(ValueError, "hash or size"):
                calibration.analyze(f)

    def test_first_half_does_not_use_the_last_half(self):
        # In the first half, the only correct alternative baseline is column 1.
        raw = np.full((20, 120), 2.0)
        raw[:, 1] = np.arange(20) + 10
        raw[:, -1] = 500
        h = {"YR0": "-1", "YZ0": "-2"}
        target = raw[:, -1] - raw[:, 1]
        self.assertEqual(calibration.agreement(raw, np.ones(20), h, target), (0, 10))
        target[-5:] += 1
        self.assertEqual(calibration.agreement(raw, np.ones(20), h, target), (0, 5))

    def test_published_zip(self):
        summary = load()["calibration"]["summary"]
        a = summary["all_folders"]
        self.assertEqual(a["cells"], 200)
        self.assertEqual(a["cached_mN_matched_cells"], 160)
        self.assertEqual(a["header_peak_mV_matched_cells"], 60)
        self.assertEqual(a["all_cells_header_and_mN_match_folders"], 3)
        self.assertEqual(a["all_cells_exploratory_and_mN_match_folders"], 7)
        strict = summary["date_side_and_age_labels_agree"]
        self.assertEqual(strict["folders"], 5)
        self.assertEqual(strict["cached_mN_matched_cells"], 100)
        self.assertEqual(strict["all_cells_header_and_mN_match_folders"], 0)
        self.assertEqual(strict["all_cells_exploratory_and_mN_match_folders"], 4)

    def test_two_higher_needs_consecutive_joint_rounds(self):
        from strength.chen_mouse import two_higher

        z = np.array(
            [[20, 30], [10, 10], [20, 9], [11, 12], [10, 30], [12, 11], [11, 11]]
        )
        self.assertEqual(two_higher(z, 1, 0), (3, 1))
        self.assertEqual(two_higher(z, 1, 1), (0, 0))
        self.assertEqual(two_higher(z, 1, np.array([0, 1])), (1, 0))
        self.assertEqual(two_higher(z[:2], 1, 0), (0, 0))

    def test_sign_test_across_corners(self):
        for a, b, e in itertools.product(
            (55, 80, 87, 99, 100, 110), (1, 75, 82, 87, 99, 110), (0, 1, 3, 5)
        ):
            accept = all(
                0 < y < x < 100
                for x, y in itertools.product((a - e, a + e), (b - e, b + e))
            )
            self.assertEqual(rest.ratio_only(a, b, e), accept)
        with self.assertRaises(ValueError):
            rest.ratio_only(6, 3, -1)

    def test_repeat_keeps_distinct_roles_and_denominators(self):
        a = np.arange(1, 179, dtype=float)
        expected = [np.mean(a[:7])] + [np.mean(a[j : j + 9]) for j in range(8, 178, 10)]
        a[repeat.ANCHORS] = 1e6
        self.assertEqual(list(repeat.blocks(a)), expected)
        self.assertEqual((len(repeat.REGULAR), len(repeat.ANCHORS)), (160, 18))
        # Two outputs can shrink together while their ratio increases.
        volts = np.zeros((178, 1000), float)
        volts[:, 200:600] = 6
        volts[repeat.ANCHORS, 200:600] = np.linspace(10, 5, 18)[:, None]
        volts[repeat.REGULAR[-9:], 200:600] = 4
        obj = {"values": volts, "step": 0.001}
        profiles, counts = repeat.ratio_profiles([obj] * 4)
        self.assertAlmostEqual(profiles["fixed"][-1], 40)
        self.assertAlmostEqual(profiles["dynamic"][-1], 80)
        self.assertAlmostEqual(profiles["own_opening"][-1], 200 / 3)
        self.assertEqual(counts["opening_run_ge_50"], 151)
        self.assertEqual(counts["count_ge_50"], 151)
        obj["values"] = volts * 5 - 123
        p, c = repeat.ratio_profiles([obj] * 4)
        for k in p:
            np.testing.assert_allclose(p[k], profiles[k])
        self.assertEqual(counts, c)

    def test_walk_selection(self):
        d = load()["chen"]
        e = d["first_to_last"]
        self.assertEqual(e["knee_grade_without_walk"]["any_up"], 3)
        self.assertEqual(e["knee_grade_with_walk"]["any_up"], 0)
        self.assertEqual(e["knee_grade_all"]["opposite"], 2)
        self.assertEqual(
            [e["walk_faster"], e["walk_faster_and_both_knee_grades_down"]], [1, 1]
        )
        self.assertTrue(e["same_people_speed_and_time"])
        self.assertEqual([e["chair_score_up"], e["chair_score_initial_max"]], [0, 2])
        w = d["same_interval_drop_then_two_higher_visits"]
        self.assertEqual(w["knee_only"]["speed"]["people"], 0)
        z = w["any_of_five"]
        self.assertEqual(
            z["speed"],
            {"people": 1, "qualifying_intervals": 1, "intervals_examined": 18},
        )
        for k in ("time", "speed_over_0.02_m_s"):
            self.assertEqual(z[k]["people"], 1)
        for k in (
            "speed_adjacent",
            "speed_from_initial",
            "speed_over_0.05_m_s",
            "chair_score",
        ):
            self.assertEqual(z[k]["people"], 0)

    def test_same_limb_and_two_later_visits(self):
        from strength.chen import common_drop, grade

        self.assertLess(grade("4+"), grade("5-"))
        self.assertLess(grade("5-"), grade("5"))
        rates = {1: [12, 7, 12, 12, 12, 12]}

        def people(*limbs):
            return common_drop(rates, {1: limbs})["people"]

        self.assertEqual(people([3, 2, 3, 3, 3, 3]), 1)
        self.assertEqual(people([3, 2, 3, 2, 3, 3], [3, 2, 2, 3, 3, 3]), 0)
        self.assertEqual(people([2, 2, 3, 3, 3, 3]), 0)

    def test_cross_cohort_contrast(self):
        # With parallel decreases in the group means, the contrast is zero.
        x = {
            "vehicle_p520": [10, 12, 14],
            "vehicle_end": [7, 9, 11],
            "treated_p520": [12, 14, 16],
            "treated_end": [9, 11, 13],
        }
        a = soleus.stage_contrast(x)
        self.assertEqual(a["difference_of_group_contrasts_mN"], 0)
        self.assertEqual(a["drop_one_measurement_mN"], [-1, 1])
        x["treated_end"] = [14, 16, 18]
        b = soleus.stage_contrast(x)
        self.assertEqual(b["difference_of_group_contrasts_mN"], 5)
        self.assertEqual(b["drop_one_measurement_mN"], [4, 6])
        self.assertAlmostEqual(b["independent_groups_welch_df"], 8)
        self.assertAlmostEqual(
            b["independent_groups_welch_95_interval_mN"][0],
            5 - 2.306004135 * (16 / 3) ** 0.5,
            places=5,
        )

    def test_numeric_match_does_not_depend_on_column_order(self):
        a = {
            1: {"nerve": [0] * 8 + [6], "direct": [0] * 8 + [9]},
            2: {"nerve": [0] * 8 + [3], "direct": [0] * 8 + [10]},
        }
        c = {"nerve": {"vehicle_end": [3, 6]}, "direct": {"vehicle_end": [9]}}
        q = soleus.compare_values(a, c, "vehicle")
        self.assertEqual(q["both_match_end_columns"]["nerve_mN"], 6)
        self.assertEqual(q["all_labelled_5B_files"]["nerve_mN"], 4.5)
        c["nerve"]["vehicle_end"] = [6, 7]
        with self.assertRaises(ValueError):
            soleus.compare_values(a, c, "vehicle")

    def test_soleus_contrasts_and_coverage(self):
        result = load()["soleus"]
        for k, f in (("nerve", 30.541511), ("direct", 33.639852)):
            a = result["5C_5D_by_route"][k]
            self.assertAlmostEqual(a["difference_of_group_contrasts_mN"], f)
            self.assertLess(a["independent_groups_welch_95_interval_mN"][0], 0)
            self.assertGreater(a["drop_one_measurement_mN"][0], 0)
        self.assertEqual(result["5B_direct_values_matching_first_11_rows"], 154)
        x = result["end_values_against_analysis_files"]
        self.assertEqual(x["vehicle"]["both_match_end_columns"]["n"], 7)
        self.assertEqual(x["vehicle"]["all_labelled_5B_files"]["n"], 8)

    def test_opposite_orders_do_not_imply_independent_pairs(self):
        # One treated animal generates all three crossed comparisons.
        a = [(9, 1), (4, 4)]
        b = [(3, 2), (3, 3), (3, 3)]
        u = force_order.count_reversals(a, b, 0)
        v = force_order.count_reversals(b, a, 0)
        self.assertEqual(u["treated_lower_direct_higher_nerve"], 3)
        self.assertEqual(u["vehicle_lower_direct_higher_nerve"], 0)
        self.assertEqual(v["vehicle_lower_direct_higher_nerve"], 3)
        matches = u["non_reuse_treated_lower_direct_higher_nerve"]
        self.assertEqual(matches, v["non_reuse_vehicle_lower_direct_higher_nerve"])
        self.assertEqual(
            (matches["min"], matches["max"], matches["matches"]), (1, 1, 6)
        )
        with self.assertRaises(ValueError):
            force_order.disjoint([[True], [False, False]])

    def test_strict_order_margins_use_both_ends(self):
        a = [(4, 1)]
        b = [(1, 4), (2, 5), (1, 3), (1, 1), (4, 7)]
        for r, want in [(0, 3), (1, 1), (1.5, 0)]:
            out = force_order.count_reversals(a, b, r)
            self.assertEqual(out["treated_lower_direct_higher_nerve"], want)
        with self.assertRaises(ValueError):
            force_order.count_reversals(a, b, -1)

    def test_order_restrictions_and_bookkeeping(self):
        a = load()["soleus_check"]["force_sensitivity"]["force_order"]
        for key, expected in [
            ("first_11", (13, 19, 0, 30, 5)),
            ("all_11_match", (7, 9, 0, 11, 3)),
            ("all_18", (7, 11, 1, 38, 3)),
            ("edl_individual_books", (10, 18, 0, 31, 4)),
            ("sol_s6_individual_books", (2, 19, 1, 23, 1)),
        ]:
            m = a[key]["by_mean_allowance_mN"]["0"]
            self.assertEqual(
                (
                    m["treated_lower_direct_higher_nerve"],
                    m["treated_lower_direct"],
                    m["vehicle_lower_direct_higher_nerve"],
                    m["vehicle_lower_direct"],
                    m["non_reuse_treated_lower_direct_higher_nerve"]["max"],
                ),
                expected,
            )
        x = a["first_11"]["by_mean_allowance_mN"]
        self.assertEqual(
            [x[str(k)]["treated_lower_direct_higher_nerve"] for k in (0, 1, 2, 5, 10)],
            [13, 13, 10, 7, 4],
        )
        y = x["0"]["non_reuse_treated_lower_direct_higher_nerve"]
        self.assertEqual((y["matches"], y["matches_with_none"]), (5040, 376))
        both = a["same_label_gap_edl_minus_sol"]
        z = both["also_age_label_inside_515_535"]
        self.assertEqual((z["treated"]["n"], z["vehicle"]["n"]), (1, 0))
        self.assertIsNone(z["vehicle"]["mean_mN"])
        final = both["also_s6_both_rows_found_in_80Hz_columns"]
        self.assertTrue(all(x["mean_mN"] is None for x in final.values()))

    def test_file_match_sensitivity(self):
        result = load()["soleus_check"]
        sensitivity = result["force_sensitivity"]
        self.assertEqual(sensitivity["4C_all_eleven_match_soleus_direct"], 2)
        self.assertEqual(sensitivity["also_in_4B"], 1)
        self.assertEqual(
            sensitivity["edl_first_11_both_routes_rows_by_book"],
            {"0": 3, "10": 2, "11": 9},
        )
        self.assertEqual(result["5_and_S6_same_label"], 0)
        for k, r in sensitivity.items():
            if k.startswith("4BC_"):
                self.assertLess(r["treated_minus_vehicle"]["gap_mN"], -35)

    def test_bounded_archive_reads(self):
        seen = []

        def mistake(start, n):
            seen.append(n)
            return b"wrong"

        with self.assertRaises(ValueError):
            innervation_source.workbook(mistake)
        self.assertEqual(seen, [43652])
        self.assertEqual(
            sum(r[1] for r in innervation_source.RANGES),
            CATALOG["mt6"]["transfer_bytes"],
        )

    def test_no_timestamp_or_offset_dependence_of_peak(self):
        a = np.array([[1.0, 1.0, 1.0, 3.0, 9.0, 9.0, 6.0, 4.0]])
        self.assertEqual(rest.amplitude(a, 2, 1, 2)[0], 8)
        self.assertEqual(rest.amplitude(a + 77, 2, 1, 3)[0], 5)
        peak = rest.amplitude(a, 2, 1)[0]
        q = rest.amplitude(2 * a, 2, 1)[0]
        self.assertAlmostEqual(q / peak, 2)
        with self.assertRaises(ValueError):
            rest.sweeps(b"garbage")

    def test_group_rematching_and_rank_ties(self):
        x = [1, 2, 3, 4, 5]
        y = innervation.compare(x, x, 2)
        self.assertEqual(y["rho"], 1)
        self.assertEqual(y["assignments_including_observed"], 12)
        self.assertEqual(y["fully_mismatched"]["assignments"], 2)
        self.assertEqual(y["fully_mismatched"]["at_least_observed"], 0)
        with self.assertRaises(ValueError):
            innervation.rank([4, 4, 5])

    def test_overlap_extremes_by_complete_tables(self):
        n = 6
        poss = list(itertools.combinations_with_replacement(range(n + 1), 2))
        for (a, b), (c, e) in itertools.product(poss, repeat=2):
            result = morioka.overlap(
                {"up_min": a, "up_max": b}, {"up_min": c, "up_max": e}, n
            )
            tables = [
                (i, j, k)
                for i, j, k in itertools.product(range(n + 1), repeat=3)
                if i + j + k <= n and a <= i + j <= b and c <= i + k <= e
            ]
            for k, v in enumerate(["both_up", "distance_only_up", "speed_only_up"]):
                self.assertEqual(
                    result[v], [f(z[k] for z in tables) for f in (min, max)]
                )

    def test_gain_bounds_with_ties(self):
        for n in range(1, 5):
            val = list(itertools.combinations_with_replacement(range(3), n))
            for a, b in itertools.product(val, repeat=2):
                counts = [
                    sum(y > x for x, y in zip(a, t, strict=True))
                    for t in itertools.permutations(b)
                ]
                self.assertEqual(tremblay.gain_bounds(a, b), [min(counts), max(counts)])

    def test_held_person_refits_by_explicit_duplicated_training_rows(self):
        # Unequal hand counts, a constant column, a single-person indicator
        # and duplicates. Fit by augmented least squares, not moment matrices.
        X = np.array(
            [
                [0, 1, 2, 1],
                [0, 2, 2, 1],
                [0, 0, 1, 1],
                [0, 2, 5, 0],
                [0, 1, 6, 1],
                [0, 3, 9, 1],
            ],
            float,
        )
        y = np.array([1, 0.7, 0.9, 0.0, 1.0, 0.8])
        ids = np.array([0, 0, 1, 2, 3, 3])
        f = np.array([[1, 1, 1, 1], [2, 0, 1, 1], [2, 1, 1, 0], [0, 1, 1, 0]])
        actual = hayden.errors(X, y, ids, frequency=f)
        for i, freq in enumerate(f):
            for j in range(4):
                train = np.repeat(np.arange(len(y)), freq[ids] * (ids != j))
                test = ids == j
                m = X[train].mean(0)
                s = X[train].std(0)
                s[s == 0] = 1
                a = np.vstack(((X[train] - m) / s, np.eye(X.shape[1])))
                b = np.r_[y[train] - y[train].mean(), np.zeros(X.shape[1])]
                v = np.linalg.lstsq(a, b, rcond=None)[0]
                yhat = y[train].mean() + (X[test] - m) / s @ v
                self.assertAlmostEqual(actual[i, j], np.abs(yhat - y[test]).mean(), 10)

    def test_nested_feature_selection_refits_without_target_person(self):
        ids = np.repeat(np.arange(7), 2)
        x = np.arange(14, dtype=float).reshape(-1, 1)
        y = np.cos(x[:, 0])
        choices = {
            "base": None,
            "constant": x[:, 0] * 0 + 2,
            "useful": np.cos(x[:, 0] + 0.2),
        }
        d = hayden.choose_inside(x, y, ids, choices)
        picked = []
        outer = []
        for j in range(7):
            inside = ids != j
            scores = []
            for extra in choices.values():
                z = x if extra is None else np.column_stack((x, extra))
                scores.append(hayden.errors(z[inside], y[inside], ids[inside]).mean())
            key = list(choices)[np.argmin(scores)]
            picked.append(key)
            z = x if choices[key] is None else np.column_stack((x, choices[key]))
            outer.append(hayden.errors(z, y, ids)[0, j])
        self.assertEqual(d["selected"], {k: picked.count(k) for k in choices})
        self.assertAlmostEqual(d["selected_mae"], np.mean(outer), 10)

    def test_interval_with_vanishing_denominator(self):
        self.assertIsNone(walk.bounded(3, 1, 2, 1))
        self.assertEqual(walk.bounded(3, 1, 2, 0), [50, 50])
        self.assertEqual(walk.bounded(3, 1, 2, 0.5), [0, 100])
        self.assertGreater(walk.bounded(3, 1, 2, 0.8)[1], 100)
        with self.assertRaises(ValueError):
            walk.bounded(3, 1, 2, -1)

    def test_edges_and_release(self):
        s = np.zeros(50)
        s[[1, 2, 4, 5, 26, 27, 29, 31]] = 5
        x = wave.edges(s, 10)
        np.testing.assert_equal(x["start"], [1, 26])
        np.testing.assert_equal(x["counts"], [2, 3])
        self.assertIsNone(wave.edges(np.zeros(18), 10))
        self.assertIsNone(wave.edges(np.r_[0, 1, 2, 5], 10))
        self.assertEqual(wave.below(np.array([4, 2, 1, 5, 1, 1]), 2, 1, 4), 8)
        self.assertIsNone(wave.below(np.ones(25), 0.5, 0, 40))
        self.assertEqual(wave.segment(np.array([1, 2, 3, 0, 4, 2]), 4), 2)

    def test_rectangular_idealized_signal(self):
        starts = 1 + np.arange(180) * 20000
        z = np.full(20000 * 180, -0.71)
        for i, t in enumerate(starts):
            z[t + 200 : t + 4000] += 1 + i / 20
        v = wave.one_series(z, {"start": starts, "end": starts + 3000})
        self.assertEqual(v["largest_peak_cycle"], 180)
        self.assertEqual(v["windows"]["half_ms"]["first10"], 50)
        self.assertEqual(v["windows"]["low_ms"]["last10"], 50)
        self.assertAlmostEqual(v["windows"]["hold"]["last10"], 1 + 174.5 / 20)

    def test_extrema_vs_all_permutations(self):
        rng = np.random.default_rng(23272)
        for n, comparisons in [(3, "><>"), (3, ">>>"), (4, "<>"), (4, "<<"), (4, ">>")]:
            perms = np.array(list(itertools.permutations(range(n))))
            for _ in range(16):
                a, *follow = rng.integers(0, 5, (1 + len(comparisons), n))
                options = []
                for s, v in zip(comparisons, follow):
                    options.append(v[perms] > a if s == ">" else v[perms] < a)
                hits = (
                    np.asarray(list(itertools.product(*options)))
                    .all(axis=1)
                    .sum(axis=1)
                )
                fit = wan.bounds(a, list(zip(follow, comparisons)))
                self.assertEqual(
                    (fit["minimum"], fit["maximum"], fit["column_order"]),
                    (hits.min(), hits.max(), hits[0]),
                )

    def test_invalid_data(self):
        for bad in [float("nan"), float("inf"), -1]:
            with self.assertRaises(ValueError):
                rat.lower_sum(7, 1, 3, bad)
        self.assertEqual(rat.paired(7, 7, iter([2, 2])), 3)
        for arg in [
            ([1, 2], [([2], "<")]),
            ([1], [([1], "?")]),
            ([1], [([np.nan], ">")]),
        ]:
            with self.assertRaises(ValueError):
                wan.bounds(*arg)
        with self.assertRaises(ValueError):
            valor.overlap(102, 8)

    def test_lower_sum_inequality_and_true_joint_intersections(self):
        rng = np.random.default_rng(317)
        for n in (3, 5, 7):
            for _ in range(50):
                cases = []
                limits = []
                for delta in (0, 2):
                    b, one, two = rng.uniform(0, 12, (3, n))
                    later = np.vstack([one, two])
                    mu = later.mean(1)
                    sd = later.std(1)
                    for k in range(n + 1):
                        self.assertLessEqual(
                            rat.lower_sum(n, k, mu[0], sd[0]),
                            sum(sorted(one)[:k]) + 1e-9,
                        )
                    cases.append((later > b + delta).all(axis=0))
                    limits.append(rat.failure_cap(n, b.mean(), mu, sd, delta))
                for common in range(n + 1):
                    true = np.logical_and(*cases)[:common].sum()
                    self.assertLessEqual(rat.paired(n, common, limits), true)

    def test_two_constructions_share_valor_margins(self):
        # Two group tables with identical margins. Neither is a patient-level claim.
        frac = np.array([34, 38]) / 72
        h = np.array([50, 6.90])
        a = np.array([26.48, 16.17])
        self.assertAlmostEqual(h @ frac, 27.3, delta=0.05)
        self.assertAlmostEqual(a @ frac, 21, delta=0.05)
        for joint in [np.zeros(2), np.minimum(h, a)]:
            cells = np.stack([joint, h - joint, a - joint, 100 - h - a + joint])
            self.assertTrue((cells >= 0).all())
            np.testing.assert_allclose(cells.sum(0), 100)
            np.testing.assert_allclose(cells[0] + cells[1], h)
            np.testing.assert_allclose(cells[0] + cells[2], a)
        d = valor.analyze()
        e = d["arms"]["early"]["by_margin_allowance_pp"]
        self.assertTrue(e["0.05"]["overlap"][1] > 16.19)
        self.assertEqual(e["0.05"]["overlap"][0], 0)
        self.assertAlmostEqual(
            e["0.05"]["lower_nfl_hhd_gain_outside_alsfrs_stable_or_better"][0], 10.9
        )
        self.assertLess(d["possible_difference_in_overlap_pp"][0], 0)
        self.assertGreater(d["possible_difference_in_overlap_pp"][1], 0)
        tops = [e[k]["overlap"][1] for k in ["0.05", "0.15", "2", "5", "10"]]
        self.assertEqual(tops, sorted(tops))

    def test_lp_always_reproducible_offline(self):
        self.assertEqual(
            serialize(valor.analyze()),
            (REFERENCE / "valor.json").read_text(encoding="utf8"),
        )

    @unittest.skipUnless(
        os.environ.get("STRENGTH_DATA"),
        "Set STRENGTH_DATA for downloaded tables and figures.",
    )
    def test_downloaded_sources(self):
        for key in TASKS[:-1]:
            with self.subTest(key=key):
                actual = compute(key, Path(os.environ["STRENGTH_DATA"]))
                self.assertEqual(
                    serialize(actual),
                    (REFERENCE / f"{key}.json").read_text(encoding="utf8"),
                )

    @unittest.skipUnless(
        os.environ.get("STRENGTH_LABCHART"),
        "Optional Windows raw signals, including the workbook.",
    )
    def test_full_traces(self):
        actual = compute("wave", Path(os.environ["STRENGTH_LABCHART"]))
        self.assertEqual(
            serialize(actual), (REFERENCE / "wave.json").read_text(encoding="utf8")
        )


if __name__ == "__main__":
    unittest.main()
