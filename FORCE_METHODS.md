# Methods, scope and source map for research note 04

[日本語の要約](FORCE.md) · [Human outcomes](FORCE_PEOPLE.md) · [Force recordings and models](FORCE_SIGNALS.md) · [Source manifest](strength/sources.json) · [Derived summaries](evidence/strength/)

This is an exploratory secondary analysis of published measurements. The selection is question-driven. It is neither a systematic review nor a clinical trial. Reported ranges may concern measurement choices, unknown matches or compatibility of marginal percentages. None is a patient-specific prognosis. Analysis choices were developed while inspecting these data, including the choice of example A. They need independent replication.

**New analyses of paired observations.** [Extended methods](FORCE_EXTENDED_METHODS.md) describe the SOD1 clinical tables, finger and gait trajectories, mouse group timing, route comparisons, WinWCP signals and the limits of matching morphology to force.

## Quick start

From the repository root, Python 3.12 with the standard library can read the stored summaries and generate the local reader. The reader uses inline JavaScript and embeds the summaries needed for interaction. It can run without Internet access. Source links open external sites only on request.

```sh
python -m strength
python -m strength.view
```

Open `results/strength/index.html`. A [ready-to-save offline copy](readers/ALS-04.html) is checked against the generated document by the test suite. Regenerate the repository copy with `python -m strength.view --output readers/ALS-04.html`. Optionally run `python -m strength.overview` to regenerate [the README graphic](figures/force.svg).

### Recompute

Use a fresh environment. Python 3.12 on 64-bit Windows was used for verification. Check the source terms before downloading. The individual studies are independent, so it is possible to run just one task.

```sh
python -m pip install -r strength/requirements.txt
python -m strength --task ehime --download
python -m strength --task intent --download
python -m strength --download
python -m strength --recompute
python -m unittest test_strength -v
```

The default batch includes 29 analyses using 29 local inputs (327,664,406 bytes). Some share a source and others require several. The VALOR calculation uses manually transcribed aggregate percentages. The WinWCP tasks use portable readers. One workbook is obtained through two checked byte ranges from its publisher archive (208,201 bytes transferred for a 178,080-byte file). The 9,450,756,340-byte source ZIP is not fetched in full. The optional thirtieth task uses the force workbook plus 19 LabChart files, adding 492,054,016 bytes and a Windows-only reader. The complete local cache is 819,718,422 bytes. In the same environment on Windows run the following PowerShell commands.

```powershell
python -m pip install -r strength/requirements-windows.txt
python -m strength --download --waveforms
python -m strength --recompute --waveforms
$env:STRENGTH_DATA = (Resolve-Path results/strength/inputs).Path
$env:STRENGTH_LABCHART = $env:STRENGTH_DATA
python -m unittest test_strength -v
```

Two tests that compare results against the original inputs are skipped when the corresponding variables are unset. All other tests use summaries or artificial counterexamples. The wider repository has separate optional dependencies for earlier notes.

- The [manifest](strength/sources.json) gives locations, identifiers, local names, byte counts and SHA-256 values for all 48 files. Original names in the local cache can differ from publisher names. Use `--data PATH` to point to another folder with the specified filenames. `--download` fills gaps only and runs the selected computations. A mismatched existing input is rejected.
- Use `--task` more than once to select specific analyses, or `--waveforms` alone for the LabChart analysis. Recomputed JSON is written under `results/strength/recomputed` unless `--output PATH` is specified. [The CLI](strength/__main__.py) checks the serialized output against the tracked reference and reports differences. A discrepancy may reflect readers, fonts, image decoding or floating-point arithmetic and merits inspection.
- The original articles, patient-level tables, RMS signals, trained weights and LabChart recordings are not included. The public downloads remain under their respective terms. No trial participant was contacted. Numeric digitization checks preserve some manual choices, so a matching replay is not an independent validation of every choice.

## Source and outcome index

| Task | Primary material | What is recalculated |
| --- | --- | --- |
| [hayden](strength/hayden.py) | [Hayden et al.](https://doi.org/10.1371/journal.pdig.0000744), [S1](https://doi.org/10.1371/journal.pdig.0000744.s012) | Task completion, held-person-out estimation, opposite hand checks |
| [ogura](strength/ogura.py) | [Ogura et al.](https://doi.org/10.15082/jsnt.35.2_118), Fig. 1 | Item scores, residuals and total-score checks |
| [walk](strength/walk.py) | [Iwanaga et al.](https://doi.org/10.32298/kyushupt.2021.0_21), [Jinno et al.](https://nho.hosp.go.jp/files/000100779.pdf#page=440), [second conference series](https://www.jstage.jst.go.jp/article/jsnt/34/6/34_S187/_pdf#page=50) | Denominators, side uncertainty, bounded changes |
| [morioka](strength/morioka.py) | [Morioka et al.](https://doi.org/10.3389/fneur.2026.1823485), Figs. 2 and 3 | Conditional joint bounds without linking panels |
| [jensen](strength/jensen.py) | [Jensen et al.](https://doi.org/10.1155/2017/1436519), Fig. 2, Table 2 | Period changes in chair rises, torque, activation and power |
| [chen](strength/chen.py) | [Chen et al.](https://doi.org/10.1038/s41591-026-04491-7), Tables S79–83, S96–97, S100–101 | Ordinal grades, availability of gait data, exploratory same-limb search |
| [chen_mouse](strength/chen_mouse.py) | [Same study](https://doi.org/10.1038/s41591-026-04491-7), Fig. 1 | Two motor outcomes, the onset definition and loss of animals over time |
| [tremblay](strength/tremblay.py) | [Tremblay et al.](https://doi.org/10.1016/j.isci.2026.115565), [Figs. 2 and 4](https://doi.org/10.17632/tj888d7mt7.1) | Grip, latency, matched force by route, sensitivity to rows |
| [calibration](strength/calibration.py) | [Fig. 4 archive](https://doi.org/10.17632/tj888d7mt7.1) | Agreement of stored voltages, force and recorded peaks |
| [timing](strength/timing.py) | [Same archive](https://doi.org/10.17632/tj888d7mt7.1) | Peak sequences and row alignment |
| [repeat](strength/repeat.py) | [Same archive](https://doi.org/10.17632/tj888d7mt7.1) | Within-file changes of relative output across 160 responses |
| [rest](strength/rest.py) | [Same archive](https://doi.org/10.17632/tj888d7mt7.1) | Paired signal amplitude after fatigue, ratio and reference sensitivity |
| [innervation](strength/innervation.py) | [Fig. 4](https://doi.org/10.17632/tj888d7mt7.1) and [Fig. 6](https://doi.org/10.17632/kzmcprftmr.1) | Force, morphology, within-group reassignments and side checks |
| [soleus](strength/soleus.py) | [Fig. 5](https://doi.org/10.17632/tj888d7mt7.1) | Independent cohorts by stage, force contrasts and missing labels |
| [soleus_check](strength/soleus_check.py) | [Figs. 4 and 5 and statistics](https://doi.org/10.17632/tj888d7mt7.1), [Fig. S6](https://doi.org/10.17632/4csgm6z25y.1) | Cross-file agreement and sensitivity of route contrasts |
| [ehime](strength/ehime.py) | [Ogura et al.](https://doi.org/10.15082/jsnt.34.1_43), pp. 44–46, Fig. 2 | Joint direction of STEF, grip and pinch, increments within and between the marked periods |
| [hu](strength/hu.py) | [Hu et al.](https://doi.org/10.1097/MD.0000000000037401), Figs. 1–2 | Adjacent transitions of grip and correctly placed pegs on matched plotted dates |
| [shiga](strength/shiga.py) | [Yamakawa et al.](https://doi.org/10.1016/j.jocn.2022.11.004), [SUMS laboratory figure](https://shiga-neurology.com/project/) | Box bars and crosses on the two sides |
| [musaro](strength/musaro.py) | [Musarò et al.](https://doi.org/10.1038/s41598-019-39313-z), Fig. 3b | Normalized grip and digitization error sensitivity |
| [switch](strength/switch.py) | [Caligari et al.](https://doi.org/10.1186/s12984-019-0626-5), Tables 1–2 | Switch activations among equal strength grades, aggregate uses |
| [intent](strength/intent.py) | [Nassour et al.](https://doi.org/10.1038/s42256-026-01263-3), [TUM-ICS release](https://doi.org/10.5281/zenodo.20037934) | Peak marks, internal gaps, signal timing and offline rescoring |
| [valor](strength/valor.py) | [Miller et al.](https://doi.org/10.1001/jamaneurol.2025.4946), Table 2 and [eTables 3–4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12723595.1/jamaneurol-e254946-s001.pdf#page=16) | Logical bounds from the reported margins, entered by hand |
| [smith](strength/smith.py) | [Smith et al.](https://doi.org/10.1002/acn3.52264), Fig. 2A–F | Read labels, verify against bars, vary change criteria |
| [iceland](strength/iceland.py) | [Thorarinsson et al.](https://doi.org/10.1007/s00415-025-13579-y), Fig. 1a–d | Ambiguous same-color series and coordinate error |
| [rat](strength/rat.py) | [Huang et al.](https://doi.org/10.1172/JCI59130), Fig. 4E–F | Conditional joint recovery floors from graphical means and SDs |
| [wan](strength/wan.py) | [Wan et al.](https://doi.org/10.1038/s41467-026-74169-8), source workbook, Fig. 4B–C | Absolute and relative changes, strict trajectory counts, permutation limits |
| [route](strength/route.py) | [Bryson et al.](https://doi.org/10.7554/eLife.88250), [UCL release v1](https://doi.org/10.5522/04/24638601.v1) | Worksheet and Prism cross-checks, elicited forces, denominators and opposite side |
| [wave](strength/wave.py) and [pair comparisons](strength/pairs.py) | [Same UCL release](https://doi.org/10.5522/04/24638601.v1), LabChart | Triggers, evoked tension, sustained force, time below cutoffs, channel dependence |
| [osaki](strength/osaki.py) | [Osaki et al.](https://doi.org/10.1126/sciadv.aat5847), Figs. 5K and 6 | Approximate force, contemporaneous control gaps and annotated example traces |
| [fibers](strength/cheesbrough.py) | [Cheesbrough et al.](https://doi.org/10.1088/1758-5090/acf39e), Fig. 5 | Contrasts of morphological and movement-derived endpoints |

Other citations in the Japanese notes provide context. Outcomes attributed only to the original articles are not outputs of these 30 tasks. [Extended methods and attribution](FORCE_EXTENDED_METHODS.md) cover the first 15 rows of the table.

## Human hand measurements

**STEF.** Read the Japanese Results from the PDF text layer, in the order right then left. One post grip value has no repeated side label. Both corresponding starting values are equal. Extract the increment paths from the vector drawing, verify end values against the Results and count agreement with the English abstract. A plotted vertex need not be a separate measurement. Only the two grey lines of the second case provide 12 identifiable vertices aligned to the six black period marks. Use the ordinal positions, retaining the printed axis without assuming equally spaced calendar dates. Sum differences within each mark and across successive marks independently. Do not add sorted arrays by position. For an illustrative per-reading tolerance τ the sign of a difference is guaranteed only when its absolute magnitude exceeds 2τ. Check 8 × 8 combinations in task points and kg. Do not use these settings as estimates of clinical repeatability.

**Pegboard and grip.** Calibrate each time axis over 105 days from the first labelled tick. Search for colored markers around the 14 peg assessment positions, independently for each hand using the correct legend in each plot. Grip is absent at one position. Use the median vertical position within the marker band after dropping isolated color artifacts. Round peg counts to the nearest integer. Red overlaid trend lines partly obscure the markers. Vary color selection and horizontal centering across nine reads. Use only 13 positions that match in time at the resolution of the printed plots. The x coordinates do not prove exact calendar dates. The illustrative tolerance of one peg and 0.30 kg per reading exceeds the scale of a marker radius. It is independent of test-retest reliability. One date has a seated-position warning in the caption. Remove comparisons touching that date without creating an extra transition across the gap. Also remove the comparison spanning an unmatched peg measurement. No individual time series or medication schedule is exported.

**Other hand measurements.** Use the lab figure on a white background, testing four darkness cutoffs for cross centers. Read 11 horizontal grid lines in each panel. Do not assume statistical labels for the inner bar or cross. In the normalized grip plot, identify the two markers per visit and vary the sampling strip, threshold and horizontal offset over 18 readings. The series are assigned by the published plot and overlap initially. Rereads describe image uncertainty, not intersubject dispersion.

**Switch.** Join the published tables by study row in memory. Form unordered pairs within equal grades of residual movement on the 11-level Kendall scale. Calculate absolute differences in clicks per 30 s. The descriptive ordering across use categories gives half weight to ties. Table 2's stated purpose of use does not determine the endpoint in the paper's ROC analysis, and no follow-up assignment or clinical cutoff is inferred.

## Offline EMG audit

Credit to TUM-ICS, copyright 2026 TUM-ICS, [MIT-licensed release v1.0.0](https://github.com/TUM-ICS/EMG-soft-hand-exoskeleton/tree/v1.0.0). The fixed Zenodo version is [20037934](https://doi.org/10.5281/zenodo.20037934). The parent concept identifier is different. We read the public RMS and mark tables and the numbered numeric arrays stored in the model archives. The implementation is a separate NumPy inference path. It neither runs downloaded scripts nor unpickles model objects. The inclusion of trained weights means this verifies inference and counting, not how training or validation was performed.

1. Check all 74 marks across the four blocks. Search all signal indices matching each annotated amplitude and intersect the implied offsets from the mark index. Each block has a unique constant offset and the mapped amplitudes are local maxima. Derive the offsets independently. The fourth need not equal the sum of the preceding public block lengths. Use the published timestamps for the primary analysis. The amplitude-aligned signal timestamps are a sensitivity check, without claiming a clock correction.
2. Use only blocks 3 and 4 to assess the archived models. Move by one sample, using a 40-sample window ending at the observed timestamp. Actual spans are about 1.014–1.235 s between first and last samples. For the adaptive comparison the mean of the last five samples is above the mean of the preceding 35 plus twice their population SD. For the separate onset classifiers the test is a positive logit. No controller is run.
3. Score each mark by the presence of at least one positive window end from 500 ms before to 800 ms after it, inclusive. This common end rule follows the timing path in `error_correction.py`. The stand-alone adaptive evaluation in `1_evaluate_cnn_onset_detection.py` also considers overlapping windows, which can count one additional mark. Delay relative to the center of this asymmetric interval is 150 ms smaller than delay relative to the mark. The latter is used throughout. Compare lead times only among marks detected by both methods.
4. For the archived review procedure find the nearest signal samples to 200 and 500 ms after each initial positive. Exclude the upper index. Skip intervals shorter than ten samples. Classify all six-sample windows within the interval using the error model. A strict majority voting for rest suppresses positive window ends in the range from 300 ms before to 200 ms after the original positive. The published score removes suppressed positive windows from the outside denominator. For a common denominator we also count them as negative. Two separate scenarios allow suppression only by the window's own review or require the last input used in the review to arrive by 500 ms after the suppressed detection. No processing or transmission time is modeled.
5. Internal gaps use strict inequalities between neighboring mark intervals. The 32 gaps exclude the leading and trailing outside regions. The two neighboring marks must both be detected for a pair to pass. Clip runs at gap boundaries, and count new runs separately. For the alternative definitions, only the disqualifying run length inside a gap changes. Marks still require one positive end. Alter both label boundaries independently by one nominal step (1/34.81 s) in either direction or neither. All nine settings retain two gaps with positives after the published review.
6. No random split of overlapping windows for evaluation. No generalization beyond this participant, comparison of independent clinical response rates, or estimate of involuntary device actions is justified. In a separate implementation, CPU PyTorch 2.7.1 reproduced the primary classifier counts and review totals. This second check is not a required dependency.

## Human strength and function

**Compatibility analysis.** Use the factual percentages in the source map, in percent of each stratum. The prose in Methods uses ≥0 for improvement as well as preservation, while the supplement distinguishes improvement above zero from preservation at or above zero. Use the latter distinction. The delayed lower-NfL ALSFRS-R improvement figure is 21.1 in eTable 4 and 21.0 in the main table. We use the supplement for the stratum. Deaths and withdrawals before week 148 enter as nonresponders. Other missing data were handled using multiple imputation in the paper.

In each arm split the mass into two baseline NfL strata, two HHD categories and three ALSFRS-R categories (improved, stable only, neither). Require nonnegative cells, each stratum's original randomized fraction, and agreement with each stated margin. For two marginals A and B the within-stratum overlap lies between max(0, A + B − 100) and min(A, B). A linear program also enforces the overall margins and stable-or-better totals. Vary each percentage by at most 0.05, 0.15, 2, 5 or 10 percentage points. Subtract arm extrema in opposite order for the possible difference. The optimization concerns coherent estimated margins. Separately modeled or imputed estimands need not meet this condition. It does not recover participant histories, identify causal benefit or incorporate sampling uncertainty.

**Displayed bars and trajectories.** Inspect the 60 labels in Smith Fig. 2 against their heights. Ignore the projected ALSFRS-R series. Link only A–C by displayed order. Use a half-unit label allowance for HHD. Show strict thresholds, medians, means of individual percentage changes and ratios of sums separately. The last visit varies by participant. In the Iceland study, fit the solid segments of each candidate legend color in the public raster. Allow ambiguity between grip and elbow curves, check neighboring segments at joins and perturb endpoints. No individual paths are exported.

## Recovery after a documented deficit

### Conditional bounds from the rat study

In [Huang et al. Fig. 4E–F](https://www.jci.org/articles/view/59130/figure/4), read the marked centers and SD caps in the embedded raster. Use seven observations as stated in the caption. No baseline SD is imputed. The single-transgene group is a separate comparison.

For n nonnegative values of mean M and SD s, the sum over any k of them is at least

```text
L(k,M,s) = max(0, k M − s sqrt(k(n − k))).
```

Center the indicator of the k selected observations at k/n. Its norm is sqrt(k(n−k)/n). The centered measurement vector has norm at most s sqrt(n) under either a population or a sample SD convention. Apply Cauchy–Schwarz to their inner product.

Suppose k different members fail to exceed their own baseline by δ at least once. Assign j of those failures to week 4 and the remainder to week 8, choosing only one failed visit for each member. If B is the initial group mean, a necessary condition is

```text
L(j,M4,s4) + L(k−j,M8,s8) ≤ n B + k δ.
```

The right side allows all baseline mass to be in the failing subset. Enumerate k and j. Retain the largest compatible k as a conservative cap on failures, separately for grip and distance. If m members are common to both tasks and all visits, at least max(0, m − cap1 − cap2) meet both conditions at both visits. No individual trajectory is inferred. A conservative lower bound need not be sharp.

Allow axis ticks to vary by one pixel and the read-off positions by one to four pixels. The broad calculation independently favors a higher baseline, smaller late means and larger late SDs. A second calculation shares an axis across visits within each panel. In pixel units increasing the zero coordinate by one increases the left side by at most k and the right by at least n. With nonnegative margins the most permissive shared zero is its largest coordinate and the top tick its smallest. Both calculations allow conservative center and cap deviations.

### Unknown matching in the mouse workbook

Inspect worksheets Figure 4B and Figure 4C separately. The control grip data have seven usable numeric columns versus eight for the rotarod, although the figure caption states eight controls. Use the first listed day as the time origin. Check for identical control rows across panels. Recalculate after dropping exact terminal runs or their later repetitions. These are diagnostics and do not establish how missing values were handled.

Aligned-column counts assume an unchanged animal order. Matching across tasks is an additional assumption. The [permutation calculation](strength/wan.py) concerns a single outcome. Independently permute each later row against the same baseline. All inequalities are strict.

- To minimize the number meeting all criteria, maximize the number who can fail on at least one day. Match each baseline to at most one failing observation from the union of all day-specific slots. A partial matching of failures can be extended to a full permutation on every day. The minimum is obtained by rectangular linear assignment.
- To maximize the count, propose K successes. Process tied baseline groups in increasing order. Every selected prefix must fit the available smaller values on required decline days and every selected suffix must fit the available larger values on required increase days. Admissible sets are nested on each day. The feasible prefix counts form an integer interval. At each step extend it by the group size and intersect with those constraints. Retain the largest feasible K.

The tests include exhaustive small counterexamples. Free reassignment is a sensitivity analysis, not a claim that anyone changed the order.

## Force recordings and concurrent channels

**Attribution.** Barney Bryson, Alexandra Kourgiantaki, Dai Jiang, Andreas Demosthenous and Linda Greensmith, [Isometric muscle tension physiology recording data, v1](https://doi.org/10.5522/04/24638601.v1), UCL, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include selection, aggregation, waveform features, alternative comparisons and new plots. The analysis and interpretations are independent.

1. **Tables.** Use one-based Sheet1 rows 24–34 and 42–48. Row 35 lacks the relevant data. Read M–Q and R–V, with opposite-side measurements in AR–AV where present. Compare 243 numeric entries with the corresponding Prism material. Use the position of a column rather than assuming the physical frequency from a label. The descriptive Welch interval assumes independent rows. Pair counts reuse animals. Identifier prefixes do not establish litter or batch.
2. **Short recordings.** Screen 19 files. The 40 entries in the [selection map](strength/wave.py) share a recorded pattern of five groups. Exclude a record marked as a different muscle, records with a simultaneous second input and ambiguous recording blocks. Verify within-group widths and intervals. Around the third recorded group subtract the preceding 80 ms median from the 99.5th percentile in the first 600 ms on the first force channel. Vary the choice of one record per animal. This checks an independent selection. It does not identify the exact records behind the published summary.
3. **Acquisition changes.** Three untrained files have later measurements on a different channel close to the worksheet values. Keep the original table for the main analysis. Substitution and omission are post hoc sensitivity analyses. Large responses may have caused the switch and equal calibration cannot be assumed.
4. **Long recordings.** Identify 180 repeated input groups. Exclude record 35 of row 44 marked to ignore and associated with another muscle. Retain A (row 46, record 47), B (42, 27), C (44, 34), D (48, 26), E (47, 36). A and E use recording context. Record IDs are one-based. Pair channels 1/3 and where available 2/4 using each input's observed clock. The eight series are not independent animals.
5. **Windows.** Read at the recorded 20 kHz. Subtract the median of the first 4 ms at onset, since the initial cycle has almost no prehistory. Average non-overlapping 2 ms bins. In the first 600 ms find the peak and the maximum of the sliding minima over 100 ms. The latter measures sustained force. Begin the fall search no earlier than both the end of the input and the peak bin. Measure time from the final falling input edge to the start of the first 40 ms interval strictly below the threshold. End observation 940 ms from onset. The main low threshold is 10% of the cycle peak. Also examine half height and a fixed reference from the first ten peaks. This time includes instrument and load effects.
6. **Actual intervals.** In 179 intervals per series compute time remaining after confirming the 40 ms low interval. Test the final 40 ms immediately before each next onset separately with bins aligned backwards. No next onset is known for cycle 180. E channel 2 has one unresolved low crossing. Retain missing times and report unclassified comparisons.
7. **Cross-comparisons.** Compare each early cycle with each late one and preserve ties. Move the earlier block against cycles 171–180. Separately vary the widths at both ends. For 2–11 vs 171–180 vary the baseline (initial 4 or 6 ms, or medians at −80 to −5 ms or −140 to −20 ms), bin width (1, 2, 5 ms), hold duration (60, 100, 160 ms), low threshold (10%, 20%, 50%) and reference (each peak or early median peak). The 216 settings reuse the same data.
8. **Concurrent clocks.** In the three dual recordings use near-recurrences of the relative phase. Choose the largest whole number of relative cycles retaining at least 20 disjoint early and late pairs. Round that number times the longer period divided by the difference in periods to obtain the lag. A has a lag of 135 and mismatch of 9.6 ms, leaving 45 comparisons. This matches neither load nor history. Check simultaneous associations in four blocks of 45. Examine remaining channel 4 events more than 940 ms after the last channel 3 onset.
9. **Possible coupling.** Compare medians from −100 to 0 ms and +200 to +400 ms around those final events. Repeat over 21 window choices. Examine later virtual times spaced according to the recorded channel 4 clock after both event series have stopped. For the two files with four isolated late events consider a hypothetical constant, instantaneous mixing fraction c. Use each signed ratio of channel 1 to channel 2 median changes, their median and zero. Recompute on channel 1 minus c times channel 2. This cannot identify a true mixing mechanism, justify signal correction or isolate a biological effect.

## In vitro figures

For Osaki et al., compare force against the contemporary control at each date. Read the annotated Fig. 6 examples using the visible scale. Printed fractions, plotted excerpts, group means and narrative percentages have different denominators. For Cheesbrough et al., read calibrated bar tops and vary them by two pixels. Keep the printed units. Separate particle image velocimetry-derived stress from direct force. Avoid normalizing a rescue measure by a near-zero control difference.

## Scope of reuse

Consult the respective publishers and data releases for source terms. This software analyzes public measurements offline. It does not control equipment, make medical decisions or determine therapy or exercise settings.
