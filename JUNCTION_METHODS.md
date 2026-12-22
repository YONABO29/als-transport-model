# Methods for ALS research note 03

[Research question and interpretation in Japanese](JUNCTION.md) · [Independent comparisons](RECOVERY.md) · [Versioned inputs, byte counts and SHA-256](junction/sources.json)

This is exploratory secondary analysis of published model data, postmortem tissue data and aggregate clinical counts. Windows, checks and alternative summaries were chosen after inspection. We did not pool studies, estimate patient effects, reanalyse individual clinical records or test a new therapy. All p values are transcribed from the original authors. No new significance tests are attached to regions, frames, marker counts, cells or thresholds.

## Run and verify

Use Python 3.12 from the repository root. No downloads are required to read the [derived tables](evidence/) or print their main estimates.

```sh
python -m junction
python -m junction.view
```

The second offline command generates `results/junction/index.html`. Open that file in a browser. It embeds the selected summaries and makes no network requests. The optional 32-movie check in section 10 has its own manifest and is excluded from the core download.

Recalculate using the pinned public inputs with the commands below. The first command installs analysis dependencies. The second downloads 24 inputs (178,272,162 bytes) and compares fifteen core JSON files with this release. The tests also check the earlier transport work. One older test requires the separate input collection described in the [README](README.md).

```sh
python -m pip install -r junction/requirements.txt
python -m junction --download --check
python -m unittest -v
```

Inputs default to `results/junction/inputs`. Existing files with a mismatched digest are left untouched. To process a subset use e.g. `python -m junction --download --only endplate fus --check`. For local copies use `--data PATH` and set `JUNCTION_DATA` to that directory for the integration test. Use filenames in the manifest. Use `--out PATH` for new output files, keeping the tracked evidence separate. Results use 10 significant digits for reproducibility. Measurement precision is lower. PDF and video readings can be sensitive to library versions. Use the pinned reader versions for exact checks.

## 1. Endplate structure in human co-cultures

[Picchiarelli et al., Nature Neuroscience (2019)](https://doi.org/10.1038/s41593-019-0498-9) · [Author manuscript pp. 37–38](https://pmc-oa-opendata.s3.amazonaws.com/PMC6858880.1/PMC6858880.1.pdf#page=37) · [Supplementary Table 4, pp. 8–9](https://pmc-oa-opendata.s3.amazonaws.com/PMC6858880.1/EMS84086-supplement-Supplementary_Info_2.pdf#page=8) · [Code](junction/endplate.py) · [Results](evidence/endplate.json)

Fig. 6d has one common control and two sets of three co-cultures. Fig. 6e uses an isogenic control. Summing the visible upper labels directly in the left-to-right order gives 44, 9, 4 and 0.5 percent. This is a separate sensitivity check. Its FUS1 label designates a frameshift line and has no connection to the line called FUS-1 in section 2. Use the x-axis and Supplementary Table 4 to identify muscle (MT) and neuron (MN). The prose legend repeats a combination in panel e and a cell type in d. Do not infer the group ordering from that text alone. There were three cultures per condition. Different numbers of endplates were classified within them. No culture-level proportions are available here.

The program transcribes the two lowest printed stack labels D (diffuse) and A (aligned) for each bar. It verifies the sample labels against the supplement, locates horizontal dark separators in a 31-pixel strip of each bar in the original embedded chart, and compares separator heights with 100−D and 100−D−A. The upper separator is unresolved in the thinnest stack of the final bar of Fig. 6e. Rounding and omissions make subtraction from 100 approximate, especially there. The tiny printed upper fraction should not be replaced by an exact 2%. The subtraction convention is kept identical across groups.

Define a descriptive score S(w) = 100 − D − (1−w)A. Both upper categories count fully. Aligned puncta receive weight w between 0 and 1. The endpoints respectively count dense/complex only or all non-diffuse structures. For each mixed group j the gap S(both control)−S(j) is affine in w. Its minimum over w and j therefore occurs at an endpoint for some j. Allowing ±1 pp for each printed label gives a conservative reduction of 4 pp at w=0 and 2 pp at w=1. This is a display-error scenario only. It cannot account for donor, culture or sampling uncertainty. The additive four-cell contrast CC−CM−MC+MM changes sign with the criterion in one comparison. There is no test of drug synergy or post-onset reversal.

## 2. FUS calcium time series and local target measurements

[de Jongh et al., Nature Communications (2026)](https://doi.org/10.1038/s41467-026-78419-7) · [Source Data](https://pmc-oa-opendata.s3.amazonaws.com/PMC13759529.1/41467_2026_78419_MOESM11_ESM.xlsx) · [Code](junction/fus.py) · [Results](evidence/fus.json)

- Figure 9F contains 69 columns of muscle fluorescence. The untreated, scrambled control and SLITRK2-directed groups start in B, AC and AX. Row 5 identifies lines. Figure 9C has 75 neuronal traces with B, AF and BA as block starts. Times in column A are rounded seconds, with multiple frames per second. Rows 6–636 give the full series. None of the analysed windows intersects the missing tail in three untreated columns. Never align separate assays or neurons to individual muscle regions by row number.
- We use every frame in the half-open intervals [0,60), [60,70), [70,120) (253, 42 and 213 frames) relative to the file's clock. Neuronal stimulation begins around second 60. Subtract each trace's own [0,60) mean from the mean or maximum of the stated interval of F/F0. No normalization by the treatment group. Differences use group mean minus group mean or group median minus group median, within line. When combining lines weight each of three lines equally. The 60-second value is the 42:213 frame-count weighted mean for a trace. The published normalization already uses a different baseline for F0.
- Cumulative means use [60,60+d) for every integer duration d from 1 to 60. The crossing describes a change of estimand. It does not give fatigue time or synaptic latency. For a clock sensitivity only, multiply the one-based frame number by the reported frame interval of 0.235 s. Its rounded seconds match all 631 time entries. Neither clock establishes the exact stimulation time. Vary the early window between 8 and 20 s and the baseline between the last 30 or 60 s. For a fluctuation control subtract the average of the six pre-stimulus 10 s peak-to-trough ranges from the first post-stimulus 10 s range. A similar alternative uses maxima. Counts exceeding the whole baseline maximum have unequal search durations and are descriptive only.
- Remove one trace in each arm in every possible combination. Also remove one nonoverlapping three-column block from each arm, starting from the first column in the line and arm. The paper mentions three regions per condition. The file does not validate device groupings. These are hypothetical deletion checks, not confidence intervals. A response-conditioned sample cannot estimate how many fibres were recruited or lost.
- Window reconstruction is separate. Compare 9F to 9G and 9C to 9D by group, line and within-block order, with absolute tolerance 5.1×10⁻⁷. Means for rows 6–261 match 66/69 and 75/75 pre values. Among contiguous post windows starting at zero-based frames 200–349 with all possible later endpoints, the maximum numbers of matches occur for slices [255,300) and [255,511), respectively. These overlap the reconstructed baseline by one frame. Rows 261–305 match 67/69 post values in 9G, including all 42 in the two comparator arms. Rows 261–516 match 0/69 there and 75/75 in 9D. The nonoverlapping 256-frame sensitivity uses [0,256) and [256,512). No original analysis script, pairing IDs or reasons for omissions are inferred.
- Figure 9H lists 11/0/10 untreated values versus 12/3/12 traces in 9F. It lists 9/5/5 scrambled-control and 9/6/6 targeted peaks. Figure 9F contains 9/6/6 columns in each comparison arm. The published summary and our all-column estimate are distinct. In 7H, 26 of the 27 FUS traces match 9F untreated columns exactly, including missingness. The exception is 7H AR versus 9F P. Do not count reused controls twice. S11D, 7H and S12B provide context. In S12B only columns B–BM have numeric series. The extra block labels have no traces.
- Figures 5F and 9B use the geometric mean ratio of positive expression values, separately for each panel and line. They are not paired across days. Figures 3J and S5C use within-line arithmetic means, baseline FUS divided by its isogenic control. The latter is staining relative to TUBB3. Counts and raw means are in the output. S13A is a normalized structural colocalization measure. Neither it nor axonal staining is a fraction of responsive fibres. All 15 mutant entries in 3J column D match untreated values in 9B column B. The six values from the first two mutant lines of 3L column C match S5C column C. These comparisons cannot be treated as separate replications.

[Schweingruber et al., Nature Communications (2025)](https://doi.org/10.1038/s41467-025-59679-1) · [Supplementary Data 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12089458.1/41467_2025_59679_MOESM6_ESM.xlsx) · [Results](evidence/expression.json)

Extract published SLITRK2 and FUS estimates from all five motor-neuron contrasts and the two other homozygous P525L sheets. Retain low-count results and blank adjusted p values as nulls. A knockout or isogenic mutation introduced in a cell line is not equivalent to a treated patient. Whole-cell measurements do not demonstrate persistent overexpression at terminals.

## 3. Human neuromuscular organoids

[Gao et al., Cell Reports (2024)](https://doi.org/10.1016/j.celrep.2024.113892) · [Document S2](https://ars.els-cdn.com/content/image/1-s2.0-S2211124724002201-mmc4.pdf#page=10) · [Code](junction/organoids.py) · [Results](evidence/organoids.json)

Fig. 5H–K on PDF page 10 has 32 bars. Read tick marks, calibrate each y scale independently and estimate each bar height. Check the midpoint of the two-sided SEM mark. Within each model and duration, subtract vehicle from the corresponding group. For A use post-treatment spontaneous activity in H or J. For B use activity under the condition labelled Glu in I or K. Report B and B−A together. Differences of means need no assumption of pairwise correspondence. No covariance, standard error of the difference or interaction p value is inferred.

Point estimates are a separate sensitivity analysis. Detect full red circles and cluster circular fragments using chord lengths, radii, paint order and location. Reconcile marker means and SEMs with the bar and error mark. Vary the fragment support criterion across a 3×3 grid. Two marker totals exceed their caption maxima by one, and the highest condition in 5K admits either 12 or 13 points. Use means per inferred line and an equal-line comparison, repeat without C9n3, and contrast medians. For B−A, the minimum under simultaneous deletion of one point per group is the sum of minima of four signed group means. Only groups with a remaining observation are used. Changing the group composition is a stress test. There is no statistical sampling model.

Fig. 2J,K on page 5 gives an independent description of the day-100 phenotype. Digitize the 112 plotted markers and check each mean against its bar. Fig. S3F on page 30 gives a separate day-50 blockade comparison. Follow the connecting lines and compare the positions with the plotted markers at all three points. Neither panel supplies matched longitudinal data for Fig. 5.

## 4. Repeated movement in a human motor unit model

[Osaki et al., Science Advances (2018)](https://doi.org/10.1126/sciadv.aat5847) · [Code](junction/motion.py) · [Results](evidence/motion.json)

Movies S4–S6 are selected examples. Read all original decoded frames (1280×720). Identify the leading edge of each blue border by median U chroma in rows 0–2, columns 50–549, above 158. Thresholds 140, 180 and 210 give identical indices. Border duration was three video frames. These visual cues cannot establish exact stimulus times.

For the interior, average luminance in eight adjacent 60-pixel vertical bands spanning columns 400–879. Smooth each profile vertically (Gaussian SD 2 pixels). Find the steepest darkening within rows 232–579 and take the median position across strips. For each marker j report the largest downward displacement in [j,j+12) from the median in [j−12,j−6). Times are video timestamps. No conversion to physical force, mechanical latency or clinical event rates is justified.

For S4 vary the smoothing (1.5, 2, 2.5), four band selections and three lengths (10, 12, 15 frames). As another readout use the maximum mean absolute deviation of the profiles from a within-movie pre-marker median image, for three vertical crops. These checks reuse the same frames. Small displacements below the image resolution, blur, editing and duplicate frames remain possible. The movies have different magnification and contrast. S5 and S6 have no quantitative cross-movie calibration.

## 5. Different TDP-43 models

[Altman et al., Nature Communications (2021)](https://doi.org/10.1038/s41467-021-27221-8) · [Keuss et al., Nature (2026)](https://doi.org/10.1038/s41586-026-11256-2) · [Code](junction/tdp.py) · [Local translation and contraction](evidence/local.json) · [Evoked current](evidence/evoked.json) · [Spontaneous frequency](evidence/spontaneous.json)

- In 3h, columns C–F, H–K and M–P starting at row 7 give three trials of OPP puncta per micrometre. Compare control, C9, control with intervention and C9 with intervention. Report trial-specific numbers above zero. At each distinct pooled value below the maximum, compare fractions strictly above that value. Repeat after excluding zeros and after deleting the largest treated and smallest untreated value. Cutoffs reuse observations. All three trials represent one donor and its isogenic comparator.
- In 8f, reconstruct contraction from E/F, J/K and O/P using the chamber labels in D, I and N. Sum counts within chamber, divide once, multiply by 100 and verify all 28 values against Z, Y and AA. Average chamber percentages equally. The pooled numerator/denominator alternative weights by counted muscles. Published text discusses innervated muscles while the input denominators are labelled “Total muscles”. We do not infer the fraction of all muscle newly innervated or assume that a chamber represents an animal.
- In 4d (rows starting 4, 17, 32) and ED 10g (4, 17, 28) use C for control, B for TDP-43 depletion and D for UNC13A correction. Report average and median contrasts within each differentiation, deletion of both maxima and the unweighted mean across differentiations. These are neuronal autapses. Source inferences used different statistics.

## 6. Absolute versus relative functional changes

[Viteri et al., Neurobiology of Disease (2026)](https://doi.org/10.1016/j.nbd.2026.107610) · [Supplement 2](https://ars.els-cdn.com/content/image/1-s2.0-S0969996126003554-mmc2.docx) · [Code](junction/recovery.py) · [Results](evidence/motor.json)

Extract Tables S2.25–34 by name from the published DOCX. Retain the labels Mean and Predicted Mean, each sample size, model interaction p value and the reported pairwise adjusted p values. The reported RNS percentage compares the tenth response with the first. It cannot recover the absolute amplitude of either response. The product of group means need not equal the mean product.

For the rotarod table alone assume ordinary arithmetic means and sample SD, with m animals at follow-up drawn from the original n. If the starting mean in the retained group differs from the full mean by d, the rest differ by −md/(n−m). The between-group sum of squares mn d²/(n−m) cannot exceed (n−1)s². With both means and SD rounded to the nearest 0.01, the possible retained mean change is within the printed change plus or minus

```text
0.010 + (s + 0.005) sqrt[(n−1)(n−m)/(nm)] .
```

Subtract the two arm intervals using opposite endpoints. Replace n−1 with n as a population-SD sensitivity. These are outer bounds from the table alone. Observed scatter, if known exactly, may exclude the extremes. They do not cover measurement or sampling uncertainty, explain attrition, infer outcomes for lost animals or provide causal bounds.

## 7. R244RR movements and axonal protein

[von Kügelgen et al., NAR Molecular Medicine (2025)](https://doi.org/10.1093/narmme/ugaf005) · [Supplementary Tables S5, S6, S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC12429959.1/ugaf005_Supplemental_Files.zip) · [Associated Figshare deposition](https://doi.org/10.6084/m9.figshare.28418357.v1) · [Code](junction/activity.py) · [Contractions and LDH](evidence/activity.json) · [Molecular comparisons](evidence/localization.json) · [Interpretation](ACTIVITY.md)

**Counts.** Match each Table S5 record to MyoD.Twitch.Count.csv by day (45, 49 and 51 correspond to 27 Oct, 31 Oct and 2 Nov 2023), label (isogenic 273, R244RR 277, muscle alone myoD) and frame number. Verify the duration of two minutes, four integer subcounts, total and per-minute count on every row in both sources. Retain the original non-empty annotation categories apart from whitespace. Do not assign independent status to columns, dates or views. A frame number is a record identifier here. It does not denote one tenth of a second as in the separate movie analysis.

Let n be the number of records in an arm, z the count of zeros in the 4n entries, S the sum of entries. The mean per record per minute equals S/(2n), equivalently 4 × (1−z/(4n)) × S/[2(4n−z)] if there is at least one positive entry. The positive-only difference conditions on a post-observation property. It has no direct interpretation as a causal effect in surviving units.

For each day set M to the largest entry in either arm. For t = 0,1,2,3,4, replace only mutant entries at most t with M. Keep M fixed when deleting one full record from each arm in every possible combination. If only zeros change, the mean count per altered entry needed to close the gap is (S_control − S_mutant)/z_mutant over two minutes for equal arm sizes. These scenarios constrain the observed numbers alone. They do not constrain the responses of a newly innervated fibre.

If all four columns cover the same time interval and an event can register once per column, the maximum register count per row is a lower bound on distinct events. The sum is the upper bound. Sum bounds within arm and divide by 2n. For an adversarial between-arm comparison subtract opposite endpoints. Before division, the fewest additional distinct events needed in the isogenic group to exceed the mutant upper endpoint is max(0, S_mutant − sum of control row maxima + 1). The data do not supply joint event times or the number of independent fibres per column.

For LDH_273_277.xlsx, group nonblank B and C cells by A in Sheet1 and report the recorded sample sizes, means and medians. Day refers to a different culture clock from the myoD rows. LDH release indicates membrane damage. Keep these measurements separate from movement counts.

**Protein.** Join the Axon and Soma rows of MS.full.results_noP525L.csv, restricted to R244RR, to Table S6 by compartment and Ensembl identifier. Check gene names and adjusted p values. Record the range of log₂ discrepancies, the medians and strict sign disagreements. Keep both estimates. A constant shift within a compartment cancels from a difference between two proteins in the same compartment. Count other Ensembl IDs with a smaller axon-minus-soma log₂ change than SLC5A7 among IDs present in both compartments. Repeated gene names can occur under distinct IDs. Neither the number of IDs nor the ranking is a count of independent tests.

For log₂ contrasts L(g,c) of mutant relative to isogenic, define B(c) = L(SLC5A7,c) − L(reference,c) and R = 2^[B(axon) − B(soma)]. Calculate R for all eligible references on a panel selected after reviewing the findings. Retain missing entries. Repeat with the difference between the two log LFQ medians, and separately with the RNA estimates. The ratio compares relative changes, with no assumption of stable comparator levels. A change in comparator composition alone can shift the result. The deposits describe the same study. No standard errors or p values are available for this derived ratio, and concordance of the two tables is expected algebraically. The two cholinergic comparators share a [gene locus](https://pubmed.ncbi.nlm.nih.gov/8071310/).

Table S8 also supplies the gene-name mapping for [de Jongh et al. axonal RNA contrasts](https://pmc-oa-opendata.s3.amazonaws.com/PMC13759529.1/41467_2026_78419_MOESM4_ESM.xlsx). Report all three comparisons by Ensembl ID. The populations and preparations differ across papers. No matching of compartment extracts with individual movement recordings is possible.

## 8. HuD and muscle receptor clustering

[Silvestri et al., Nature Communications (2024)](https://doi.org/10.1038/s41467-024-54004-8) · [Source Data](https://pmc-oa-opendata.s3.amazonaws.com/PMC11544248.1/41467_2024_54004_MOESM8_ESM.xlsx) · [Results](evidence/hud.json)

In 5C and D use D–G, rows 4–6 and 5–7 respectively. In S8B use B–C, rows 6–8 and 17–19. Average each set of three batch summaries equally. Also compare every possible pair of treated and nontargeting values. The CC-3 measurement includes both cell populations, as explained in the [peer review file, p. 14](https://pmc-oa-opendata.s3.amazonaws.com/PMC11544248.1/41467_2024_54004_MOESM7_ESM.pdf#page=14). Read the separate functional model check in 1E as three field means per condition over rows 7–9 of D–F, J–L and P–R. These fields are not observations following the interventions in 5C or D.

## 9. Poly-GR mouse model and uncertain tissue pairing

[Tan et al., Molecular Therapy (2026)](https://doi.org/10.1016/j.ymthe.2026.07.002) · [Article and supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1525001626005678-mmc2.pdf) · [Code](junction/musk.py) · [Results](evidence/musk.json)

Read vector paths on pages 5 and 12. Require regularly spaced y ticks, circular marks inside each bar's x range, agreement of the point mean with the bar, and agreement of the ordinary mark-level SEM with the depicted error bar. This checks extraction only. The 40 Hz endpoints drawn in 7C, D and E do not coincide exactly. Report all, keeping the tissue pairing analysis within 7E.

Assume one or two muscles per animal with each muscle counted once. With 2n tissues the mean of n animal means is fixed. With 2n−1 tissues, one animal contributes a singleton x and the mean is (sum of all tissues + x)/(2n). Enumerate every possible singleton. For remaining pairs the maximum sum of squared pair means uses adjacent sorted observations, and the minimum uses opposite extremes by rearrangement. The corresponding descriptive SEM bounds account for pairing only. In a separate sensitivity choosing one tissue per animal, bound the mean using the n smallest or n largest observations. Subtract opposite bounds for group contrasts. Neither procedure reconstructs animal IDs, absolute mechanical force, uncertainty in chart calibration or inferential p values.

## 10. Optional within-film timing check

[Associated video deposit v2](https://doi.org/10.6084/m9.figshare.26503363.v2) · [Manifest](junction/movies.json) · [Code](junction/coincidence.py) · [Summary](evidence/coincidence.json)

The additional download is **1,408,184,574 bytes**. Run `python -m junction.coincidence --download --check` separately or supply `--data PATH --check` with the Figshare numeric IDs as filenames. These movies are optional. No genotype is assigned from file order, recording time, morphology or movement. We used all 32 files containing the earliest calendar date 20231027 in their name. No link from movie to condition or table row is assumed.

Take the central 1,100 consecutive frame differences at 10 frames/s. Rescale luma to 320 × 240 by area averaging. Partition each difference into 12 × 16 tiles of 20 × 20 pixels. Measure within-tile SD, with mean absolute difference as an alternative. For each of four nonadjacent regions use its maximum tile score minus the whole-frame tile median. In zero-based half-open coordinates regions use row ranges [1,5) and [7,11) crossed with column ranges [1,7) and [9,15). The default setting excludes frame pairs with global median above 1.5, marks a region when its excess exceeds 2 luma units and uses 5 s blocks.

For every retained slot compute the sum of active regions, the indicator of at least one, and the indicator of two or more. If timing is shifted independently and uniformly in each region within a block of n retained slots, with active fractions pᵢ, the expected count of occupied times is n × [1 − ∏(1−pᵢ)]. Sum over blocks per movie, then over movies. Expected minus observed union size equals observed overlap beyond this timing model. Also drop each clip once. Repeat over two metrics, thresholds 1 through 4, with and without the global mask, and 1, 2, 5 and 10 s blocks. The result concerns image occupancy only. Global displacements, encoding, different views and prolonged movements can all create apparent synchrony. No correction factor is applied to Table S5.

## 11. Optional check on deposited protein tables

[PRIDE PXD031066](https://www.ebi.ac.uk/pride/archive/projects/PXD031066) · [PRIDE PXD054876](https://www.ebi.ac.uk/pride/archive/projects/PXD054876) · [Code](junction/deposits.py) · [Result](evidence/deposits.json)

These two archive members are outside the default download. The two full archives total about 8 GB. To verify from separately extracted files, pass the three paths to the following command.

```sh
python -m junction.deposits PXD031066/txt/proteinGroups.txt PXD054876/mq_output/txt/proteinGroups.txt PXD031066/rawFile_samples_assignment.csv --check
```

Use txt/proteinGroups.txt from MQ_output.zip and mq_output/txt/proteinGroups.txt from motoneurons_mq-out.tar.gz, retaining the original bytes. Our check retrieved the relevant byte ranges from the EBI archive host and compared the decompressed member contents. SHA-256 and sizes match. The separate PXD031066 assignment file groups 27 entries by stage, Soma, Axon and matrix. We found no verified mapping of these columns to the mutant and corrected arms of Table S6. No sample labels were inferred from the outcome pattern. Neither the identities of individual raw spectra nor the explanation for the matching tables is established. We could not verify the per-arm counts of non-imputed values for the R244RR contrast.

## 12. Independent human comparisons for CHT

[Guise et al. 2024](https://doi.org/10.1016/j.celrep.2023.113636) · [Huber et al. 2023](https://doi.org/10.1002/acn3.51697) · [Code](junction/human.py) · [Result](evidence/human.json)

Read the 100 normalized cell columns of Guise Table S2, HCMP_1unique_NormAbund rows 8–3375. Count recorded numeric values by diagnosis for Q9GZV3 (CHT), P28329 (ChAT) and Q93045 (STMN2). Count distinct donor labels only within each group. No labels are exported. These are selected cells sharing five donors. Count the 3,366 other rows with recorded values per cell after excluding CHT and ChAT. Partition counts using lower edges of 0, 1,000, 1,500, 2,000 and 2,500. Bins illustrate uneven measurement coverage, with no adjustment for its technical or biological causes. Compare the ALS count to other proteins recorded in exactly 16 control cells. The conditional median of paired CHT / ChAT signals includes only cells where both values exist. It is sensitive to selection and is neither a molecular stoichiometry nor a compartment contrast. Copy columns D–F of Guise Table S5 by accession, keeping the original significance flags. These tests concern abundance, not detection counts.

In Huber Table S2, ALSFRS-R Slope, take the sets of Ensembl IDs in columns A, F, K from row 4 onward. The published counts identify fast vs control (87), slow vs control (180) and fast vs slow (84). Intersect the third set with the union of the first two. For SLC5A7, inspect K40:N40 and membership of each list. The 41-gene intersection matches Figure 1B. These lists were filtered before publication. Absence from a list does not establish a null effect. The printed p_val is not assumed to be adjusted. Neither data source measures terminal uptake or rescue of function in FUS ALS. Do not pool these data with the R244RR cultures.

## 13. Human electrical responses and weakness

[Fujii et al. 2025](https://doi.org/10.1016/j.cnp.2025.02.003) · [Alanazy et al. 2017](https://doi.org/10.1002/brb3.846) · [Source code](junction/clinical.py) · [Derived counts](evidence/clinical.json)

Only aggregate counts are read from the XML versions listed in the source manifest. Use the authors' decrement classifications. Neither study is confined to FUS ALS. The thresholds, muscles, exclusions and study populations differ. No cross-study pooled estimate is appropriate.

In Fujii Tables 1–2 take a positives from m assessed deltoids (A), and b positives from N assessed trapezii (B). B is complete in each onset stratum. Among observed A positives, the count with negative B lies between max(0,a−b) and min(a,N−b). The reverse direction lies between max(0,m−a+b−N) and min(m−a,b). Bound each direction separately. Among the m participants with both measurements, positives on B range from max(0,b−(N−m)) to min(b,m). Subtract these counts from a in reverse order to bound the paired net difference. Sum endpoint counts over the two disjoint onset strata, then divide the net difference by the combined paired count of 104. This does not impute missing A. Tests verify all bounds by enumerating possible second-muscle labels in small groups. A muscle passing the >5% decrement criterion does not identify a biological target. Use the published counts without attempting to resolve differences in the printed ranges of initial amplitudes.

In Alanazy Results, use the participant counts with hand weakness and decrement in any tested muscle (19), weakness with no recorded significant decrement (22), or no hand weakness (1). Enumerate feasible nonnegative allocations of six participants classified as PMA across these cells, leaving 36 classified as ALS. For each allocation compute the number with weakness and no recorded decrement and its fraction of ALS participants with hand weakness. Take extrema of the actual fractions. The study used a threshold of at least 10% and excluded low-amplitude records. The tested muscles differ across assessments. We do not derive patient outcomes from muscle counts. Ranges are logical bounds given the published margins, without uncertainty for sampling, measurement, or diagnosis.

## Attribution

Original publications and their supporting files remain with their respective authors and publishers under their original terms. They are obtained separately. This repository adds code, re-aggregations, reconstructed chart summaries, explanatory graphics and hypotheses. No source paper, workbook, article image, video or individual patient record is redistributed. Review the original articles and data licences before reusing source material.
