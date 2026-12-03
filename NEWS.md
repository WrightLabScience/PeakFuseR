# PeakFuseR 1.1.2

## The bundled example has six strains

* The example shipped two strains, which meant Step 3's cross-sample m/z dispersion could
  never be estimated: `initialize_var_coefs_cross_sample()` needs a window of sorted m/z
  holding at least `max(3, ceiling(n_groups / 2))` distinct groups, and two groups cannot
  reach three. Every run fell back to a default coefficient and emitted a warning that looked
  like a property of the data rather than of the example's size.

  The bundled subset is now six strains at three replicates each, plus the two medium blanks,
  trimmed to the same m/z 70-450. The cross-sample estimate succeeds, reporting 3.61 ppm from
  the data, and all six strain joins estimate their own replicate dispersion. Twenty files and
  14 MB against eight and 5.4 MB, and about five minutes against two.

  One fallback remains, in the blank join: plate 1a carries four blanks of which two are
  failed injections, so only two are usable, and two is below the same floor. A third blank
  would remove it. With two blanks the background filter is also conservative -- the blanks'
  bound is `xbar + 1.39 * sigma` rather than `xbar + 0.80 * sigma` at six -- so the example's
  removal figure is an upper bound rather than typical. Both are recorded in its README.

## Lower-level arguments reachable from every step

* Step 1 could already forward arguments to the internals it calls through `...`. Steps 2, 3
  and 4 now do the same, so a tuning parameter of an internal function can be set from the
  step that calls it without reaching past the entry point.

  `calibrate_files()` forwards to `build_global_reference()`, `calibrate_to_reference()` and
  `build_strain_pairs()`, which newly reaches `metric` and `model_coef_mz`.
  `build_feature_matrix()` forwards to `join_replicates()`,
  `find_true_centroids_parallel()` and the two variance estimators, newly reaching nineteen
  arguments including `band_size`, `band_buffer`, `metric`, the ringing settings
  `join_replicates()` accepts, and the variance-model controls.

  An argument the step sets itself is refused rather than silently overriding that choice --
  `window_size` and `model_coef_mz` in Step 3, for instance, which the step computes per
  internal. An unrecognised name is an error listing what is available, not a silent no-op.

* `filter_feature_matrix()` takes `...` for consistency, but it reaches nothing new: every
  argument its six internals accept was already one of its own parameters. The one genuine
  gap was the shortest polymer chain, which `find_polymer_chains()` defaults to 8 and the
  manuscript describes; it is now the named parameter **`min_polymer_length`**. It cannot go
  through `...` because `find_isotope_envelopes()` and `find_polymer_chains()` each take a
  `min_length` with a different meaning, so a value arriving that way would reach both.
  `min_length` is therefore refused with that explanation.

## Documentation defects

* **`model.fit_fast()`'s `k_neighbors` description was split in two.** Its second half,
  "candidates on each iteration. Default 20.", had ended up at the bottom of
  `keep_all_assignments`, so one parameter documented half a sentence and the other ended
  mid-thought. Both tags existed, so no check objected. Reassembled.

* Roxygen tags are now in a consistent order within each block -- description, then
  `@param`, then the rest. Eight files had `@param` entries sitting after `@export` or
  `@return`, which reads as parameters bolted on later. roxygen normalises the order when
  generating Rd, so only the source changed; the documented arguments are identical, verified
  Rd by Rd.

## Defaults now match the published method

* Four defaults differed from the values the manuscript describes, because the manuscript
  states the operating point chosen by parameter optimization. The defaults are moved to
  those values so a run with no arguments reproduces the published behaviour:
  `collapse_ppm` 3 to **5**, `min_fraction` 0 to **0.15**, `snr_threshold` 1 to **0**
  (disabled, which its own documentation already claimed), and `calibration_ppm` 1 to **5**.

  `min_fraction` is the consequential one: the filter is gated on `min_fraction > 0`, so the
  old default skipped the scan occurrence filter altogether. It is now active, and a Step 1
  run keeps materially fewer peaks than before -- the replicable ones.

* `detect_ringing()` defaulted `min_abs_log_snr` to 7 while `call_peaks()` passed 5, so the
  documented default was never the one in effect and every published analysis ran at 5. Both
  are now 5. Its `neighborhood_ppm` documentation also claimed the neighbourhood was
  "doubled for very high log SNR cores (>8)"; the code widens it by `wide_core_factor` above
  `wide_core_log_snr`, so 200 ppm becomes 300 above log SNR 7.

* **Step 3 stops with an explanation when no sample group survives QC.** It previously
  reached the cross-sample variance model with nothing to fit and failed there with
  `'data' must be of a vector type, was 'NULL'`, which says nothing about the cause. The new
  message reports how many QC rows passed and names the gates to look at. This is the
  failure any over-strict QC setting produces, and it came up three times in testing.

## Step 2 no longer scores replicate agreement

* The QC table loses its `qc_metric` and `qc_score` columns, and `calibrate_files()` loses
  the `qc_metric` and `overlap_ppm` arguments that fed them. The replicate-agreement score
  never gated anything -- QC passes on peak count, calibration anchors and the ppm shift --
  so it was reported for inspection only, and it is no longer part of the method.

  Removing it also removes the work: the score was computed by comparing every replicate
  against every sibling, an O(n^2) pass over full peak lists per strain pair, which the code
  itself described as the runtime bottleneck. Nothing about which files pass QC changes.

  **`score_replicate_overlap()`** is still exported and still computes any of the metrics it
  did before; it is simply no longer called by the pipeline.

## No detection-model choice

* **`join_replicates()`** no longer takes `detection_model`, and neither does
  `build_feature_matrix()`. There was never a modelling choice to make: the logistic fit of
  K/N against log SNR produces `prob`, and `prob` is only read when the output value type is
  `"probability"`. Every other value type discarded it, so the old default of `"logistic"`
  meant fitting a model per strain pair and throwing the result away.

  `join_replicates()` now takes `fit_detection_probability`, default FALSE, and
  `build_feature_matrix()` sets it from the requested value type. The practical effects are
  that a `mean_log_snr` run no longer pays for a fit it does not use, and that samples and
  blanks are treated alike -- blanks were previously hardcoded to `"empirical"` while samples
  defaulted to `"logistic"`, an asymmetry with no stated reason. Output is unchanged for every
  value type, because the quantity that changes is the one that was being discarded.

## Post-hoc total-lnSNR filter in Step 4

* **`filter_total_snr()`** is a new exported function, and `filter_feature_matrix()` takes an
  `snr` argument that applies it. A feature is kept when the lnSNR its sample rows report
  sums above `log(snr)`, so the evidence weighed is the feature's total across samples
  rather than any single sample's value. A feature seen faintly in many samples and one seen
  strongly in a single sample are both retained; a feature seen once and faintly is not.

  The threshold is given as a raw SNR and compared on the log scale. The default `snr = 0`
  gives `log(0) = -Inf` and disables the filter, leaving existing output unchanged; `snr = 1`
  gives `log(1) = 0`, which keeps every feature carrying signal but drops any whose samples
  sum to exactly zero.

  The filter runs after the background filter and before the group operations. That is the
  order the MTBLS79 parameter sweep used when it chose the operating point: the threshold
  ladder was scored on the `blank_conf` variants, not on the Step 3 matrix. Placing
  it before background removal would change what the censored blank model is fitted to.

## Background removal belongs to Step 4 alone

* **Step 3 no longer removes background.** `build_feature_matrix()` previously took
  `defer_background`, and with it unset performed the blank comparison itself. That argument
  and the branch behind it are gone: Step 3 now always keeps the pooled blanks as their own
  row, always leaves sample support to be judged later, and always records the background
  parameters beside the matrix. Every Step 3 output is therefore a Step 4 input.

  Code passing `defer_background = TRUE` will fail, the argument no longer existing. Code
  relying on the default `FALSE` to get a background-subtracted matrix out of Step 3 will
  instead receive one with the blanks still in, and must call `filter_feature_matrix()` to
  obtain what it had before. The features and values are unchanged; what moved is where the
  blank comparison happens.

## One rule for the sample side of the background filter

* **`sample_rule` is removed from `filter_background()` and `filter_feature_matrix()`**, along
  with the `"per_sample_plain"` rule it selected. That rule took each sample's plain mean over
  its detecting replicates and kept a feature if any single sample cleared the blank bar,
  reading a non-detection as a true absence. The pooled censored estimate is now the only
  behaviour, so non-detections are read as values below the Step 1 cutoff on both the sample
  and the blank side.

  `sample_wells` is consequently required in practice: it still defaults to `NULL`, but there
  is no longer a path that runs without it, and `filter_feature_matrix()` now errors plainly
  when `replicate_matrix_path` is absent rather than only under the pooled rule.

## Step 4 checks the scale it was handed

* **The matrix value type now travels with the background parameters.** Step 3 records
  `value_type`, and `filter_feature_matrix()` refuses to run the background filter on anything
  other than `"mean_log_snr"` or `"log_snr"`, the censored model being fitted on the log scale.
  This check previously lived in the Step 3 branch that was removed.

  Step 3 outputs produced before this release carry no `value_type` and are let through, there
  being nothing to check them against. A matrix of another value type built with an earlier
  version will therefore still be fitted on the wrong scale; rebuild Step 3 if that is in
  doubt.

# PeakFuseR 1.1.1

## Replicate joining added log SNRs where it should have added SNRs

* **`join_replicates()` summed the logs of several peaks from one replicate.** A replicate
  can contribute more than one Step 1 peak to the same cluster, and the per-replicate
  contribution was `sum(log_snr)` over those peaks. Since `log(a) + log(b) = log(a * b)`,
  that multiplied the SNRs rather than adding them: three peaks near log SNR 3 emerged at
  9.0 instead of at `log(3 * e^3) = 4.0986`. The contribution is now the log of the summed
  SNRs, so the peaks add as intensities do.

  The error grew with the number of peaks a cluster collected, so it was worst where Step 1
  merged least. On MTBLS79 at `collapse_ppm = 0` the matrix maximum reached log SNR 62.70,
  implying an SNR near 10^9; across `collapse_ppm >= 5` the maximum settles at 9.6. Nothing
  downstream of the matrix is affected on its own, but every value in it moves, so Steps 2-4
  outputs produced before this release are not comparable with ones produced after it.

  A single peak per replicate passes through unchanged, which is the common case, so
  matrices built from well-merged Step 1 output move little.

* **The log-sum-exp factors out the per-group maximum**, so a large log SNR cannot overflow
  `exp()`. It is written as separate `max()` and `sum()` calls to stay on data.table's
  GForce path; the same arithmetic inside one anonymous function is roughly ten times
  slower on a grid-sized input.

* **`total_log_snr` is unchanged and still sums logs across the whole cluster.** It is a
  separate, separately documented output, selected by `value_type = "total_log_snr"`, and
  the MTBLS79 and AED grids use `mean_log_snr` instead. It carries the same conflation and
  should be revisited before anything relies on it.

## call_peaks() did not resolve the legacy coef_mode spellings

* **`call_peaks()` branches on `coef_mode` before calling `cluster_scan_windows()`**, but
  only the latter ran the value through `resolve_coef_mode()`. So `"global"` compared
  unequal to `"per_file"`, fell through to the `else`, and asked for per-window coefficient
  estimation where one whole-file fit was wanted. `"per_subset"` was unaffected: its correct
  destination is that same `else` branch. The name is now resolved at the top of
  `call_peaks()`.

  Any unrecognised string took the same silent path; `coef_mode = "nonsense"` ran rather
  than erroring. It is now refused.

  How much this changed an output depends on the data. On an MTBLS79 file over m/z 200-400,
  `per_file` and `per_window` emit the same 20,016 peaks, so there the routing error was
  invisible. The grid234 Step 1 manifests pass `per_subset` on every line and were never
  affected; the older `step1_manifest_mtbls79*.txt` files pass `global` and were.

* Three regression tests cover the arithmetic, the single-peak identity, and overflow at
  log SNR 800. No test previously exercised more than one peak per replicate per cluster,
  which is why the suite passed throughout.

# PeakFuseR 1.0.0

First release under the PeakFuseR name, and the first intended for publication. It
continues directly from the 0.0.x entries below, which are the same codebase under its
earlier names.

## Background subtraction moves to Step 4

* **Step 3 no longer subtracts the background.** `build_feature_matrix(defer_background =
  TRUE)` leaves the pooled blanks in the matrix as a row named `blank`, drops no feature,
  and writes the measured sigma and censoring point beside the output. The default is
  `FALSE`, which keeps the previous behaviour, so existing callers are unaffected.

* **New `process_feature_matrix()` is the Step 4 entry point**, standing over the smaller
  operations the way `build_feature_matrix()` stands over Step 3's. Background subtraction
  is the operation implemented so far, in `filter_background()`; deisotoping, polymer
  collapse and adduct collapse belong here too and will contribute to the same keep mask,
  so that nothing is dropped until every operation has had its say.

* **`filter_background()` decides which features clear the medium.** Two rules are available.
  `"pooled_censored"` (the default) fits the censored normal to both sides, blanks pooled
  and samples pooled over wells, so a non-detection is read as a value below the cutoff on
  both sides. `"per_sample_plain"` reproduces the rule that used to live in Step 3: each
  sample's uncorrected mean over its detecting replicates, kept if any one sample clears
  the bar.

  Splitting the two lets the move be proven behaviour-preserving before the rule changes.
  On AED, Step 3 + Step 4 with `per_sample_plain` reproduces the old Step 3 output exactly
  -- 281,217 features, maximum absolute difference in matrix values 0 -- while
  `pooled_censored` keeps 242,132.

* **The package is now named PeakFuseR**, and the OSG deployments were renamed with it: the
  library archive each execute node unpacks is now `PeakFuseR_1.0.0_lib.tar.gz`, built by
  `osg/build_peakfuser_library.sh`. Scripts that load the source tree with
  `devtools::load_all()` were unaffected either way.

Everything below predates the PeakFuseR name. These releases were made as `pipelinev5` and
then as `Nimbus`, each with its own numbering, and are renumbered here as 0.0.x in
chronological order so the history reads as one lineage. The entry text is left as written at
the time, so the old names still appear in it.

# PeakFuseR 0.0.17

## Step 2 QC

* **QC now gates on calibration anchors, not replicate agreement.** A file passes if it
  anchors to the global reference on at least `min_calibration_matches` of
  `top_calibration_peaks` (a proportion, default 0.1, so 100 of 1000), carries at least
  `min_peaks` peaks, and drifts by at most `ppm_shift_threshold` (default tightened from
  10 to 5 ppm).

  The anchor count is what makes the drift gate meaningful: `ppm_shift` is a weighted mean
  over the peaks that already matched within `calibration_ppm`, so it is pulled towards
  zero when few match. A file anchored on 26 peaks reported -0.04 ppm while matching only
  179 reference features even at a 20 ppm tolerance.

* **Blanks are gated too.** They previously bypassed QC entirely, yet Step 3 moves them
  onto the sample m/z axis using this shift before subtracting, so a blank whose shift was
  estimated from a handful of anchors landed misaligned and stopped vetoing the features it
  should have.

* **Replicate agreement no longer gates.** It is still reported as `qc_score`, under the
  metric named by `qc_metric` (any metric `score_replicate_overlap()` computes). It is
  partly a property of the sample rather than of data quality, and scoring a file against
  its siblings favours samples with more replicates. The spectral-entropy `min_score` gate
  and `overlap_method` are gone.

* The QC CSV reports `qc_metric` and `qc_score` in place of `pair_score`.

## Step 1

* **`auto_max_uniq_points()` accounts for geometries that sweep the mass range more than
  once.** The cap is now `slack x median replicate scans x number of full scans`. The
  coefficient estimator bins a whole file at once, so a 0.05 Da interval holds the
  replicate scans of every full scan covering that m/z; counting only one full scan's worth
  put the cap below the natural point density and discarded most intervals, leaving a
  biased low-density subset. On a two-sweep acquisition this inflated the estimated log SNR
  coefficient to 2.49 against a per-subset median of 0.44.

  Single-sweep geometries are unaffected, since the multiplier is 1.

# PeakFuseR 0.0.16

Breaking release. The package is now named Nimbus; the blank filter, several
function and parameter names, and the behaviour of an invalid `metric` have all
changed. See CENSORED_BLANK_FILTER.md for the reasoning behind the blank filter
and its `blank_sigma`.

## Major changes

* **Background subtraction.** Where blanks are supplied, a feature is kept only if at
  least one sample's signal is significantly above the background, and the two sides are
  estimated differently.

  Medium background is present in every blank injection by construction, so a blank
  reporting no peak has measured a value below the Step 1 cutoff. The background mean is
  the censored maximum likelihood estimate over all blank injections
  (`fit_censored_normal()`), and the upper bound of its confidence interval is the bar.
  Where no blank detected the feature, no bar is imposed.

  In a sample, a non-detection is treated as a true absence rather than as a value below
  the cutoff, so each sample's mean is the ordinary mean of its detecting replicates,
  uncorrected. The lower bound of its confidence interval is compared against the bar, on
  a per sample basis, so that a compound found in one sample is not penalised against the
  samples that do not contain it.

  Both quantities are measured from the data before subtraction begins. The censoring
  point is the floor of the lowest log SNR surviving into the peak lists, which recovers
  the SNR threshold set in Step 1. The within-feature standard deviation is the median
  spread of a feature's log SNR across replicate injections of the same sample, over
  features detected in every replicate of that sample.

  `blank_conf` (default 0.95) is the only exposed parameter. `blank_method`,
  `blank_sigma`, `blank_censor`, `blank_fold_change` and `min_blank_detected` are removed.

* **Custom information criteria.** `AIC_BIC()` accepts a function as `metric`,
  called as `metric(loglik =, nObs =, nParams =)`. Arguments are passed by name so
  a transposition cannot silently change model selection. Every function taking
  `metric` accepts one, as the value is passed through untouched.

* **Renames.** `detect_ringing_constellations()` -> `detect_ringing()`;
  `filter_by_subinterval_fraction()` -> `filter_by_replicate_scan_fraction()`.
  `spectrum_to_windows()` terminology is now full MS scan / SIM window /
  replicate scan throughout, replacing `sub_interval`.

* **Short-form parameter aliases**, taking precedence when supplied:
  `min_freq_frac`, `top_cal_peaks`, `cal_ppm`, `out_val`.

## Bug fixes

* **Blanks are calibrated in Step 3.** Sample replicates had their Step-2 ppm
  shift applied at load but blanks did not, leaving blanks on the uncalibrated m/z
  axis while samples moved onto the calibrated one. Blank peaks then failed to
  co-cluster with the features they should veto, and the blank filter silently
  under-removed. Nothing errored. On AED the misalignment is sub-ppm to ~1.4 ppm.
  The blank path had no test coverage before this release.

* **`AIC_BIC()` errors on an unrecognised metric** instead of returning the string
  `"Function only provides AIC, BIC, or AICc"`, which callers passed to
  `which.min()` -- so a typo'd metric silently changed the selected cluster count.

## Known issues

* `join_replicates()` stores `sum(log_snr)` per replicate rather than a mean, so a
  cluster catching a varying number of peaks between replicates inflates both its
  level and its spread; 81% of clusters do. The same file warns about this
  confound one level up. Unfixed because changing it moves every value in the
  Step 3 matrix.

* Figure 4C's raw match fraction tracks list size and so rewards filtering less
  rather than filtering better. Compare feature lists at matched size.


# PeakFuseR 0.0.15

## Major changes

* **Step 3 feature matrix built from cluster assignments.** The pooled 1D GMM
  now returns per-point feature assignments (`find_true_centroids(...,
  return_assignments = TRUE)` and the parallel variant), and `run_step3()`
  builds the sample-by-feature matrix directly from them. Blanks are pooled
  into the same clustering (single notion of feature identity). The redundant
  `map_to_master()` ppm re-matching step and its `step3$mapping_ppm` config key
  were removed. Per-`value_type` aggregation on feature collisions: `sum` for
  `total_log_snr`, `max` otherwise.

## Bug fixes

* `score_replicate_overlap()`: fixed operator precedence in the `jaccard`
  metric (was `n/|A| + |B| - n`; now `n / (|A| + |B| - n)`).
* `run_step2()`: the master `passes_qc` gate now uses the ppm calibration
  threshold (`passes_qc_ppm`) instead of the legacy Da threshold; added
  `step2$qc$ppm_shift_threshold` to the default config.
* `run_windowed_gmm()`: a `NULL` `mz_penalty` (its own default) no longer
  propagates as `mz * NULL` into the merge search and crashes; it now defaults
  to `model_coefs[2]/model_coefs[1]` (2D) or `1` (1D).
* `run_windowed_gmm_1d()`: an `NA` `model_coef_mz` (e.g. from
  `initialize_var_coefs_cross_sample()` on 2 groups) is now re-estimated from
  the pooled m/z and, only if that fails, replaced by a documented
  `fallback_coef_mz` (default 5e-6 ~5 ppm) with a warning -- replacing the
  silent `1e-5` substitution that could crash the join.

## Other changes

* `fit_detection_logistic()` is now driven by the mean per-replicate log SNR
  rather than the total across replicates (which was confounded with K).
* `build_global_reference()` gained a `model_coef_mz` argument.
* Test suite brought back in sync with the current API (renamed
  arguments/returns, refreshed fixtures); all 150 tests pass.

# PeakFuseR 0.0.14

## Major changes

* Correction in `gmm_fit.R` to `nParams = ndim * store_distinct_clusters[1:current_iteration]` to accurately set the number of free
parameters for information criterion derivation

# PeakFuseR 0.0.13

## Major changes

* New switch argument to output fraction_detected as an output type of the final Step 3 matrix.

# PeakFuseR 0.0.12

## Major changes (experimental)

* New method to initialize the m/z SD coefficient for cross-sample 1D GMM fitting, where the windows or groups to calculate the relative m/z SD
are derived from K-grouping where K is influenced by the number of strains a particular feature is seen in. Accessible via `initialize_var_coefs_cross_sample`.
* Parallelized version of the `find_true_centroids` function to speed-up merging of samples into feature matrix, accessible via `find_true_centroids_parallel`.

# PeakFuseR 0.0.11

## Major changes

* log(SNR) weighted mz taken when aggregating the mean per cluster before ringing detection, or after if `enable_ringing_filter = FALSE`.

# PeakFuseR 0.0.10

## Major changes

* Fixed bugs in per_subset model variance coefficient estimation.
* Added ringing toggle to turn off `detect_ringing_constellations()`.
* SNR threshold filter is applied to RAW data prior to any processing, although the model variance estimation (for coef_mode == "global") happens on the unfiltered dataset.
* Fixed some inaccuracies in the log messages being provided.

# PeakFuseR 0.0.9

## Major changes

* Changed `build_global_reference()` in `calibrate.R` to calculate global reference based on `uniqueN(file_index)` and not `.N` as previously computed.
* Fixed variable name within `calibrate_to_reference()` to `ref_freq` since this represents the frequency of observation of a peak across replicates in the reference
  built from `build_global_reference()`.
* Added `min_fraction` filter in `run_step1()`.

# PeakFuseR 0.0.8

## Major changes

* Fixed some bugs in `run_step1` output metrics.

# PeakFuseR 0.0.7

## Major changes

* Fixed some of the tests based on updated function calls and returns for `spectrum_to_windows`.
* `run_step1()` is now able to take either an `input_path` or `input_data` from memory.
* Other housekeeping issues fixed.

# PeakFuseR 0.0.6

## Major changes

* Edited `spectrum_to_windows()` function to include `sub_interval` detection. 
  A `sub_interval` is defined as a region within each SIM scan that is repeatedly sampled.
  For example, for a full MS `scan` ranging from m/z 70 to 240, the spectrum is acquired in two
  SIM windows, that we define to be `interval`, sequentially, first `interval` m/z 70 to 170 and next `interval` m/z 140 to 240.
  Within each `interval` the data is acquired several times until the AGC target is achieved; it is each of these
  acquisitions that we define as `sub_interval`.
* Updated `calibrate.R` script to use `log_snr` instead of `snr`.
* Updated `cluster_scan_windows()` to use `mz_penalty = NULL` so that it is directly calculated from `model_coefs`.
* Updated `cluster_scan_windows()` to use `log_snr = pmax(log(snr), 1e-10)` to avoid negative values.
* Updated `collapse.R` script to use `log_snr` instead of `snr`.
* Updated `gmm_init.R` script to use `log_snr` instead of `snr`. 
* Updated `gmm_merge.R` script to use `log_snr` instead of `snr`.
* Updated `gmm_windowed_runner.R` script to use `log_snr` instead of `snr`.
* Updated `join_replicates.R` script to use `log_snr` instead of `snr`. 
* Change line `dat[, log_snr := log(snr)]\n dat <- dat[log_snr > 0]` in `pipeline_step1.R` to `dat[, log_snr := pmax(log(snr), 1e-10)]`
* Updated `pipeline_step1.R` script to use `log_snr` instead of `snr`. 
* Updated `pipeline_step2.R` script to use `log_snr` instead of `snr`.
* Updated `pipeline_step3.R` script to use `log_snr` instead of `snr`.
* Updated `qc_overlap.R` script to use `log_snr` instead of `snr`.
* Updated `ringing_filter.R` script to use `log_snr` instead of `snr`.
* Updated `utils.R` script to use `log_snr` instead of `snr`.

# PeakFuseR 0.0.5

## Major changes

* Added plotting capacity for logistic fit while computing `join_replicates()`.
* Label inaccuracy `log_intensity` when the true label should be `total_log_snr`. Fixed.

# PeakFuseR 0.0.4

## Major changes

* Removed `delta_bic` parameter from all `pipelinev5` R scripts.
* Added `collapse_clusters` argument for `detect_ringing_constellations()`, to choose whether to collapse mz and snr 
  by cluster means prior to detecting ringing constellations, or to leave all data points in.

# PeakFuseR 0.0.3

## Major changes

* `join_replicates()` and `find_true_centroids()` both include `model_coefs_mz` argument so that the 1D GMM's SD
  can be parameterized by user-defined model coefficient.
* `join_replicates()` per-replicate SNR contributions for loop vectorized using
  `data.table` for faster computation.

# PeakFuseR 0.0.2

## Major changes

* `calibrate_to_reference()` now returns a list `(ppm_shift, mass_shift, n_matches)`
  instead of a Da scalar. Calibration is applied multiplicatively as
  `mz * (1 + ppm_shift * 1e-6)`. The legacy `mass_shift` (Da) is returned
  alongside for validation and will be removed in a future release.
* `score_replicate_overlap()` now applies ppm-multiplicative calibration
  internally. Added `skip_calibration` argument for scoring pre-corrected
  spectra. Return list now exposes `ppm_shift1`, `ppm_shift2`,
  `n_calibration_matches1`, `n_calibration_matches2` alongside the legacy
  `mass_shift1`/`mass_shift2`.
* `run_step2()` QC CSV gains new columns: `ppm_shift`,
  `n_calibration_matches`, `passes_qc_da`, `passes_qc_ppm`. The legacy
  `passes_qc` is aliased to `passes_qc_da` to preserve downstream behaviour
  during the dual-validation phase.
* `run_step3()` now reads `ppm_shift` from the QC CSV and applies
  multiplicative correction before joining replicates.

## Rationale

Empirical analysis of ~11K SubTap files showed per-file drift is
ppm-multiplicative, not Da-additive. The old Da-additive correction in Step 2
over-corrects at low m/z and under-corrects at high m/z. Synthetic
validation at sigma_ppm ∈ {1, 2, 4} confirms ppm-multiplicative correction
recovers ground truth to ~0.0001 ppm precision while Da-additive degrades
steadily with shift magnitude.

# PeakFuseR 0.0.1

## New features

* `model.fit_fast()`, `run_windowed_gmm()`, and `cluster_scan_windows()`
  now accept a `metric` argument (default `"BIC"`) for selecting the
  model selection criterion used in merge-step selection.
  Valid values: `"BIC"`, `"AIC"`, `"AICc"`.

## Changes

* `model.fit_fast()` return list renames `BICs` to `criterion_values`
  and now includes the `metric` that was used.
* `run_windowed_gmm()` selection rule changed from the `delta_bic > 0.5`
  heuristic to `argmin(criterion_values)`. The `delta_bic` argument is
  retained for backward compatibility but no longer used.

## Confirmed with Erik (2026-04-16)

* BIC parameter count is 2k (k means + k variances; mixture weights
  assumed equal, not counted as free parameters).
