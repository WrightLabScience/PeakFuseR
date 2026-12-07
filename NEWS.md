# PeakFuseR 1.1.2

## Lower-level arguments reachable from every step

* Step 1 could already forward arguments to the internals it calls through `...`. Steps 2, 3
  and 4 now do the same, so a tuning parameter of an internal function can be set from the
  step that calls it.

## Defaults now match the manuscript methods

* The manuscript states the operating point chosen by parameter optimization. The defaults have been
  changed to those values so a run with no arguments reproduces the published behaviour:
  `collapse_ppm`: **5**, `min_fraction`: **0.15**, `snr_threshold`: **0**
  (disabled, which its own documentation already claimed), and `calibration_ppm`: **5**.

## Post-hoc total-lnSNR filter in Step 4

* **`filter_total_snr()`** is a new exported function, and `filter_feature_matrix()` takes an
  `snr` argument that applies it. A feature is kept when the lnSNR its sample rows report
  sums above `log(snr)`. This means a feature detected faintly in many samples and one detected
  strongly in a single sample are both retained, while a feature detected once but at a low lnSNR is not.

  The threshold is given as a raw SNR and compared on the log scale. The default `snr = 0`
  gives `log(0) = -Inf` and disables the filter, leaving existing output unchanged; `snr = 1`
  gives `log(1) = 0`. The filter runs after the background filter and before the group operations.

## Step 4 checks the output value type prior to background removal

* **The matrix value type is recorded along with the background parameters.** Step 3 records
  `value_type`, and `filter_feature_matrix()` refuses to run the background filter on any output value
  type other than `"mean_log_snr"` or `"log_snr"`, the censored model being fitted on the log scale.

# PeakFuseR 1.1.1

## Replicate joining added log SNRs where it should have added SNRs

* **`join_replicates()` summed the logs of several peaks from one replicate.** A replicate
  can contribute more than one Step 1 peak to the same cluster, and the per-replicate
  contribution was `sum(log_snr)` over those peaks. Since `log(a) + log(b) = log(a * b)`,
  that multiplied the SNRs rather than adding them. This has been fixed and is now the log of the summed
  SNRs, so no longer inaccurate.

# PeakFuseR 1.0.0

First release under the PeakFuseR name, and the first intended for publication. It
continues directly from the 0.0.x entries below, which are the same codebase under its
earlier names.

## Background subtraction moves to Step 4

* **Step 3 no longer subtracts the background.** `build_feature_matrix(defer_background =
  TRUE)` leaves the pooled blanks in the matrix as a row named `blank`, drops no feature,
  and writes the measured sigma and censoring point beside the output. The default is
  `FALSE`.

* **New `process_feature_matrix()` is the Step 4 entry point.** Background subtraction
  is the operation implemented so far, in `filter_background()`: deisotoping, polymer
  collapse and adduct collapse added here too.

* **`filter_background()` decides which features clear the medium.** By default, fits the censored normal
  to both sides, blanks pooled and samples pooled over wells, so a non-detection is read as a value below
  the cutoff on both sides.

* **The package is now named PeakFuseR**, and the OSG scripts were renamed with it.

Everything below predates the PeakFuseR name. These releases were made with older names so the history reads
as one lineage.

# Previous versions

## Major changes

* **QC gates on calibration matches** A file passes if it
  anchors to the global reference on at least `min_calibration_matches` of
  `top_calibration_peaks` (a proportion, default 0.1, so 100 of 1000), carries at least
  `min_peaks` peaks, and drifts by at most `ppm_shift_threshold` (default tightened from
  10 to 5 ppm).

* **Blanks are gated too.** They previously bypassed QC entirely, yet Step 3 moves them
  onto the sample m/z axis using this shift before background removal, so this fix has been made.

* **Replicate agreement no longer used.** It was reported as `qc_score`, under the
  metric named by `qc_metric` (any metric `score_replicate_overlap()` computes). It is
  partly a property of the sample rather than of data quality, and scoring a file against
  its replicates generally favoured samples with more replicates.

* **Background subtraction.** Where blanks are supplied, a feature is kept only if at
  least one sample's signal is significantly above the background. Medium background is present 
  in every blank injection by construction, so a blank without a feature has measured a value below the Step 1 cutoff.
  The background mean is the censored maximum likelihood estimate over all blank injections
  (`fit_censored_normal()`), and the upper bound of its confidence interval is the bar.
  In a sample, a non-detection is treated as a true absence rather than as a value below
  the cutoff, so each sample's mean is the mean of its detecting replicates,
  uncorrected.

  Both quantities are measured from the data before blank subtraction begins. The censoring
  point is the floor of the lowest log SNR surviving into the peak lists, which recovers
  the SNR threshold set in Step 1. The within-feature standard deviation is the median
  spread of a feature's log SNR across replicate injections of the same sample, over
  features detected in every replicate of that sample.

  `blank_conf` (default 0.95) is the only exposed parameter.
  
* **Custom information criteria.** `AIC_BIC()` accepts a function as `metric`,
  called as `metric(loglik =, nObs =, nParams =)`. Arguments are passed by name so
  a transposition cannot silently change model selection. Every function taking
  `metric` accepts one, as the value is passed through untouched.

* **Renames.** `detect_ringing_constellations()` -> `detect_ringing()`,
  `filter_by_subinterval_fraction()` -> `filter_by_replicate_scan_fraction()`.
  `spectrum_to_windows()` terminology is now full MS scan / SIM window /
  replicate scan throughout, replacing `sub_interval`.

* **Short-form parameter aliases**, taking precedence when supplied:
  `min_freq_frac`, `top_cal_peaks`, `cal_ppm`, `out_val`.

* **Step 3 feature matrix built from cluster assignments.** The pooled 1D GMM
  now returns per-point feature assignments (`find_true_centroids(...,
  return_assignments = TRUE)` and the parallel variant), and `run_step3()`
  builds the sample-by-feature matrix directly from them. Blanks are pooled
  into the same clustering. The redundant `map_to_master()` ppm re-matching step 
  and its `step3$mapping_ppm` were removed. 

* Correction in `gmm_fit.R` to `nParams = ndim * store_distinct_clusters[1:current_iteration]` to accurately set the number of free
parameters for information criterion derivation

* log(SNR) weighted mz taken when aggregating the mean per cluster before ringing detection, or after if `enable_ringing_filter = FALSE`.

* Fixed bugs in per_subset model variance coefficient estimation.
* Added ringing toggle to turn off `detect_ringing_constellations()`.
* SNR threshold filter is applied to RAW data prior to any processing, although the model SD estimation happens on the unfiltered dataset.
* Fixed some inaccuracies in the log messages being provided.

* Changed `build_global_reference()` in `calibrate.R` to calculate global reference based on `uniqueN(file_index)` and not `.N` as previously computed.
* Fixed variable name within `calibrate_to_reference()` to `ref_freq` since this represents the frequency of observation of a peak across replicates in the reference
  built from `build_global_reference()`.
* Added `min_fraction` filter in `run_step1()`.

* `run_step1()` is now able to take either an `input_path` or `input_data` from memory.

* Edited `spectrum_to_windows()` function to include `sub_interval` detection. 
  A `sub_interval` is defined as a region within each SIM scan that is repeatedly sampled, i.e., replicate scans.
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
* Updated `pipeline_step1.R` script to use `log_snr` instead of `snr`. 
* Updated `pipeline_step2.R` script to use `log_snr` instead of `snr`.
* Updated `pipeline_step3.R` script to use `log_snr` instead of `snr`.
* Updated `qc_overlap.R` script to use `log_snr` instead of `snr`.
* Updated `ringing_filter.R` script to use `log_snr` instead of `snr`.
* Updated `utils.R` script to use `log_snr` instead of `snr`.

* Removed `delta_bic` parameter from all `pipelinev5` R scripts.
* Added `collapse_clusters` argument for `detect_ringing_constellations()`, to choose whether to collapse mz and snr 
  by cluster means prior to detecting ringing constellations, or to leave all data points in.

* `join_replicates()` and `find_true_centroids()` both include `model_coefs_mz` argument so that the 1D GMM's SD
  can be parameterized by user-defined model coefficients.
* `join_replicates()` per-replicate SNR contributions for loop vectorized using
  `data.table` for faster computation.

* `calibrate_to_reference()` now returns a list `(ppm_shift, mass_shift, n_matches)`
  instead of a Da scalar. Calibration is applied multiplicatively as
  `mz * (1 + ppm_shift * 1e-6)`.
* `score_replicate_overlap()` now applies ppm-multiplicative calibration
  internally. Added `skip_calibration` argument for scoring pre-corrected
  spectra. Return list now exposes `ppm_shift1`, `ppm_shift2`,
  `n_calibration_matches1`, `n_calibration_matches2` alongside the legacy
  `mass_shift1`/`mass_shift2`.
* `run_step2()` QC CSV has new columns: `ppm_shift`,
  `n_calibration_matches`, `passes_qc_da`, `passes_qc_ppm`.
* `run_step3()` now reads `ppm_shift` from the QC CSV and applies
  multiplicative correction before joining replicates.

* `model.fit_fast()`, `run_windowed_gmm()`, and `cluster_scan_windows()`
  now accept a `metric` argument (default `"BIC"`) for selecting the
  model selection criterion used in merge-step selection.
  Valid values: `"BIC"`, `"AIC"`, `"AICc"`.
* `model.fit_fast()` return list renames `BICs` to `criterion_values`
  and now includes the `metric` that was used.
* BIC parameter count is 2k (k means + k variances - mixture weights
  assumed equal because it is not a GMM, not counted as free parameters).

## Bug fixes

* `score_replicate_overlap()`: fixed operator precedence in the `jaccard`
  metric (was `n/|A| + |B| - n`; now `n / (|A| + |B| - n)`).
* `run_step2()`: the master `passes_qc` gate now uses the ppm calibration
  threshold (`passes_qc_ppm`) instead of a Da threshold.
