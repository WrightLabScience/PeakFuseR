#' Score the overlap between two replicate spectra
#'
#' Pre-collapses each spectrum at 1 ppm, calibrates both to a global
#' reference using a multiplicative ppm correction, performs 1:1
#' nearest neighbor matching within ppm tolerance, and computes
#' an entropy (similarity) score, higher entropy means increased similarity.
#'
#' @param mz1 Numeric: m/z values from replicate 1.
#' @param log_snr1 Numeric: log SNR values from replicate 1.
#' @param mz2 Numeric: m/z values from replicate 2.
#' @param log_snr2 Numeric: log SNR values from replicate 2.
#' @param ref_mz,ref_freq Optional reference m/z and per-peak frequency from \code{build_global_reference}.
#'  Required if \code{skip_calibration = FALSE}.
#' @param ppm Numeric: matching tolerance in ppm (default 8).
#' @param metrics Character vector of metric names. Any subset of:
#' \code{"ccc"} (default; Lin's concordance corelation coefficient),
#' \code{"spectral_entropy"} (Li et al. 2021),
#' \code{"cosine"}
#' \code{"weighted_overlap"},
#' \code{"jaccard"} (number of matches / union of mzs between replicates),
#' \code{"mae_log_snr"} (Mean absolute difference between matched log SNRs of two replicates).
#' \code{"mae_ppm_mz"} (Mean absolute ppm difference between matched mzs of two replicates).
#' @param calibration_ppm Numeric: ppm tolerance for calibration (default 5).
#' @param top_calibration_peaks Integer: top peaks for calibration (default 100).
#' @param skip_calibration Logical: if TRUE, skip internal calibration and score the m/z vectors as-provided. 
#' @param method Integer: legacy compatibility. 1=weighted identity, 2=cosine, 3=spectral_entropy.
#'  If supplied, overrides \code{metrics}
#' @param min_matches_ccc Integer: CCC returns NA below this many matched peaks.
#'   Default 3.
#' @param ref_log_snr Numeric or NULL: accepted in place of \code{ref_freq} for backward
#'   compatibility, and used as the reference weights when \code{ref_freq} is absent.
#' @return A named list with matches, min_peaks, max_peaks, ppm_shift1, ppm_shift2, 
#' mass_shift1, mass_shift2, n_calibration_matches1, n_calibration_matches2, and \code{$scores}
#' (named list of all computed metrics) and, for single-metric calls, a legacy \code{$score}.
#' @export
score_replicate_overlap <- function(mz1, log_snr1, mz2, log_snr2,
                                    ref_mz = NULL, ref_freq = NULL,
                                    ppm = 8, metrics = "ccc",
                                    calibration_ppm = 5,
                                    top_calibration_peaks = 100,
                                    skip_calibration = FALSE,
                                    method = NULL,
                                    ref_log_snr = NULL,
                                    min_matches_ccc = 3L) {
  
  # Legacy compatibility
  if (!is.null(ref_log_snr) && is.null(ref_freq)) ref_freq <- ref_log_snr
  if (!is.null(method)) {
    metrics <- switch(as.character(method),
                      "1" = "weighted_overlap",
                      "2" = "cosine",
                      "3" = "spectral_entropy",
                      stop("Unknown legacy method: ", method))
  }
  
  # "weighted_identity" was the name before 1.2.0; it is accepted and normalised here, so
  # the metric is reported under one name whichever spelling the caller used.
  metrics[metrics == "weighted_identity"] <- "weighted_overlap"
  valid <- c("ccc", "spectral_entropy", "cosine", "weighted_overlap", "jaccard", "mae_log_snr", "mae_ppm_mz")
  bad <- setdiff(metrics, valid)
  if (length(bad)) stop("Unknown metric(s): ", paste(bad, collapse = ","))
  
  # Pre-collapse each spectrum at 1 ppm (omitted because Step 1 already does this)
  # u <- collapse_peaks(mz1, log_snr1, ppm = 1)
  # mz1 <- u$mz
  # log_snr1 <- u$log_snr
  # u <- collapse_peaks(mz2, log_snr2, ppm = 1)
  # mz2 <- u$mz
  # log_snr2 <- u$log_snr

  # Calibrate both to global reference
  if (skip_calibration || is.null(ref_mz)) {
    cal1 <- list(ppm_shift = 0, mass_shift = 0, n_matches = 0L)
    cal2 <- list(ppm_shift = 0, mass_shift = 0, n_matches = 0L)
  } else {
    cal1 <- calibrate_to_reference(mz1, log_snr1, ref_mz, ref_freq,
                                   ppm   = calibration_ppm,
                                   top_n = top_calibration_peaks)
    mz1 <- mz1 * (1 + cal1$ppm_shift * 1e-6)
    cal2 <- calibrate_to_reference(mz2, log_snr2, ref_mz, ref_freq,
                                   ppm   = calibration_ppm,
                                   top_n = top_calibration_peaks)
    mz2 <- mz2 * (1 + cal2$ppm_shift * 1e-6)
  }

  # 1:1 greedy matching
  m <- rep(NA_integer_, length(mz1))
  i <- 1L
  j <- 1L
  while (i <= length(mz1) && j <= length(mz2)) {
    diff_ppm <- abs(mz1[i] - mz2[j]) / pmin(mz1[i], mz2[j]) * 1e6
    if (diff_ppm <= ppm) {
      m[i] <- j
      i <- i + 1L
      j <- j + 1L
    } else if (mz1[i] < mz2[j]) {
      i <- i + 1L
    } else {
      j <- j + 1L
    }
  }

  matched <- !is.na(m)
  n_matches <- sum(matched)

  compute_metric <- function(name) {
    switch(name,
           "weighted_overlap" = (sum(log_snr1[matched])/ sum(log_snr1) + 
                                  sum(log_snr2[m[matched]]) / sum(log_snr2)) / 2,
           "cosine" = sum(log_snr1[matched] * log_snr2[m[matched]]) /
                      sqrt(sum(log_snr1^2)) / sqrt(sum(log_snr2^2)),
           "spectral_entropy" = {
             S <- function(I) { 
               I <- I / sum(I)
               -sum(I * log(I))
             }
             combined <- c(log_snr1[!matched],
                           log_snr1[matched] + log_snr2[m[matched]],
                           log_snr2[-m[matched]])
             1 - (2 * S(combined) - S(log_snr1) - S(log_snr2)) / log(4)
           },
           "ccc" = if (n_matches < min_matches_ccc) NA_real_ else {
             mean_log_snr1 <- mean(log_snr1[matched])
             mean_log_snr2 <- mean(log_snr2[m[matched]])
             var_log_snr1 <- mean((log_snr1[matched] - mean_log_snr1)^2)
             var_log_snr2 <- mean((log_snr2[m[matched]] - mean_log_snr2)^2)
             2 * mean((log_snr1[matched] - mean_log_snr1) * (log_snr2[m[matched]] - mean_log_snr2)) /
               (var_log_snr1 + var_log_snr2 + (mean_log_snr1 - mean_log_snr2)^2)
           },
           "jaccard" = {
             union_size <- length(mz1) + length(mz2) - n_matches
             if (union_size == 0L) NA_real_ else n_matches / union_size
           },
           "mae_log_snr" = if (n_matches < 1) NA_real_ else mean(abs(log_snr1[matched] - log_snr2[m[matched]])),
           "mae_ppm_mz" = if (n_matches < 1) NA_real_ else mean(abs(mz1[matched] - mz2[m[matched]])/pmin(mz1[matched],mz2[m[matched]])*1e6))
  }
  
  scores <- stats::setNames(lapply(metrics, compute_metric), metrics)

  out <- list(matches = n_matches,
       min_peaks = min(length(mz1), length(mz2)),
       max_peaks = max(length(mz1), length(mz2)),
       ppm_shift1 = cal1$ppm_shift,
       ppm_shift2 = cal2$ppm_shift,
       mass_shift1 = cal1$mass_shift,
       mass_shift2 = cal2$mass_shift,
       n_calibration_matches1 = cal1$n_matches,
       n_calibration_matches2 = cal2$n_matches,
       scores = scores)
  if (length(metrics) == 1L) out$score <- scores[[1L]]
  out
}
