#' Build a global m/z reference from processed spectra
#'
#' Collects the top-N highest-log_SNR peaks from each sample, pools all m/z
#' values, clusters them via 1D Gaussian clustering, computes per-cluster mean
#' m/z and observation frequency, and retains features observed in at
#' least \code{min_frequency_fraction} of samples.
#'
#' @param file_paths Character vector of paths to processed RDS files output from `call_peaks` (Step 1).
#' @param top_n_peaks Integer: peaks to take per sample (default 1000).
#' @param min_frequency_fraction Numeric: minimum observation fraction (default 0.1).
#' @param window_size Numeric: Sliding window width in Da for Gaussian clustering (default 0.2).
#' @param metric Character: Information criterion to evaluate GMM fit - AIC, BIC or AICc (default BIC).
#' @param model_coef_mz Numeric scalar or NULL: relative m/z SD coefficient for
#'   the 1D clustering. If NULL (default) it is estimated from the pooled m/z.
#' @return A list with:
#'   \describe{
#'     \item{mz}{Numeric vector of reference m/z values (sorted).}
#'     \item{frequency}{Numeric vector of observation counts per feature across files.}
#'   }
#' @param min_freq_frac Numeric or NULL: short form of \code{min_frequency_fraction},
#'   which it overrides when supplied.
#' @export
build_global_reference <- function(file_paths,
                                   top_n_peaks = 1000,
                                   min_frequency_fraction = 0.1,
                                   window_size = 0.2,
                                   metric = "BIC",
                                   model_coef_mz = NULL,
                                   min_freq_frac = NULL) {
  min_frequency_fraction <- resolve_alias(min_frequency_fraction, min_freq_frac)
  n <- length(file_paths)
  log_message(paste("Building global reference from", n, "files"),
              step = "step2")
  res <- vector("list", n)
  for (i in seq_along(file_paths)) {
    r <- readRDS(file_paths[i])
    res[[i]] <- utils::head(r$mz[order(r$log_snr, decreasing = TRUE)], top_n_peaks)
  }
  all_mz <- unlist(res)
  file_idx <- rep(seq_along(file_paths), lengths(res))
  log_message(paste("  Pooled m/z values:", length(all_mz)), step = "step2")
  gmm_result <- run_windowed_gmm_1d(all_mz,
                                    model_coef_mz = model_coef_mz,
                                    window_size = window_size,
                                    metric = metric)
  clusters <- gmm_result$clusters
  dt <- data.table::data.table(mz = all_mz, cluster = clusters, file_idx = file_idx)
  ref <- dt[, .(mz = mean(mz), frequency = uniqueN(file_idx)), by = cluster]
  data.table::setorder(ref, mz)
  min_obs <- ceiling(n * min_frequency_fraction)
  w <- ref$frequency >= min_obs
  log_message(paste("  GMM clusters:", nrow(ref), "| Passing frequency filter:",
                    sum(w), "(min obs =", min_obs, ")"), step = "step2")
  list(mz = ref$mz[w], frequency = ref$frequency[w])
}

#' Calibrate sample m/z to a reference spectrum
#'
#' Matches sample peaks to reference peaks within a ppm tolerance,
#' selects the top-N highest-log_SNR matches, and returns a frequency-weighted
#' mean ppm mass shift to apply as a multiplicative correction:
#' \code{mz_corrected <- mz * (1 + ppm_shift * 1e-6)}.
#'
#' @param mz Numeric vector of sample m/z values.
#' @param log_snr Numeric vector of sample log_SNR values.
#' @param ref_mz Numeric vector of reference m/z values (sorted) derived from `build_global_reference`.
#' @param ref_freq Numeric vector of reference frequency values that represents observation across replicates.
#' @param ppm Numeric: matching tolerance in ppm (default 5).
#' @param top_n Integer: number of top-log_SNR matches to use (default 100).
#' @return A named list:
#' \describe{
#'  \item{ppm_shift}{Numeric scalar: multiplicative ppm correction.}
#'  \item{mass_shift}{Numeric scalar: legacy additive Da correction.}
#'  \item{n_matches}{Integer scalar: peaks used in the weighted mean.}
#' }
#' @export
calibrate_to_reference <- function(mz, log_snr, ref_mz, ref_freq,
                                   ppm = 1, top_n = 1000) {
  o <- order(mz)
  mz <- mz[o]
  log_snr <- log_snr[o]

  # For each sample peak, find nearest reference peak
  m <- integer(length(mz))
  k <- 1L
  for (i in seq_along(m)) {
    j <- k
    while (j < length(ref_mz) && mz[i] > ref_mz[j])
      j <- j + 1L
    s <- k:j
    m[i] <- s[which.min(abs(ref_mz[s] - mz[i]))]
    k <- m[i]
  }

  # Filter to within ppm tolerance
  w <- which(abs(mz - ref_mz[m]) / pmin(mz, ref_mz[m]) * 1e6 < ppm)
  # Select top-N by log_SNR
  w <- utils::head(w[order(log_snr[w], decreasing = TRUE)], top_n)

  if (length(w) == 0L) return(list(ppm_shift = 0,
                                   mass_shift = 0,
                                   n_matches = 0L))
  
  weights <- log_snr[w] * ref_freq[m[w]]
  mass_shift <- weighted.mean(ref_mz[m[w]] - mz[w], weights)
  ppm_shift <- weighted.mean((ref_mz[m[w]] - mz[w])/mz[w] * 1e6, weights)

  list(ppm_shift = ppm_shift,
       mass_shift = mass_shift,
       n_matches = length(w))
}

