# Required for data.table to work inside a package with := and [.data.table
# See vignette("datatable-importing")
.datatable.aware <- TRUE

#' @import data.table
#' @importFrom stats dnorm median optim optimize pnorm qnorm qqnorm quantile sd
#' @importFrom stats setNames uniroot var weighted.mean
#' @importFrom grDevices dev.off png
#' @importFrom graphics abline mtext par
#' @importFrom utils globalVariables head modifyList tail
NULL

# the right-hand side is a promise, so it is evaluated only when x is NULL
`%||%` <- function(x, y) if (is.null(x)) y else x

# log(sum(exp(x))) with the largest term factored out, so exp() cannot overflow on a large
# log SNR. Used wherever lnSNR values have to be added: their SNRs add, their logs do not,
# since log(a) + log(b) = log(a * b).
log_sum_exp <- function(x) {
  if (!length(x)) return(-Inf)
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

#' Compute ppm distance between two m/z values
#'
#' @param mz1 Numeric scalar or vector of m/z values.
#' @param mz2 Numeric scalar or vector of m/z values.
#' @return Numeric. The absolute ppm distance(s).
#' @export
ppm_distance <- function(mz1, mz2) {
  abs(mz1 - mz2) / pmin(mz1, mz2) * 1e6
}

#' Compute SNR-weighted mean m/z
#'
#' @param mz Numeric vector of m/z values.
#' @param log_snr Numeric vector of log SNR weights (same length as mz).
#' @return Numeric scalar. The log SNR-weighted mean m/z.
#' @export
weighted_mz_mean <- function(mz, log_snr) {
  sum(mz * log_snr) / sum(log_snr)
}

#' Resolve a parameter given as either its long or its short name
#'
#' Several arguments accept two spellings, e.g. \code{min_frequency_fraction} and
#' \code{min_freq_frac}. The short form wins when supplied; otherwise the long form is used.
#'
#' @param long Value of the long-form argument (its default, unless the caller set it).
#' @param short Value of the short-form argument, or NULL when not supplied.
#' @return Whichever of the two the caller intended.
resolve_alias <- function(long, short) if (is.null(short)) long else short

#' Choose max_uniq_points_thresh from the acquisition geometry
#'
#' \code{initialize_var_coefs_fast} estimates the model coefficients from windows that
#' hold exactly one peak. A window holding two peaks inflates the m/z spread and biases
#' the coefficient upward, so windows above a point-count ceiling are discarded.
#'
#' The natural ceiling is set by the acquisition, not by taste. Within one full scan of
#' one SIM window an ion is recorded at most once per replicate scan, so a single peak
#' contributes at most \code{n} points where \code{n} is the number of replicate scans.
#' Two coincident peaks contribute about \code{2n}. Any ceiling between those two numbers
#' separates the cases; this returns \code{ceiling(slack * n)}, which sits above one peak
#' with room for split centroids and well below two.
#'
#' @details \code{n} is the MEDIAN replicate-scan count over the full-scan/SIM-window units,
#'   not the maximum. On AED the median is stable at 8-12 across QC, blank and sample files
#'   while the maximum swings from 10 to 27, because one or two SIM windows per file get
#'   chunked anomalously; keying the ceiling to the maximum made it jump from 15 to 38 on
#'   files from the same instrument and method.
#' @param dat Windowed spectrum from \code{\link{spectrum_to_windows}}, carrying
#'   \code{full_scan}, \code{sim_window} and \code{replicate_scan}.
#' @param slack Numeric > 1: headroom above one peak's worth of points. Default 1.3.
#' @return Integer ceiling for \code{max_uniq_points_thresh}.
#' @export
auto_max_uniq_points <- function(dat, slack = 1.3) {
  dat <- as.data.table(dat)
  if (!all(c("full_scan", "sim_window", "replicate_scan") %in% names(dat)))
    stop("dat must come from spectrum_to_windows(): needs full_scan, sim_window, replicate_scan")
  per_unit <- dat[, .(n = uniqueN(replicate_scan)),
                  by = c("full_scan", "sim_window")]
  n_rep <- median(per_unit$n, na.rm = TRUE)
  if (!is.finite(n_rep) || n_rep < 1) return(NA_integer_)
  # The coefficient estimator bins the whole file at once, so a 0.05 Da interval holds the
  # replicate scans of every full scan covering that m/z, not just one. A geometry that
  # sweeps the mass range more than once (mz_starts repeating) therefore needs the count
  # multiplied through; otherwise the cap sits below the natural point density and most
  # intervals are discarded, leaving a biased low-density subset. Single-sweep geometries
  # are unaffected, since n_scans is 1.
  n_scans <- uniqueN(dat$full_scan)
  as.integer(ceiling(slack * n_rep * n_scans))
}

# coef_mode was spelled "global"/"per_subset" before 1.2.0. The production manifests, grid
# CSVs and OSG workers still carry those spellings and are deliberately not being rewritten,
# so both names are accepted permanently and mapped onto the current ones.
resolve_coef_mode <- function(coef_mode) {
  coef_mode <- switch(coef_mode,
                      "global" = "per_file",
                      "per_subset" = "per_window",
                      coef_mode)
  match.arg(coef_mode, choices = c("per_file", "per_window", "user"))
}
