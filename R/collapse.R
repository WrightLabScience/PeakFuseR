#' Collapse m/z peaks within a ppm tolerance
#'
#' Greedy left-to-right merge of peaks sorted by m/z. Peaks within
#' \code{ppm} of each other are merged using log_SNR-weighted m/z averaging.
#' log_SNR values are averaged (mean across merged peaks), and observation
#' counts are incremented.
#'
#' @param mz Numeric vector of m/z values.
#' @param log_snr Numeric vector of log SNR (same length as \code{mz}).
#' @param ppm Numeric scalar. Maximum ppm tolerance for merging (default 0).
#' @return A list with components:
#'   \describe{
#'     \item{mz}{Numeric vector of collapsed m/z values.}
#'     \item{log_snr}{Numeric vector of mean log SNR values per collapsed feature.}
#'     \item{obs}{Integer vector of observation counts per collapsed feature.}
#'   }
#' @export
collapse_peaks <- function(mz, log_snr, ppm = 0) {
  if (length(mz) != length(log_snr))
    stop("mz and log_snr must be the same length")
  if (length(mz) == 0L)
    return(list(mz = numeric(0), log_snr = numeric(0), obs = integer(0)))
  if (length(mz) == 1L)
    return(list(mz = mz, log_snr = log_snr, obs = 1L))

  remove <- logical(length(mz))
  o <- order(mz) 
  mz <- mz[o]
  log_snr <- log_snr[o]
  obs <- rep(1L, length(log_snr))
  count <- 1L

  for (i in seq_len(length(mz) - 1L)) {
    if ((mz[i + 1L] - mz[count]) / mz[count] * 1e6 <= ppm) {
      log_snr_total <- log_snr[count] * obs[count]
      mz[count] <- (log_snr_total * mz[count] + log_snr[i + 1L] * mz[i + 1L]) / (log_snr_total + log_snr[i + 1L])
      log_snr[count] <- (log_snr_total + log_snr[i + 1L]) / (obs[count] + 1L)
      obs[count] <- obs[count] + 1L
      obs[i + 1L] <- 0L
      remove[i + 1L] <- TRUE
    } else {
      count <- i + 1L
    }
  }

  list(mz = mz[!remove], log_snr = log_snr[!remove], obs = obs[!remove])
}
