#' Q-Q plot of within-bin m/z and log SNR against the normal
#'
#' Checks the assumption the variance model rests on: that repeated measurements of one ion
#' are normal in m/z and log-normal in SNR. Points are selected the way
#' \code{\link{initialize_var_coefs_fast}} selects them, so the plot describes the population
#' the model is fitted to rather than the spectrum as a whole. A bin is kept when it holds a
#' few points that sit well inside the bin, span less than \code{clus_ppm_thresh}, and all
#' exceed the log SNR floor: such a bin is one well separated ion measured several times.
#'
#' Each bin is standardised by its own mean and standard deviation, not by the truncated
#' maximum likelihood fit the model uses. The question here is whether the data as supplied
#' is normal, so the plot does not first impose the model's own truncation.
#'
#' @param dat data.table with \code{mz} and \code{snr} columns, before any SNR filtering.
#' @param file Character: path of the PNG written.
#' @param interval_size,min_uniq_points_thresh,max_uniq_points_thresh,clus_ppm_thresh,clus_log_snr_thresh,edge_margin_divisor
#'   Bin selection, matching \code{\link{initialize_var_coefs_fast}}.
#' @return The number of points plotted, invisibly. Zero when no bin qualified.
#' @keywords internal
qq_normality_plot <- function(dat, file = "qq_plot.png",
                              interval_size = 0.05,
                              min_uniq_points_thresh = 2,
                              max_uniq_points_thresh = 25,
                              clus_ppm_thresh = 10,
                              clus_log_snr_thresh = 1.1 * log(3),
                              edge_margin_divisor = 10) {
  d <- dat[is.finite(mz) & is.finite(snr) & snr > 0, .(mz, snr)]
  if (!nrow(d)) {
    warning("qq_normality_plot: no finite positive-SNR points; no plot written.", call. = FALSE)
    return(invisible(0L))
  }
  d[, log_snr := log(snr)]
  setorder(d, mz)
  rng <- seq(min(d$mz), max(d$mz), by = interval_size)
  d[, window := findInterval(mz, rng, rightmost.closed = FALSE, all.inside = TRUE)]
  w <- d[, .(count = .N, min_mz = min(mz), max_mz = max(mz), mean_mz = mean(mz),
             spread_ppm = (max(mz) - min(mz)) / mean(mz) * 1e6,
             min_log_snr = min(log_snr)), by = window]
  w[, `:=`(lower_edge = rng[window], upper_edge = rng[window + 1])]
  w[is.na(upper_edge), upper_edge := max_mz]
  margin <- interval_size / edge_margin_divisor
  keep <- w[count > min_uniq_points_thresh & count <= max_uniq_points_thresh &
              spread_ppm < clus_ppm_thresh &
              min_mz > lower_edge + margin & max_mz < upper_edge - margin &
              min_log_snr >= clus_log_snr_thresh]
  if (!nrow(keep)) {
    warning("qq_normality_plot: no m/z bin held a repeatedly measured ion; no plot written.",
            call. = FALSE)
    return(invisible(0L))
  }
  sel <- d[window %in% keep$window]
  standardise <- function(x) {
    s <- sd(x)
    if (!is.finite(s) || s == 0) rep(NA_real_, length(x)) else (x - mean(x)) / s
  }
  sel[, `:=`(z_mz = standardise(mz), z_log_snr = standardise(log_snr)), by = window]
  r <- sel[is.finite(z_mz) & is.finite(z_log_snr)]
  if (!nrow(r)) {
    warning("qq_normality_plot: every retained bin had zero spread; no plot written.",
            call. = FALSE)
    return(invisible(0L))
  }
  panel <- function(v, lab) {
    qqnorm(v, main = "", pch = 16, cex = 0.4, col = "dodgerblue3",
                  xlim = c(-4.5, 4.5), ylim = c(-4.5, 4.5),
                  xlab = "Theoretical normal quantiles", ylab = "Observed quantiles")
    abline(0, 1, lwd = 2)
    mtext(lab, side = 3, line = 0.4, font = 2)
  }
  png(file, width = 8.6, height = 4.4, units = "in", res = 300, pointsize = 11)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(4.4, 4.6, 2.6, 1.0), mgp = c(2.7, 0.7, 0), las = 1)
  panel(r$z_mz, "m/z dimension")
  panel(r$z_log_snr, "lnSNR dimension")
  invisible(nrow(r))
}
