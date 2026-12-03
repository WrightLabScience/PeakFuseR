#' Maximum likelihood estimate of mean and SD for a truncated normal sample
#'
#' Given data observed only within bounds \code{[a, b]} of a normal
#' distribution, returns the mean and SD that maximize the truncated normal
#' log-likelihood. Uses \code{stats::optim} with Nelder-Mead on the
#' \code{log(sigma)} parameterization, which is robust across a wide range
#' of bound widths relative to the data spread (an EM-style implementation
#' was numerically unstable when bounds were wide vs. sigma).
#' Handles one-sided truncation via \code{a = -Inf} or \code{b = Inf}.
#'
#' This corrects the downward bias of the standard sample SD when the data
#' have been clipped at one or both tails -- the situation that arises in
#' \code{\link{initialize_var_coefs_fast}} where m/z values within a window
#' are bounded by the window edges and log SNR values are bounded below by a
#' selection threshold.
#'
#' @param x Numeric vector of observed values, all within \code{[a, b]}.
#' @param a Numeric: lower truncation bound. Use \code{-Inf} for left tail.
#' @param b Numeric: upper truncation bound. Use \code{Inf} for right tail.
#' @param maxit Integer: maximum number of optim iterations.
#' @return Named numeric vector \code{c(mu = ..., sigma = ...)}.
#' @export
fit_truncated_normal <- function(x, a, b, maxit = 1000) {
  n <- length(x)
  if (n < 2) {
    finite_b <- ifelse(is.finite(b), b, mean(x) + 1)
    finite_a <- ifelse(is.finite(a), a, mean(x) - 1)
    return(c(mu = mean(x), sigma = (finite_b - finite_a) / 4))
  }
  
  # Negative log-likelihood of a truncated normal, parameterized on
  # log(sigma) to keep sigma positive without bound constraints.
  nll <- function(par) {
    mu <- par[1]
    sigma <- exp(par[2])
    
    Z <- stats::pnorm(b, mu, sigma) - stats::pnorm(a, mu, sigma)
    if (Z < 1e-300) return(1e10)
    
    ll <- sum(stats::dnorm(x, mu, sigma, log = TRUE)) - n * log(Z)
    -ll
  }
  
  mu0 <- mean(x)
  sigma0 <- stats::sd(x)
  if (is.na(sigma0) || sigma0 < 1e-15) {
    finite_b <- ifelse(is.finite(b), b, mu0 + 1)
    finite_a <- ifelse(is.finite(a), a, mu0 - 1)
    sigma0 <- (finite_b - finite_a) / 4
  }
  
  fit <- stats::optim(
    par = c(mu0, log(sigma0)),
    fn = nll,
    method = "Nelder-Mead",
    control = list(maxit = maxit)
  )
  
  c(mu = fit$par[1], sigma = exp(fit$par[2]))
}


#' Initialize variance coefficients from data using truncated-normal MLE
#'
#' Analyzes the data in small m/z SIM windows to estimate typical relative m/z
#' variance (and absolute log SNR variance in 2D mode) for stable signals. Used
#' to parameterize the diagonal covariance matrices for Gaussian clustering.
#' Supports both 1D (m/z only) and 2D (m/z + log SNR) modes.
#'
#' This implementation uses truncated-normal MLE to correct for two sources
#' of downward bias in the standard sample SD:
#' \itemize{
#'   \item The m/z values within each window are observed only within the
#'         window bounds \code{[lower_edge, upper_edge]}; ions from the same
#'         peak that fell outside the window are not seen.
#'   \item The log SNR values are observed only above \code{clus_log_snr_thresh} (in
#'         2D mode), since windows with min(log SNR) below the threshold are
#'         excluded from the variance estimation.
#' }
#' The corrected SDs typically come out larger than the naive
#' \code{sd()} -- by 10-30\% in our experience -- and yield clustering that
#' is more conservative (less prone to oversplitting).
#'
#' @param x Numeric matrix. 1 column for 1D mode (m/z only), 2 columns for
#'   2D mode (m/z + log SNR).
#' @param interval_size Width of each m/z window for finding tight clusters.
#' @param min_uniq_points_thresh Minimum number of points in a window to consider it a valid cluster.
#' @param max_uniq_points_thresh Maximum number of points in a window.
#' @param clus_ppm_thresh Maximum ppm spread within a window to consider it a single cluster.
#' @param clus_log_snr_thresh Minimum log(SNR) of all points in the window (2D only).
#'   Also used as the lower truncation bound when fitting the log SNR SD.
#' @param edge_margin_divisor Numeric: a window is used only if its points sit clear of
#'   the window edges by \code{interval_size / edge_margin_divisor}. Default 10.
#' @param percentile Percentile of the per-window SD distribution to use as
#'   the model coefficient.
#' @return Unnamed numeric vector: length 1 for 1D (\code{mz_relative_sd}),
#'   length 2 for 2D (\code{c(mz_relative_sd, log_snr_sd)}).
#' @export
initialize_var_coefs_fast <- function(x,
                                      interval_size = 0.05,
                                      min_uniq_points_thresh = 2,
                                      max_uniq_points_thresh = 25,
                                      clus_ppm_thresh = 10,
                                      clus_log_snr_thresh = 3,
                                      percentile = 95,
                                      edge_margin_divisor = 10) {
  if (!is.matrix(x)) x <- as.matrix(x)
  ndim <- ncol(x)
  if (ndim == 2L && any(x[, 2] > 12))
    stop("Please check that SNR values have been logged.")
  x_dt <- data.table::as.data.table(x[, 1, drop = FALSE])
  data.table::setnames(x_dt, "mz")
  if (ndim >= 2L) x_dt[, log_snr := x[, 2]]
  data.table::setorder(x_dt, mz)
  rng <- seq(min(x_dt$mz), max(x_dt$mz), by = interval_size)
  x_dt[, window := findInterval(mz, rng, rightmost.closed = FALSE,
                                all.inside = TRUE)]
  stats_expr <- quote(.(
    count = .N,
    min_mz = min(mz),
    max_mz = max(mz),
    spread_x = max(mz) - min(mz),
    mean_mz = mean(mz)
  ))
  window_stats <- x_dt[, eval(stats_expr), by = window]
  if (ndim >= 2L) {
    log_snr_mins <- x_dt[, .(min_log_snr = min(log_snr)), by = window]
    window_stats <- merge(window_stats, log_snr_mins, by = "window")
  }
  window_stats[, lower_edge := rng[window]]
  window_stats[, upper_edge := rng[window + 1]]
  window_stats[is.na(upper_edge), upper_edge := max_mz]
  filter_expr <- quote(
    count > min_uniq_points_thresh &
      count <= max_uniq_points_thresh &
      (spread_x / mean_mz * 1e6) < clus_ppm_thresh &
      (min_mz > (lower_edge + interval_size / edge_margin_divisor)) &
      (max_mz < (upper_edge - interval_size / edge_margin_divisor))
  )
  valid_windows <- window_stats[eval(filter_expr)]
  if (ndim >= 2L) valid_windows <- valid_windows[min_log_snr >= clus_log_snr_thresh]
  data.table::setorder(valid_windows, window)
  valid_windows[, cluster := .I]
  if (nrow(valid_windows) == 0) {
    warning("No valid windows found based on the provided thresholds.")
    if (ndim == 1L) return(c(mz_quantile = NA))
    return(c(mz_quantile = NA, log_snr_quantile = NA))
  }
  x_dt[valid_windows, on = "window", cluster := i.cluster]
  # Carry window edges onto each row so we can pass them to the truncated
  # MLE. This is the key change from the old version, which used naive sd().
  x_dt[valid_windows, on = "window", `:=`(
    win_lower = i.lower_edge, win_upper = i.upper_edge)]
  
  if (ndim == 1L) {
    cluster_stats <- x_dt[!is.na(cluster), {
      mz_fit <- fit_truncated_normal(mz, a = win_lower[1], b = win_upper[1])
      .(mz_mean = mz_fit["mu"], mz_sigma = mz_fit["sigma"])
    }, by = cluster]
  } else {
    cluster_stats <- x_dt[!is.na(cluster), {
      mz_fit  <- fit_truncated_normal(mz, a = win_lower[1], b = win_upper[1])
      log_snr_fit <- fit_truncated_normal(log_snr, a = clus_log_snr_thresh, b = Inf)
      .(mz_mean = mz_fit["mu"],   mz_sigma  = mz_fit["sigma"],
        log_snr_mean = log_snr_fit["mu"], log_snr_sigma = log_snr_fit["sigma"])
    }, by = cluster]
  }
  
  q1 <- stats::quantile(cluster_stats$mz_sigma / cluster_stats$mz_mean,
                 probs = percentile / 100, na.rm = TRUE)
  if (ndim == 1L) return(unname(q1))
  q2 <- stats::quantile(cluster_stats$log_snr_sigma,
                 probs = percentile / 100, na.rm = TRUE)
  unname(c(q1, q2))
}

#' Initialize m/z variance coefficient for cross-sample or cross-replicate pooled m/z data
#'
#' Estimates the within-peak relative SD for m/z data pooled across multiple
#' sample groups or replicates (e.g., the input to \code{\link{find_true_centroids}} in
#' \code{\link{build_feature_matrix}}, or the input to \code{\link{run_windowed_gmm_1d}}
#' from inside \code{\link{join_replicates}}).
#'
#' Unlike \code{\link{initialize_var_coefs_fast}}, which estimates SD from
#' any tight cluster of points within defined m/z windows, this function uses
#' a grouping via K, consecutive points in the sorted m/z vector where each value is from a
#' different source group (i.e. sample or replicate) - exactly what a true peak observed in K
#' independent samples looks like. The within-group relative SD of such
#' groups is a direct empirical estimate of the cross-sample SD in m/z.
#'
#' Algorithm: sort points by m/z, greedily walk forward. At each position,
#' find the largest K (from \code{k_floor} up to \code{n_groups}) such that
#' the window of K points has K distinct source groups. Record its
#' within-group relative SD. Skip past the group. Return the user-specified
#' percentile of recorded relative SDs.
#'
#' @param x Numeric matrix (one column) or numeric vector of m/z values.
#' @param group_ids Integer vector (same length as \code{x}) labelling each
#'   point's source group. For \code{join_replicates}, replicate index
#'   (1..n_reps). For \code{find_true_centroids} via \code{build_feature_matrix},
#'   strain-pair index (1..n_strain_groups).
#' @param k_floor Minimum K for a valid clean K-group. Default
#'   \code{max(3, ceiling(n_groups / 2))}.
#' @param clus_ppm_thresh Numeric: maximum within-group ppm spread for a clean
#' K-group to count toward the SD estimate. Mirrors the same parameter in
#' \code{\link{initialize_var_coefs_fast}}. Default 10.
#' @param percentile Percentile of recorded relative SDs to return. Default 95.
#' @return Single numeric value: the estimated m/z relative SD coefficient.
#'   Returns \code{c(mz_quantile = NA_real_)} with a warning if no clean
#'   groups are found.
#' @export
#' @param k_floor_min Integer: hard lower bound on the automatically chosen
#'   \code{k_floor}. Default 3.
initialize_var_coefs_cross_sample <- function(x, group_ids,
                                              k_floor = NULL,
                                              clus_ppm_thresh = 10,
                                              percentile = 95,
                                              k_floor_min = 3L) {
  if (!is.matrix(x)) x <- as.matrix(x)
  if (ncol(x) != 1L) {
    stop("initialize_var_coefs_cross_sample supports 1D only (m/z column).")
  }
  if (length(group_ids) != nrow(x)) {
    stop("group_ids length must match nrow(x).")
  }
  
  group_ids <- as.integer(group_ids)
  n_groups <- length(unique(group_ids))
  if (is.null(k_floor)) {
    k_floor <- max(k_floor_min, as.integer(ceiling(n_groups / 2)))
  }
  k_floor <- max(2L, as.integer(k_floor))
  
  ord <- order(x[, 1])
  mz_sorted <- x[ord, 1]
  g_sorted  <- group_ids[ord]
  n <- length(mz_sorted)
  if (n < k_floor) {
    warning("Not enough points to form k_floor-groups.")
    return(c(mz_quantile = NA_real_))
  }
  
  rel_sds <- numeric(n)   # over-allocated; trimmed at end
  n_recorded <- 0L
  
  i <- 1L
  while (i <= n - k_floor + 1L) {
    max_K <- min(n_groups, n - i + 1L)
    win_groups <- g_sorted[i:(i + max_K - 1L)]
    dup_pos <- which(duplicated(win_groups))
    K <- if (length(dup_pos) == 0L) max_K else (min(dup_pos) - 1L)
    
    if (K >= k_floor) {
      win_mz <- mz_sorted[i:(i + K - 1L)]
      win_spread_ppm <- (max(win_mz) - min(win_mz)) / mean(win_mz) * 1e6
      if (win_spread_ppm < clus_ppm_thresh) {
        rs <- stats::sd(win_mz) / mean(win_mz)
        if (is.finite(rs)) {
          n_recorded <- n_recorded + 1L
          rel_sds[n_recorded] <- rs
        }
      }
      i <- i + K
    } else {
      i <- i + 1L
    }
  }
  
  if (n_recorded == 0L) {
    warning("No clean cross-sample groups found.")
    return(c(mz_quantile = NA_real_))
  }
  
  length(rel_sds) <- n_recorded
  q <- stats::quantile(rel_sds, probs = percentile / 100, na.rm = TRUE)
  unname(q)
}



#' Initialize GMM parameters from data
#'
#' Each data point starts as its own singleton cluster. Variance for each
#' cluster's m/z dimension is proportional to the mean m/z (relative variance
#' model), while log SNR variance is constant (2D mode only). Supports 1D
#' (m/z only) and 2D (m/z + log SNR) modes.
#'
#' @param x Numeric matrix: 1 column for 1D, 2 columns for 2D.
#' @param model_coefs Numeric vector from \code{\link{initialize_var_coefs_fast}}.
#'   Length 1 for 1D, length 2 for 2D.
#' @return A list with components:
#'   \describe{
#'     \item{spec}{The original data matrix.}
#'     \item{mu}{Matrix of cluster means (identical to \code{spec} at init).}
#'     \item{sigma_var_x}{Numeric vector of m/z variances per cluster.}
#'     \item{sigma_var_y}{Numeric vector of log SNR variances per cluster (2D only).}
#'     \item{clusters}{Integer vector of cluster assignments (1:n at init).}
#'     \item{point_indices}{List where element i contains row indices for cluster i.}
#'     \item{model_coefs}{The input model coefficients.}
#'   }
#' @export
initialize_pars_fast <- function(x, model_coefs) {
  if (!is.matrix(x)) x <- as.matrix(x)
  n <- nrow(x)
  ndim <- ncol(x)
  clusters <- 1:n
  mu <- x
  sigma_var_x <- (mu[, 1] * model_coefs[1])^2
  point_indices <- as.list(1:n)
  if (ndim >= 2L) {
    list(
      spec = x, mu = mu, sigma_var_x = sigma_var_x,
      sigma_var_y = rep(model_coefs[2]^2, n),
      clusters = clusters, point_indices = point_indices,
      model_coefs = model_coefs
    )
  } else {
    list(
      spec = x, mu = mu, sigma_var_x = sigma_var_x,
      clusters = clusters, point_indices = point_indices,
      model_coefs = model_coefs
    )
  }
}
