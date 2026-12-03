#' Run GMM clustering across sliding m/z windows
#'
#' Divides the data into overlapping windows along the m/z axis and runs
#' \code{\link{model.fit_fast}} within each window. Only clusters whose
#' centres fall in the middle portion of each window are assigned final
#' cluster IDs, avoiding edge artefacts. Supports 1D (m/z only) and
#' 2D (m/z + log SNR) modes.
#'
#' @param data_matrix Numeric matrix: 1 column (m/z) for 1D mode,
#'   2 columns (m/z, log SNR) for 2D mode. Can also be a numeric vector
#'   for 1D mode.
#' @param model_coefs Numeric vector from \code{\link{initialize_var_coefs_fast}}.
#'   Length 1 for 1D, length 2 for 2D.
#' @param sigma_multiplier Numeric vector: variance scaling factors.
#'   Length 1 for 1D, length 2 for 2D.
#' @param mz_penalty Numeric: penalty weight for the m/z axis.
#' @param window_size Numeric: width of the sliding window in m/z units (default 0.2).
#' @param n_dist Integer: number of nearest pairs per iteration.
#' @param metric Character: Default is "BIC". Other options are "AIC" and "AICc".
#' @return A named list:
#'   \describe{
#'     \item{mz}{Numeric vector of m/z values (same order as input).}
#'     \item{log_snr}{Numeric vector of log(SNR) values (2D only).}
#'     \item{clusters}{Integer vector of cluster assignments.}
#'   }
#' @export
run_windowed_gmm <- function(data_matrix,
                             model_coefs,
                             sigma_multiplier = c(1, 1),
                             mz_penalty = NULL,
                             window_size = 0.2,
                             n_dist = 10,
                             metric = "BIC") {
  if (!is.matrix(data_matrix)) data_matrix <- as.matrix(data_matrix)
  ndim <- ncol(data_matrix)
  n <- nrow(data_matrix)
  # Resolve the m/z penalty if not supplied. cluster_scan_windows always
  # passes an explicit value, so this only affects direct callers; a NULL
  # penalty previously propagated into find_cluster_indices_windowed as
  # `mz * NULL` (length 0) and crashed the merge loop.
  if (is.null(mz_penalty)) {
    mz_penalty <- if (ndim == 2L) model_coefs[2] / model_coefs[1] else 1
  }
  empty_result <- if (ndim == 1L) {
    list(mz = numeric(0), clusters = integer(0))
  } else {
    list(mz = numeric(0), log_snr = numeric(0), clusters = integer(0))
  }
  if (n == 0) return(empty_result)
  make_result <- function(mz_vec, clus_vec) {
    if (ndim == 1L) list(mz = mz_vec, clusters = clus_vec)
    else list(mz = mz_vec, log_snr = as.numeric(data_matrix[, 2]),
              clusters = clus_vec)
  }
  if (n == 1L) return(make_result(data_matrix[1, 1], 1L))
  if (n == 2L) return(make_result(data_matrix[, 1], c(1L, 2L)))
  ord <- order(data_matrix[, 1])
  r <- data_matrix[ord, , drop = FALSE]
  r_mz <- r[, 1]
  min_mz <- round(min(r_mz))
  max_mz <- round(max(r_mz))
  windows <- seq(min_mz - window_size, max_mz + window_size, window_size)
  if (length(windows) < 4) {
    fit <- model.fit_fast(x = r, model_coefs = model_coefs,
                          sigma_multiplier = sigma_multiplier,
                          mz_penalty = mz_penalty, n_dist = n_dist, metric = metric)
    ind <- which.min(fit$criterion_values)
    clus <- fit$store_cluster_assignments[[ind]]
    result_clusters <- integer(n)
    result_clusters[ord] <- clus
    return(make_result(as.numeric(data_matrix[, 1]), result_clusters))
  }
  clusters <- integer(n)
  cluster_number <- 0L
  start <- 1L
  end <- 1L
  window_limits <- data.frame(
    start = windows[1:(length(windows) - 3)],
    end = windows[4:length(windows)])
  for (i in 1:nrow(window_limits)) {
    xlims <- window_limits[i, ]
    if (start > n) {
      if (clusters[n] == 0L) {
        cluster_number <- cluster_number + 1L
        clusters[n] <- cluster_number
      }
      break
    }
    if (i > (length(windows) - 100) && end == n) {
      cluster_number <- cluster_number + 1L
      clusters[n] <- cluster_number
      break
    }
    new_start <- findInterval(xlims$start, r_mz) + 1L
    new_end <- findInterval(xlims$end, r_mz) + 1L
    if (is.na(new_start) || is.na(new_end)) next
    if (new_start > start) start <- new_start
    if (new_end > end) end <- new_end
    if (end > n + 1L) end <- n + 1L
    window_sz <- end - start
    if (window_sz <= 0L) next
    x <- r[start:(end - 1), , drop = FALSE]
    middle_w <- which(x[, 1] >= windows[i + 1] & x[, 1] < windows[i + 2])
    if (length(middle_w) == 0) next
    if (window_sz == 1L) {
      cluster_number <- cluster_number + 1L
      clusters[start] <- cluster_number
      next
    }
    if (window_sz == 2L) {
      num_clus <- length(middle_w)
      if (num_clus == 1L) {
        cluster_number <- cluster_number + 1L
        clusters[start] <- cluster_number
      } else {
        cluster_number <- cluster_number + 1L
        clusters[start] <- cluster_number
        cluster_number <- cluster_number + 1L
        clusters[end - 1L] <- cluster_number
      }
      if (end == n + 1L && clusters[n] == 0L) {
        cluster_number <- cluster_number + 1L
        clusters[n] <- cluster_number
      }
      next
    }
    fit <- model.fit_fast(
      x = x,
      model_coefs = model_coefs,
      sigma_multiplier = sigma_multiplier,
      mz_penalty = mz_penalty,
      n_dist = n_dist,
      metric = metric)
    ind <- which.min(fit$criterion_values)
    clus <- fit$store_cluster_assignments[[ind]]
    target_clusters <- unique(clus[middle_w])
    if (length(target_clusters) > 0L) {
      new_clusters <- stats::setNames(seq_along(target_clusters) + cluster_number,
                               target_clusters)
      assign_indices <- which(clus %in% target_clusters)
      clusters[start:(end - 1L)][assign_indices] <- new_clusters[as.character(clus[assign_indices])]
      cluster_number <- cluster_number + length(target_clusters)
    }
  }
  unassigned <- which(clusters == 0L)
  if (length(unassigned) > 0) {
    for (ua in unassigned) {
      cluster_number <- cluster_number + 1L
      clusters[ua] <- cluster_number
    }
  }
  result_clusters <- integer(n)
  result_clusters[ord] <- clusters
  make_result(as.numeric(data_matrix[, 1]), result_clusters)
}

#' Run 1D GMM clustering (m/z only)
#'
#' Convenience wrapper around \code{\link{run_windowed_gmm}} for 1D m/z
#' clustering. Accepts a numeric vector of m/z values and returns cluster
#' assignments. Used in Steps 2-3 for global reference building and
#' replicate joining.
#'
#' @param mz_vec Numeric vector of m/z values.
#' @param model_coef_mz Numeric scalar: m/z relative SD coefficient.
#'   If \code{NULL} or \code{NA}, it is estimated from the data via
#'   \code{\link{initialize_var_coefs_fast}}; if that estimate also fails,
#'   \code{fallback_coef_mz} is used and a warning is emitted.
#' @param sigma_multiplier_mz Numeric scalar: m/z variance scaling (default 1).
#' @param mz_penalty Numeric: m/z axis penalty (default 1).
#' @param window_size Numeric: sliding window width in Da (default 0.2).
#' @param n_dist Integer: number of nearest pairs per iteration (default 10).
#' @param metric Character: Default is "BIC". Other options are "AIC" and "AICc".
#' @param fallback_coef_mz Numeric scalar: relative m/z SD used only when the
#'   coefficient cannot be estimated (default 5e-6, i.e. ~5 ppm). Replaces the
#'   previous silent \code{1e-5} substitution.
#' @return A named list:
#'   \describe{
#'     \item{mz}{Numeric vector of m/z values (original order).}
#'     \item{clusters}{Integer vector of cluster assignments.}
#'   }
#' @export
run_windowed_gmm_1d <- function(mz_vec,
                                model_coef_mz = NULL,
                                sigma_multiplier_mz = 1,
                                mz_penalty = 1,
                                window_size = 0.2,
                                n_dist = 10,
                                metric = "BIC",
                                fallback_coef_mz = 5e-6) {
  data_matrix <- matrix(mz_vec, ncol = 1L)
  if (is.null(model_coef_mz) || is.na(model_coef_mz)) {
    model_coef_mz <- suppressWarnings(initialize_var_coefs_fast(data_matrix))
    if (is.na(model_coef_mz)) {
      warning(sprintf(paste("run_windowed_gmm_1d: m/z coefficient could not be",
                            "estimated; using fallback %.2g (~%.1f ppm)."),
                      fallback_coef_mz, fallback_coef_mz * 1e6))
      model_coef_mz <- fallback_coef_mz
    }
  }
  run_windowed_gmm(
    data_matrix = data_matrix,
    model_coefs = model_coef_mz,
    sigma_multiplier = sigma_multiplier_mz,
    mz_penalty = mz_penalty,
    window_size = window_size,
    n_dist = n_dist,
    metric = metric)
}
