#' Detect ringing artifact constellations
#'
#' Identifies clusters that are likely ringing artifacts in mass spectrometry
#' data. Ringing appears as a high-SNR core surrounded by symmetric lower-SNR
#' neighbours within a configurable ppm window.
#'
#' The function first summarises per-cluster means, then for each candidate
#' core (high-log SNR cluster), it checks:
#' \enumerate{
#'   \item Does the core exceed the log SNR quantile and absolute thresholds?
#'   \item Are there enough neighbours within the ppm window?
#'   \item Is a sufficient proportion of neighbours lower in log SNR by at least
#'         \code{log_snr_diff_threshold}?
#'   \item (If \code{check_symmetry = TRUE}) Do neighbours appear on both sides
#'         of the core, or is the m/z standard deviation of neighbours large
#'         relative to the expected cluster width?
#' }
#'
#' @param clustered_features Numeric matrix or data.table with columns
#'   \code{mz}, \code{log_snr}, and \code{clusters}.
#' @param high_log_snr_quantile_thresh Numeric in (0,1): quantile of per-cluster
#'   mean log SNR above which a cluster is a core candidate.
#' @param min_abs_log_snr Numeric: minimum absolute log(SNR) for a core candidate.
#' @param neighborhood_ppm Numeric: half-width of the neighbourhood in ppm. Widened by
#'   \code{wide_core_factor} for cores above \code{wide_core_log_snr}, so the default 200
#'   becomes 300 ppm for a core whose log SNR exceeds 7.
#' @param min_neighbors Integer: minimum number of neighbours to flag a core.
#' @param log_snr_diff_threshold Numeric: minimum log(SNR) difference between
#'   core and each neighbour.
#' @param neighbor_log_snr_proportion Numeric in (0,1): minimum proportion of
#'   neighbours that must be lower by \code{log_snr_diff_threshold}.
#' @param check_symmetry Logical: whether to apply the symmetry/spread test.
#' @param relative_mz_sd_factor Numeric: multiplier on the expected cluster
#'   width for the spread test.
#' @param wide_core_log_snr Numeric: log SNR above which a core is treated as very
#'   intense and its neighbourhood widened. Default 7.
#' @param wide_core_factor Numeric: multiplier applied to \code{neighborhood_ppm} for
#'   cores above \code{wide_core_log_snr}. Default 1.5. Widening catches the full
#'   skirt of an intense parent but can also sweep in a genuine co-located peak, so
#'   lower it when real peaks sit within a few hundred ppm of abundant ones.
#' @param ... Further arguments forwarded to \code{\link{initialize_var_coefs_fast}},
#'   which this function calls for the symmetry check's variance estimate. Threaded so a
#'   name such as \code{clus_ppm_thresh} means the same thing wherever the variance is
#'   estimated, rather than only at the top-level call.
#' @param var_percentile Numeric: percentile of the per-window relative standard
#'   deviation distribution taken as the variance-model coefficient, passed to
#'   \code{\link{initialize_var_coefs_fast}}. Default 95.
#' @param coef_log_snr_thresh Numeric: log SNR floor used when estimating the model
#'   coefficients for the spread test. Default \code{1.1 * log(1.5)}.
#' @param collapse_clusters Logical: whether to aggregate data by taking the 
#'   mean mz and log snr by cluster (default is TRUE)
#' @return A data.table with columns \code{clusters}, \code{mz}, \code{log_snr},
#'   and \code{is_ringing} (0 = clean, 1 = ringing neighbour, 2 = ringing core).
#' @export
detect_ringing <- function(clustered_features,
                                          high_log_snr_quantile_thresh = 0.7,
                                          min_abs_log_snr = 5,
                                          neighborhood_ppm = 200,
                                          min_neighbors = 2,
                                          log_snr_diff_threshold = 1.6,
                                          neighbor_log_snr_proportion = 0.5,
                                          check_symmetry = TRUE,
                                          relative_mz_sd_factor = 2,
                                          collapse_clusters = TRUE,
                                          wide_core_log_snr = 7,
                                          wide_core_factor = 1.5,
                                          coef_log_snr_thresh = 1.1 * log(1.5),
                                          var_percentile = 95,
                                          ...) {

  cf <- data.table::as.data.table(clustered_features)
  if (!all(c("mz", "log_snr", "clusters") %in% names(cf))) {
    stop("clustered_features must have columns: mz, log_snr, clusters")
  }

  # Estimate model variance for the symmetry check
  cf_mat <- as.matrix(cf[, .(mz, log_snr)])
  model_coefs <- tryCatch(
    do.call(initialize_var_coefs_fast,
            with_dots(list(cf_mat, clus_log_snr_thresh = coef_log_snr_thresh,
                           percentile = var_percentile),
                      list(...), initialize_var_coefs_fast)),
    warning = function(w) c(NA_real_, NA_real_),
    error = function(e) c(NA_real_, NA_real_)
  )
  
  if (collapse_clusters) {
    # Summarise per-cluster
    summarized <- cf[, .(mz = weighted.mean(mz, log_snr), log_snr = mean(log_snr)), by = clusters]
    data.table::setorder(summarized, -log_snr)
    summarized[, is_ringing := 0L]
  
    log_snr_limit <- quantile(summarized$log_snr, high_log_snr_quantile_thresh, na.rm = TRUE)
    candidate_indices <- which(summarized$log_snr >= log_snr_limit &
                                 summarized$log_snr >= min_abs_log_snr)
  
    flagged_clusters <- integer(0)
    ringing_cores <- integer(0)
  
    for (idx in candidate_indices) {
      core <- summarized[idx]
      if (core$clusters %in% flagged_clusters) next
  
      # Widen search for very high SNR cores
      eff_ppm <- if (core$log_snr > wide_core_log_snr) neighborhood_ppm * wide_core_factor else neighborhood_ppm
      mz_delta <- core$mz * eff_ppm / 1e6
  
      neighbor_idx <- summarized[
        mz >= (core$mz - mz_delta) & mz < (core$mz + mz_delta),
        which = TRUE
      ]
      neighbor_idx <- setdiff(neighbor_idx, idx)
      if (length(neighbor_idx) < min_neighbors) next
  
      neighbors <- summarized[neighbor_idx]
  
      # Check proportion of neighbours with sufficient log SNR drop
      prop_lower <- sum((core$log_snr - neighbors$log_snr) > log_snr_diff_threshold) / length(neighbor_idx)
      if (prop_lower < neighbor_log_snr_proportion) next
  
      is_artifact <- FALSE
      if (check_symmetry) {
        has_symmetry <- (nrow(neighbors[mz < core$mz]) >= 1 &&
                           nrow(neighbors[mz > core$mz]) >= 1)
        sd_rel_mz <- sd(neighbors$mz - core$mz, na.rm = TRUE)
  
        if (has_symmetry ||
            (!is.na(sd_rel_mz) && !is.na(model_coefs[1]) &&
             sd_rel_mz > (relative_mz_sd_factor * core$mz * model_coefs[1]))) {
          is_artifact <- TRUE
        }
      } else {
        is_artifact <- TRUE
      }
  
      if (is_artifact) {
        flagged_clusters <- c(flagged_clusters, neighbors$clusters)
        ringing_cores <- c(ringing_cores, core$clusters)
      }
    }
  
    summarized[clusters %in% unique(flagged_clusters), is_ringing := 1L]
    summarized[clusters %in% unique(ringing_cores), is_ringing := 2L]
    summarized[]
  } else if (!(collapse_clusters)) {
    summarized <- data.table::copy(cf)
    data.table::setorder(summarized, -log_snr)
    summarized[, is_ringing := 0L]
    log_snr_limit <- quantile(summarized$log_snr, high_log_snr_quantile_thresh, na.rm = TRUE)
    candidate_indices <- which(summarized$log_snr >= log_snr_limit &
                                 summarized$log_snr >= min_abs_log_snr)
    candidate_indices <- unique(summarized$clusters[candidate_indices])
    flagged_clusters <- integer(0)
    ringing_cores <- integer(0)
    
    for (idx in candidate_indices) {
      core <- summarized[clusters == idx]
      if (unique(core$clusters) %in% flagged_clusters) next
      
      # Widen search for very high log SNR cores
      eff_ppm <- if (max(core$log_snr > wide_core_log_snr)) neighborhood_ppm * wide_core_factor else neighborhood_ppm
      mz_delta <- mean(core$mz) * eff_ppm / 1e6
      
      neighbor_idx <- summarized[mz >= (mean(core$mz) - mz_delta) & mz < (mean(core$mz) + mz_delta),
                                 which = TRUE]
      
      feat_idx <- which(summarized$clusters == idx)
      feat_idx <- feat_idx[which.max(summarized$log_snr[feat_idx])]
      neighbor_idx <- setdiff(neighbor_idx, feat_idx)
      if (length(neighbor_idx) < min_neighbors) next
      
      neighbors <- summarized[neighbor_idx]
      
      # Check proportion of neighbours with sufficient log SNR drop
      prop_lower <- sum((max(core$log_snr) - neighbors$log_snr) > log_snr_diff_threshold) / length(neighbor_idx)
      if (prop_lower < neighbor_log_snr_proportion) next
      
      is_artifact <- FALSE
      if (check_symmetry) {
        has_symmetry <- (nrow(neighbors[mz < mean(core$mz)]) >= 1 &&
                           nrow(neighbors[mz > mean(core$mz)]) >= 1)
        sd_rel_mz <- sd(neighbors$mz - mean(core$mz), na.rm = TRUE)
        
        if (has_symmetry ||
            (!is.na(sd_rel_mz) && !is.na(model_coefs[1]) &&
             sd_rel_mz > (relative_mz_sd_factor * mean(core$mz) * model_coefs[1]))) {
          is_artifact <- TRUE
        }
      } else {
        is_artifact <- TRUE
      }
      
      if (is_artifact) {
        flagged_clusters <- c(flagged_clusters, unique(neighbors$clusters))
        ringing_cores <- c(ringing_cores, unique(core$clusters))
      }
    }
    
    summarized[clusters %in% unique(flagged_clusters), is_ringing := 1L]
    summarized[clusters %in% unique(ringing_cores), is_ringing := 2L]
    summarized[]
  } else {
    stop("Please choose whether you would like to aggregate clusters pre-ringing detection or leave them unaggregated.")
  }
}
