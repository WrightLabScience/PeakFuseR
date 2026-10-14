#' Scan-aware windowed GMM clustering
#'
#' Each (full_scan, instrument window) subset is clustered independently via
#' \code{\link{run_windowed_gmm}}, then overlap regions between adjacent
#' windows are re-clustered to reconcile duplicates.
#'
#' @section Variance Coefficient Estimation: If \code{coef_mode == "per_window"},
#' For each (full_scan, sim_window) subset, the function estimates variance model
#' coefficients via \code{\link{initialize_var_coefs_fast}} directly from
#' that subset's data. This is important because mass spectrometer resolution
#' varies across the m/z range, so the relative m/z variance of real peaks
#' differs between low-m/z and high-m/z instrument windows. If a subset is
#' too sparse for estimation, a global fallback (estimated from the full
#' dataset) is used instead.
#'
#' @section Algorithm:
#' \enumerate{
#'   \item Estimate a global fallback for the variance model coefficients from
#'     the full dataset (only applies when \code{coef_mode != "user"}.
#'   \item Segment data into (full_scan, sim_window) subsets using the \code{full_scan}
#'     and \code{sim_window} columns produced by \code{\link{spectrum_to_windows}}.
#'   \item For each subset, estimate variance coefficients from that subset's
#'     data (falling back to the global estimate if the subset is too sparse).
#'   \item Run \code{\link{run_windowed_gmm}} independently on each subset
#'     using the subset-specific variance model.
#'   \item Assign globally unique cluster IDs across all subsets.
#'   \item Compute overlap boundaries from the instrument geometry.
#'   \item For each overlap region, collect all points whose cluster center
#'     falls within the overlap, estimate variance coefficients from that
#'     region's data, then re-run \code{\link{run_windowed_gmm}} to merge
#'     features that appear in both adjacent windows.
#'   \item Return the reconciled cluster assignments.
#' }
#'
#' @param dat A data.table from \code{\link{spectrum_to_windows}} with at
#'   least columns \code{mz}, \code{log_snr} (or \code{snr}), \code{full_scan},
#'   and \code{sim_window}.
#' @param mz_starts Numeric vector: starting m/z of each acquired window
#'   (same as passed to \code{\link{spectrum_to_windows}}).
#' @param scan_widths Numeric vector: width in Da of each window, same length
#'   as \code{mz_starts}.
#' @param coef_mode Character: one of "per_file" (default), "per_window" or "user"
#' @param model_coefs Numeric vector of length 2. Required when coef_mode = "user";
#'   acts as the whole-file fallback when coef_mode = "per_window"; ignored with warning
#'   when coef_mode == "per_file".
#' @param sigma_multiplier Numeric vector of length 2: variance scaling factors.
#' @param mz_penalty Numeric: penalty weight for the m/z axis.
#' @param window_size Numeric: width of the GMM sliding window in Da (default 0.2).
#' @param n_dist Integer: number of nearest cluster pairs per iteration (default 10).
#' @param init_interval_size Numeric: sim_window width for
#'   \code{\link{initialize_var_coefs_fast}} (default 0.05).
#' @param init_min_uniq Minimum points per sim_window for variance estimation
#'   (default 2).
#' @param init_max_uniq Integer or NULL: point-count ceiling for a window used in
#'   coefficient estimation. NULL (default) derives it from the acquisition geometry
#'   via \code{\link{auto_max_uniq_points}}.
#'   (default 30).
#' @param init_clus_log_snr_thresh Minimum log_SNR for a cluster to be used
#'   in variance estimation (default \code{1.1 * log(2)}).
#' @param default_model_coefs Numeric vector of length 2: hard fallback if
#'   estimation fails on both the subset and the full dataset (default
#'   \code{c(1e-6, 0.35)}).
#' @param var_percentile Numeric: percentile of the per-window relative standard
#'   deviation distribution taken as the variance-model coefficient, passed to
#'   \code{\link{initialize_var_coefs_fast}}. Default 95.
#' @param ... Further arguments forwarded to \code{\link{initialize_var_coefs_fast}},
#'   which this function calls for the global and per-subset variance estimates. These
#'   cannot be reached from \code{\link{call_peaks}} any other way, because the call is
#'   nested one level down.
#' @param metric Character representing the metric used for information criterion
#'   default BIC, but other options are AIC and AICc.
#' @return A data.table with columns \code{mz}, \code{log_snr} (log SNR), and
#'   \code{clusters} (integer cluster assignments), one row per input row.
#' @export
cluster_scan_windows <- function(dat,
                                  mz_starts,
                                  scan_widths,
                                  coef_mode = "per_file",
                                  model_coefs = NULL,
                                  sigma_multiplier = c(1, 1),
                                  mz_penalty = NULL,
                                  window_size = 0.2,
                                  n_dist = 10,
                                  init_interval_size = 0.05,
                                  init_min_uniq = 2,
                                  init_max_uniq = NULL,
                                  init_clus_log_snr_thresh = 1.1 * log(3),
                                  default_model_coefs = c(1e-6, 0.35),
                                  metric = "BIC",
                                  var_percentile = 95,
                                  ...) {

  dat <- data.table::as.data.table(dat)

  # Ensure log_snr column exists
  if (!"log_snr" %in% names(dat) && "snr" %in% names(dat)) {
    dat[, log_snr := pmax(log(snr), 1e-10)]
  }
  stopifnot(all(c("mz", "log_snr", "full_scan", "sim_window", "replicate_scan") %in% names(dat)))

  if (is.null(init_max_uniq)) {
    init_max_uniq <- auto_max_uniq_points(dat)
    log_message(paste0("init_max_uniq derived from the acquisition: ", init_max_uniq),
                step = "Step 1", level = "INFO")
  }

  n <- nrow(dat)
  if (n == 0L) {
    return(data.table::data.table(mz = numeric(0), log_snr = numeric(0),
                                   clusters = integer(0)))
  }

  # Helper function to calculate coefficients of model variance
  coef_mode <- resolve_coef_mode(coef_mode)
  if (coef_mode == "user") {
    if (is.null(model_coefs) || length(model_coefs) != 2L || !is.numeric(model_coefs)) {
      stop("coef_mode = 'user' requires model_coefs to be a length-2 numeric vector.")
    }
  } else if (coef_mode == "per_file" && !is.null(model_coefs)) {
    warning("model_coefs supplied but coef_mode = 'per_file'; model_coefs will be ignored")
    model_coefs <- NULL
  }
  
  # Compute global_coefs once if needed
  global_coefs <- NULL
  if (coef_mode %in% c("per_file", "per_window")) {
    r_full <- as.matrix(dat[, .(mz, log_snr)])
    global_coefs <- tryCatch(
      suppressWarnings(do.call(initialize_var_coefs_fast, with_dots(list(
        x = r_full,
        interval_size = init_interval_size,
        min_uniq_points_thresh = init_min_uniq,
        max_uniq_points_thresh = init_max_uniq,
        clus_log_snr_thresh = init_clus_log_snr_thresh,
        percentile = var_percentile),
        list(...), initialize_var_coefs_fast))),
      error = function(e) c(NA_real_, NA_real_))
    if (any(is.na(global_coefs))) {
      warning("Could not estimate global model coefficients; using defaults: c(",
              paste(default_model_coefs, collapse = ", "), ")")
      global_coefs <- default_model_coefs
    }
  }
  
  log_message(paste0("Coefficient mode: '", coef_mode, "'",
                     if (coef_mode == "user")
                       paste0(" -- user-supplied: c(",
                              paste(round(model_coefs, 8), collapse = ", "), ")")
                     else if (coef_mode == "per_file")
                       paste0(" -- global estimate: c(",
                              paste(round(global_coefs, 8), collapse = ", "), ")")
                     else {
                       actual_fallback <- if (!is.null(model_coefs)) model_coefs else global_coefs
                       paste0(" -- per-subset (fallback: c(",
                              paste(round(actual_fallback, 8), collapse = ", "), ")",
                       if (!is.null(model_coefs)) " [caller-supplied]" else " [global estimate])")
                       }), step = "Step 1", level = "INFO")
  
  # Estimate coefs (only for per-subset)
  estimate_coefs <- function(mat) {
    if (coef_mode == "user") return(model_coefs)
    if (coef_mode == "per_file") return(global_coefs)
    mc <- tryCatch(
      suppressWarnings(do.call(initialize_var_coefs_fast, with_dots(list(
        x = mat,
        interval_size = init_interval_size,
        min_uniq_points_thresh = init_min_uniq,
        max_uniq_points_thresh = init_max_uniq,
        clus_log_snr_thresh = init_clus_log_snr_thresh,
        percentile = var_percentile),
        list(...), initialize_var_coefs_fast))),
      error = function(e) c(NA_real_, NA_real_))
    if (!any(is.na(mc))) {
      log_message(paste("Per-subset (full_scan, sim_window) coefficients: c(",
                        paste(round(mc, 8), collapse = ", "), ")"),
                  step = "Step 1", level = "INFO")
      return(mc)
    }
    fallback <- if (!is.null(model_coefs)) model_coefs else global_coefs
    log_message(paste0("Per-subset (full_scan, sim_window) coefficient estimation failed; using global fallback (",
                       paste(round(fallback, 8), collapse = ", "), ")"),
                step = "Step 1", level = "WARN")
    fallback
  }

  # Resolve mz_penalty once from the coefficients, unless the user
  # supplied one explicitly. Derived globally so every subset and every
  # overlap region uses the same penalty.
  if (is.null(mz_penalty)) {
    coef_for_penalty <- if (coef_mode == "user") model_coefs else global_coefs
    mz_penalty <- coef_for_penalty[2]/coef_for_penalty[1]
  }

  # Preserve original row order via an index column
  dat[, .row_idx := seq_len(.N)]

  ################################################################
  # Phase 1: Cluster each (full_scan, sim_window) subset independently
  ################################################################
  subsets <- split(dat, by = c("full_scan", "sim_window"), drop = TRUE)

  cluster_offset <- 0L
  all_results <- vector("list", length(subsets))

  for (k in seq_along(subsets)) {
    log_message(paste0("Phase 1: Clustering full_scan ", unique(subsets[[k]]$full_scan), " m/z sim_window: ", unique(subsets[[k]]$sim_window)),
                step = "Step 1", level = "INFO")
    sub <- subsets[[k]]
    if (nrow(sub) == 0L) next

    mat <- as.matrix(sub[, .(mz, log_snr)])

    # Estimate variance model from this subset's data
    mc_k <- estimate_coefs(mat)
    mz_penalty_k <- if (coef_mode == "per_window") mc_k[2]/mc_k[1] else mz_penalty

    res <- run_windowed_gmm(data_matrix = mat,
                             model_coefs = mc_k,
                             sigma_multiplier = sigma_multiplier,
                             mz_penalty = mz_penalty_k,
                             window_size = window_size,
                             n_dist = n_dist,
                             metric = metric)

    # Offset cluster IDs to be globally unique
    sub_result <- data.table::data.table(
      .row_idx = sub$.row_idx,
      mz = res$mz,
      log_snr = res$log_snr,
      clusters = res$clusters + cluster_offset)
    cluster_offset <- cluster_offset + max(res$clusters)
    all_results[[k]] <- sub_result
  }

  result <- data.table::rbindlist(all_results)
  data.table::setorder(result, .row_idx)
  
  ################################################################
  # Phase 2: Re-cluster overlap regions 
  ################################################################
  overlaps <- compute_overlap_boundaries(mz_starts = mz_starts,
                                          scan_widths = scan_widths)

  if (nrow(overlaps) > 0) {
    log_message(paste0("Phase 2: Re-clustering overlap regions"), step = "Step 1", level = "INFO")
    # Compute cluster centers for deciding which clusters are "in" an overlap
    cluster_centers <- result[, .(center_mz = weighted_mz_mean(mz, exp(log_snr)),
                                   n_pts = .N),
                               by = clusters]

    for (ov_i in seq_len(nrow(overlaps))) {
      ov_start <- overlaps$start[ov_i]
      ov_end <- overlaps$end[ov_i]

      # Find clusters whose center falls in this overlap
      ov_clusters <- cluster_centers[center_mz >= ov_start &
                                       center_mz <= ov_end]$clusters
      if (length(ov_clusters) < 2L) next

      # Extract all points belonging to those clusters
      ov_rows <- result[clusters %in% ov_clusters]
      if (nrow(ov_rows) < 2L) next

      mat_ov <- as.matrix(ov_rows[, .(mz, log_snr)])

      # Estimate variance model from the overlap region data
      mc_ov <- estimate_coefs(mat_ov)
      mz_penalty_ov <- if (coef_mode == "per_window") mc_ov[2]/mc_ov[1] else mz_penalty

      res_ov <- run_windowed_gmm(data_matrix = mat_ov,
                                  model_coefs = mc_ov,
                                  sigma_multiplier = sigma_multiplier,
                                  mz_penalty = mz_penalty_ov,
                                  window_size = window_size,
                                  n_dist = n_dist,
                                  metric = metric)

      # Assign new globally unique cluster IDs
      new_ids <- res_ov$clusters + cluster_offset
      cluster_offset <- cluster_offset + max(res_ov$clusters)
      result[clusters %in% ov_clusters, clusters := new_ids]
    }
  }
  
  ################################################################
  # Phase 3: Re-number clusters consecutively from 1
  ################################################################
  old_ids <- sort(unique(result$clusters))
  new_map <- data.table::data.table(clusters = old_ids,
                                     new_cluster = seq_along(old_ids))
  result[new_map, clusters := i.new_cluster, on = "clusters"]

  # Clean up and return
  result[, .row_idx := NULL]
  
  attr(result, "coef_mode") <- coef_mode
  attr(result, "global_coefs") <- global_coefs
  attr(result, "user_coefs") <- model_coefs
  result[]
}
