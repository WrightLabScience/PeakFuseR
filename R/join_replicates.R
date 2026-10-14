#' Join N replicate spectra via 1D GMM clustering
#'
#' Pools m/z peaks from N calibrated replicates, clusters them using
#' 1D windowed GMM, tracks which replicates contributed to each cluster,
#' and optionally fits a detection probability model as a function of log SNR.
#'
#' @param mz_list List of numeric vectors: m/z values per replicate (calibrated).
#' @param log_snr_list List of numeric vectors: log SNR values per replicate.
#' @param model_coef_mz Numeric: Used to parameterize SD across m/z for the Gaussian fit
#' @param detection_model Character: \code{"logistic"} fits 5-param model on
#'   K/N vs log SNR; \code{"empirical"} uses raw K/N directly (default \code{"logistic"}).
#' @param window_size Numeric: GMM sliding window width in Da (default 0.2).
#' @param min_detected Integer: minimum number of replicates (K) that must detect a
#'   cluster for it to be emitted as a feature. Default \code{1L} (no filtering,
#'   backward-compatible); Step 3 passes \code{2L} to require reproducibility.
#' @param enable_ringing_filter Logical: Detect ringing in the dataset (default TRUE)
#' @param ringing_min_abs_log_snr Numeric: Log(SNR) values above which to check for ringing candidates (default 5)
#' @param ringing_neighborhood_ppm Numeric: PPM neighborhood of ringing candidates to check, relaxed from
#'  typical utilization of the `detect_ringing()` function because in a global dataset the spread is wider (default 1000)
#' @return A list with:
#'   \describe{
#'     \item{mz}{Numeric: cluster centre m/z values.}
#'     \item{total_log_snr}{Numeric: total log SNR per cluster (sum across replicates).}
#'     \item{prob}{Numeric: detection probability (0-1).}
#'     \item{log_snr}{Numeric: mean log SNR across detecting replicates.}
#'     \item{n_detected}{Integer: K (replicates that detected this feature).}
#'     \item{n_replicates}{Integer: N (total replicates).}
#'   }
#' @export
#' @param min_features_logistic Integer: the logistic detection model is only fitted when
#'   at least this many features are present; below it the empirical model is used.
#'   Default 20.
#' @param logistic_bin_probs Numeric: quantile grid used to bin log SNR when fitting the
#'   detection model. Default \code{seq(0.05, 0.99, 0.05)}.
join_replicates <- function(mz_list, log_snr_list,
                            model_coef_mz = NULL,
                            detection_model = "logistic",
                            window_size = 0.2,
                            min_detected = 1L,
                            enable_ringing_filter = FALSE,
                            ringing_min_abs_log_snr = 5,
                            ringing_neighborhood_ppm = 1000,
                            return_replicate_matrix = FALSE,
                             min_features_logistic = 20L,
                             logistic_bin_probs = seq(0.05, 0.99, 0.05)) {
  n_reps <- length(mz_list)
  stopifnot(length(log_snr_list) == n_reps, n_reps >= 2L)
  
  ##############################
  # Pool all replicates
  ##############################
  all_mz <- unlist(mz_list)
  all_log_snr <- unlist(log_snr_list)
  rep_id <- rep(seq_len(n_reps), lengths(mz_list))
  n_total <- length(all_mz)
  
  ##############################
  # Estimate cross-replicate model_coef_mz
  ##############################
  if (is.null(model_coef_mz)) model_coef_mz <- initialize_var_coefs_cross_sample(all_mz, rep_id)
  
  ##############################
  # 1D GMM clustering
  ##############################
  gmm_result <- run_windowed_gmm_1d(all_mz,
                                    model_coef_mz = model_coef_mz,
                                    window_size   = window_size)
  clusters <- gmm_result$clusters
  
  ##############################
  # Build per-peak data.table
  ##############################
  dt <- data.table::data.table(mz = all_mz,
                               log_snr = all_log_snr,
                               rep_id  = rep_id,
                               cluster = clusters)
  
  ##############################
  # Optional ringing filter
  ##############################
  n_clusters_pre  <- uniqueN(dt$cluster)
  n_clusters_post <- n_clusters_pre
  if (enable_ringing_filter) {
    dt_for_ring <- data.table::copy(dt)
    data.table::setnames(dt_for_ring, "cluster", "clusters")
    dt_for_ring <- dt_for_ring[, .(mz, log_snr, clusters)]
    ring_result <- detect_ringing(
      dt_for_ring,
      min_abs_log_snr  = ringing_min_abs_log_snr,
      neighborhood_ppm = ringing_neighborhood_ppm,
      collapse_clusters = FALSE)
    per_cluster_ring <- ring_result[, .(is_ring = max(is_ringing)),
                                    by = clusters]
    keep_cluster_ids <- per_cluster_ring[is_ring != 1, clusters]
    dt <- dt[cluster %in% keep_cluster_ids]
    n_clusters_post <- length(keep_cluster_ids)
    log_message(paste("  Ringing filter removed",
                      n_clusters_pre - n_clusters_post, "of",
                      n_clusters_pre, "clusters"),
                step = "step3")
  }
  
  ##############################
  # Per-cluster summary
  ##############################
  cluster_summary <- dt[, .(
    mz         = mean(mz),
    total_log_snr  = sum(log_snr),
    n_detected = length(unique(rep_id))
  ), by = cluster]
  data.table::setorder(cluster_summary, mz)
  # Reproducibility filter: keep only clusters detected by >= min_detected replicates.
  if (min_detected > 1L) {
    cluster_summary <- cluster_summary[n_detected >= min_detected]
  }
  n_features <- nrow(cluster_summary)
  
  ##############################
  # Per-replicate log SNR contributions (vectorized)
  ##############################
  rep_log_snrs_dt <- dt[, .(rep_log_snr = sum(log_snr)), by = .(cluster, rep_id)]
  log_snr_dt  <- rep_log_snrs_dt[rep_log_snr > 0,
                             .(log_snr = mean(rep_log_snr)),
                             by = cluster]
  log_snr_out <- log_snr_dt[match(cluster_summary$cluster, cluster), log_snr]
  log_snr_out[is.na(log_snr_out)] <- 0
  
  mz_out <- cluster_summary$mz
  total_log_snr_out <- cluster_summary$total_log_snr
  n_detected <- cluster_summary$n_detected
  frac_detected <- n_detected / n_reps
  
  ##############################
  # Detection probability model
  ##############################
  # Predict detection probability from the MEAN per-replicate log SNR, not the
  # total across replicates: the total is mechanically correlated with the
  # number of detecting replicates (K) and would confound the fit.
  if (detection_model == "logistic" && n_features > min_features_logistic) {
    prob_out <- tryCatch(
      fit_detection_logistic(log_snr_out, frac_detected, n_reps, logistic_bin_probs),
      error = function(e) {
        log_message(paste("  Logistic fit failed, using empirical K/N:",
                          conditionMessage(e)), step = "step3")
        frac_detected
      }
    )
  } else {
    prob_out <- frac_detected
  }
  
  # Per-replicate lnSNR per emitted feature (optional, additive; feature_index is
  # the row position in the emitted, mz-sorted, min_detected-filtered feature list).
  rep_log_snr_out <- NULL
  if (return_replicate_matrix) {
    cs_idx <- data.table::data.table(cluster = cluster_summary$cluster,
                                     feature_index = seq_len(nrow(cluster_summary)))
    rep_log_snr_out <- merge(rep_log_snrs_dt[cluster %in% cluster_summary$cluster],
                             cs_idx, by = "cluster")[, .(feature_index, rep_id, rep_log_snr)]
  }

  list(mz = mz_out,
       rep_log_snr_matrix = rep_log_snr_out,
       total_log_snr = total_log_snr_out,
       prob = prob_out,
       log_snr = log_snr_out,
       n_detected = as.integer(n_detected),
       n_replicates = as.integer(n_reps),
    n_clusters_pre_ring = as.integer(n_clusters_pre),
    n_clusters_post_ring = as.integer(n_clusters_post)
  )
}

# Fit 5-parameter logistic model on K/N vs log SNR
# Uses fraction where ALL N reps detect (≈ p^N), takes Nth root to estimate p
fit_detection_logistic <- function(log_snr, frac_detected, n_reps,
                                   bin_probs = seq(0.05, 0.99, 0.05)) {
  
  breaks <- c(0, quantile(log_snr, bin_probs))
  bins <- .bincode(log_snr, c(breaks, Inf))
  x <- tapply(log_snr, bins, mean)
  all_detected <- as.numeric(frac_detected == 1)
  y <- tapply(all_detected, bins, mean)
  
  prob_fn <- function(p, x) {
    ((1 / (1 + p[1] * x^(-p[2])))^p[3]) / (1 + p[4] * x^(-p[5]))
  }
  sse <- function(p) {
    Y <- prob_fn(p, x)
    sum((y^(1 / n_reps) - Y)^2)
  }
  
  fit <- optim(c(10, 4, 10, 2, 1), sse,
               method = "L-BFGS-B", lower = 0, upper = 1000)

  prob_fn(fit$par, log_snr)
}
