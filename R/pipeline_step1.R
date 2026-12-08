#' Run Step 1 (call_peaks): Per-file peak calling
#'
#' \enumerate{
#'   \item Parse the raw CSV into full_scan/sim_window annotated windows.
#'   \item Gaussian model-based clustering via sliding m/z blocks
#'   \item Ringing artifact detection and removal.
#'   \item Final collapse of peaks within ppm tolerance.
#' }
#'
#' @param input_path Character: path to the input CSV file.
#' @param input_data Data frame or data.table object: in-memory dataset
#' @param mz_starts Numeric vector: the instrument acquisition geometry, giving the
#'   starting m/z of each SIM window in acquisition order.
#' @param scan_widths Numeric vector of the same length as \code{mz_starts}: the width of
#'   each SIM window, in the same order. Adjacent windows are normally acquired with a
#'   deliberate overlap so the spectrum can be stitched together without gaps.
#' @param sigma_multiplier Numeric vector of length 2 representing multipliers for the
#'   model standard deviations for likelihood estimation during Gaussian clustering
#' @param var_percentile Numeric: percentile of the per-window relative standard
#'   deviation distribution, passed to
#'   \code{\link{initialize_var_coefs_fast}}. Default 75.
#' @param metric Character information criterion metric for model likelihood evaluation
#'   default BIC, but can also use AIC or AICc.
#' @param min_fraction Numeric between 0 and 1: the scan occurrence filter. Ions that can
#'   be assigned with confidence to a peak recur across the replicate scans of a window, so
#'   a cluster detected in too few of them is removed. Default 0.15; zero disables the
#'   filter. Enabling it retains fewer peaks but ensures their replicability.
#' @param snr_threshold Numeric: minimum SNR applied to the input data points before
#'   clustering. Default 0, which disables it. Note that \code{initialize_var_coefs_fast}
#'   still fits the standard deviation model on the unfiltered data, so the standard
#'   deviation values are unchanged by this threshold.
#' @param collapse_ppm Numeric: mass tolerance in ppm for the final collapse, which merges
#'   cluster centres still within it after clustering and ringing removal. This reconciles
#'   features offset in lnSNR that correspond to the same m/z feature. Default 5; 0
#'   bypasses the collapse. Collapsing applies only in Step 1, where clustering is in two
#'   dimensions (m/z and lnSNR) rather than one.
#' @param enable_ringing_filter Logical: if TRUE (default), run \code{detect_ringing}
#'   before the final collapse and discard the flagged satellite peaks, retaining their
#'   parents. If FALSE, skip the filter.
#'   entirely; per-cluster aggregation is retained so downstream collapse works as usual.
#' @param coef_mode Character: one of "per_window" (default), "per_file" or "user".
#'   "per_file" estimates variance coefficients once from the full dataset and uses them everywhere.
#'   "per_window" estimates coefficients independently for each (full_scan, sim_window) subset (and for each 
#'   overlap region in Phase 2), falling back to the global estimate if subset-level estimation fails.
#'   "user" uses the user-supplied \code{model_coefs} for all clustering.
#' @param model_coefs Numeric length-2 vector \code{c(mz_coef, log_snr_coef)}.
#'   Required when \code{coef_mode == "user"}, ignored otherwise (with a warning).
#' @param output_path Character: path for the output RDS file. If \code{NULL},
#'   derived from \code{input_path} by appending \code{"_processed.RDS"}.
#' @param fallback_coefs Numeric length-2: model coefficients used when estimation from
#'   the data fails, c(relative m/z SD, log SNR SD). Default c(1e-6, 0.35). These decide
#'   the clustering width whenever estimation fails, so they are worth setting for a new
#'   instrument rather than inheriting.
#' @param plot_normality_qq Logical: write a Q-Q plot of within-bin m/z and log SNR
#'   against the normal. Default FALSE. The variance model treats repeated measurements of
#'   one ion as normal in m/z and log-normal in SNR; this reports whether the supplied data
#'   does. Bins are selected as \code{\link{initialize_var_coefs_fast}} selects them, and
#'   standardised by their own mean and standard deviation, so the plot describes the data
#'   rather than the fitted model.
#' @param qq_plot_file Character: where that plot is written. Default "qq_plot.png".
#' @param clus_log_snr_base Numeric: base of the log SNR floor used for coefficient
#'   estimation; the floor is \code{clus_log_snr_thresh_factor * log(clus_log_snr_base)}.
#'   Default 3.
#' @param max_uniq_points_thresh Integer or NULL: the largest number of points a window
#'   may hold and still be used to estimate the model coefficients. NULL (default)
#'   derives it from the acquisition geometry via \code{\link{auto_max_uniq_points}}.
#' @param interval_size,window_size,n_dist,min_uniq_points_thresh,clus_log_snr_thresh_factor,mz_penalty
#'   Gaussian model-based clustering parameters (see \code{cluster_scan_windows}).
#' @param high_log_snr_quantile_thresh,min_abs_log_snr,neighborhood_ppm,min_neighbors,log_snr_diff_threshold,neighbor_log_snr_proportion,relative_mz_sd_factor
#'   Ringing-filter parameters (see \code{detect_ringing}).
#' @param checkpoint_dir Character or \code{NULL}: directory for checkpoint files.
#'   If \code{NULL}, no checkpointing is performed.
#' @param return_intermediates Logical: If TRUE return intermediate results for diagnostics
#' @param ... Further arguments passed to the internals this step calls:
#'   \code{\link{cluster_scan_windows}}, \code{\link{detect_ringing}},
#'   \code{\link{initialize_var_coefs_fast}} and \code{\link{collapse_peaks}}.
#' @return A list with:
#'   \describe{
#'     \item{mz}{Numeric vector of collapsed m/z values.}
#'     \item{log_snr}{Numeric vector of summed log SNR values.}
#'     \item{obs}{Integer vector of observation counts per feature.}
#'     \item{n_snr_filtered}{Integer: number of raw points removed by the
#'          \code{snr_threshold} filter.}
#'     \item{n_fraction_filtered}{Integer: number of Gaussian clusters removed by the \code{min_fraction} filter.}
#'     \item{n_ringing_removed}{Integer: number of clusters flagged as ringing.}
#'     \item{n_clusters_pre_filter}{Integer: total clusters before ringing removal.}
#'     \item{n_peaks_raw}{Integer: number of peaks in the raw input.}
#'   }
#' @export
call_peaks <- function(input_path = NULL,
                       input_data = NULL,
                       mz_starts,
                       scan_widths,
                       sigma_multiplier = c(1, 1),
                       metric = "BIC",
                       min_fraction = 0.15,
                       snr_threshold = 0,
                       collapse_ppm = 5,
                       var_percentile = 75,
                       enable_ringing_filter = TRUE,
                       coef_mode = "per_window",
                       model_coefs = NULL,
                       # Gaussian model-based clustering (see cluster_scan_windows)
                       interval_size = 0.05,
                       window_size = 0.2,
                       n_dist = 10,
                       min_uniq_points_thresh = 2,
                       max_uniq_points_thresh = NULL,
                       fallback_coefs = c(1e-6, 0.35),
                       clus_log_snr_base = 3,
                       clus_log_snr_thresh_factor = 1.1,
                       plot_normality_qq = FALSE,
                       qq_plot_file = "qq_plot.png",
                       mz_penalty = NULL,
                       # Ringing filter (see detect_ringing)
                       high_log_snr_quantile_thresh = 0.7,
                       min_abs_log_snr = 5,
                       neighborhood_ppm = 200,
                       min_neighbors = 2,
                       log_snr_diff_threshold = 1.6,
                       neighbor_log_snr_proportion = 0.5,
                       relative_mz_sd_factor = 2,
                       output_path = NULL,
                       checkpoint_dir = NULL,
                       return_intermediates = FALSE,
                       ...) {

  if (is.null(input_path) && is.null(input_data)) {
    stop("Provide exactly one of input_path or input_data.")
  }
  if (!is.null(input_path) && !is.null(input_data)) {
    stop("Provide exactly one of input_path or input_data, not both.")
  }
  if (missing(mz_starts) || missing(scan_widths)) {
    stop("mz_starts and scan_widths are required")
  }
  if (length(mz_starts) != length(scan_widths)) {
    stop("mz_starts and scan_widths must be of the same length")
  }
  # Resolve the legacy spelling here, not only in cluster_scan_windows(): the branch below
  # routes on this value, so an unresolved "global" takes the per-window path instead of the
  # whole-file fit it asks for.
  coef_mode <- resolve_coef_mode(coef_mode)
  if (!is.numeric(snr_threshold) || snr_threshold < 0 || length(snr_threshold) != 1) stop("snr_threshold must be a non-negative number.")
  if (!is.numeric(collapse_ppm) || collapse_ppm < 0) stop("collapse_ppm must be a non-negative number (default: 5).")
  if (!is.numeric(var_percentile) || length(var_percentile) != 1L ||
      var_percentile <= 0 || var_percentile > 100)
    stop("var_percentile must be a single number in (0, 100] (default: 95).")
  
  # Checkpointing needs a file basename from input_path
  if (!is.null(checkpoint_dir) && is.null(input_path)) {
    warning("checkpoint_dir ignored: checkpointing requires input_path.")
    checkpoint_dir <- NULL
  }


  ###############################################################################
  # Step A: Read and annotate spectrum 
  ###############################################################################
  log_message("Step 1A: Reading and annotating spectrum windows", step = "Step 1")
  if (!is.null(input_path)) {
    if (!file.exists(input_path)) stop("Input file not found: ", input_path)
    dat <- fread(input_path)
  } else {
    dat <- copy(as.data.table(input_data))
  }
  setnames(dat, tolower(names(dat)))

  # Check for mistyped parameter arguments
  dots <- list(...)
  check_dots(dots,
             targets = list(cluster_scan_windows, detect_ringing,
                            initialize_var_coefs_fast, collapse_peaks),
             reserved = c("dat", "x", "clustered_features", "mz", "log_snr",
                          "mz_starts", "scan_widths", "collapse_clusters",
                          "init_interval_size", "init_min_uniq", "init_max_uniq",
                          "init_clus_log_snr_thresh", "default_model_coefs",
                          "interval_size", "min_uniq_points_thresh",
                          "max_uniq_points_thresh", "clus_log_snr_thresh",
                          "percentile", "ppm",
                          names(formals(call_peaks))),
             call_name = "call_peaks()")

  n_peaks_raw <- nrow(dat)
  log_message(paste("  Raw peaks:", n_peaks_raw), step = "Step 1")

  if (isTRUE(plot_normality_qq)) {
    # the two the user can only reach through ... fall back to the selector's own defaults
    n_qq <- qq_normality_plot(dat, file = qq_plot_file,
                              interval_size = interval_size,
                              min_uniq_points_thresh = min_uniq_points_thresh,
                              max_uniq_points_thresh = max_uniq_points_thresh %||% 25,
                              clus_ppm_thresh = dots$clus_ppm_thresh %||% 10,
                              clus_log_snr_thresh = clus_log_snr_thresh_factor *
                                log(clus_log_snr_base),
                              edge_margin_divisor = dots$edge_margin_divisor %||% 10)
    if (n_qq > 0)
      log_message(paste0("  Normality Q-Q plot: ", n_qq, " points from repeatedly measured ",
                         "ions -> ", qq_plot_file), step = "Step 1")
  }

  # Annotate with full_scan and sim_window metadata
  dat <- spectrum_to_windows(dat,
                              mz_starts = mz_starts,
                              scan_widths = scan_widths)

  # Compute log(SNR) and filter to positive
  dat[, log_snr := pmax(log(snr), 1e-10)]

  ###############################################################################
  # Step B: Gaussian model-based clustering
  ###############################################################################
  checkpoint_path_b <- NULL
  if (!is.null(checkpoint_dir)) {
    checkpoint_path_b <- file.path(checkpoint_dir,
                                    paste0(tools::file_path_sans_ext(basename(input_path)),
                                           "_ckpt_gmm.RDS"))
    existing <- load_checkpoint(checkpoint_path_b)
    if (!is.null(existing)) {
      log_message("  Resuming from checkpoint", step = "Step 1")
      gmm_result <- existing
    }
  }

  if (is.null(max_uniq_points_thresh)) {
    max_uniq_points_thresh <- auto_max_uniq_points(dat)
    log_message(paste0("max_uniq_points_thresh derived from the acquisition: ",
                       max_uniq_points_thresh), step = "Step 1", level = "INFO")
  }

  if (!exists("gmm_result", inherits = FALSE)) {
    # Estimate coefficients based on coef_mode
    coefs_for_cluster <- NULL
    cluster_coef_mode <- NULL
    
    if (coef_mode == "user") {
      if (is.null(model_coefs) || length(model_coefs) != 2L) {
        stop("coef_mode = 'user' requires model_coefs (length-2 numeric vector)")
      }
      coefs_for_cluster <- model_coefs
      cluster_coef_mode <- "user"
      log_message(paste("Coefficient mode: user-supplied = c(",
                        paste(round(model_coefs, 8), collapse = ", "), ")"),
                  step = "Step 1", level = "INFO")
    } else {
      global_coefs <- tryCatch(
        suppressWarnings(do.call(initialize_var_coefs_fast, with_dots(list(
          x = as.matrix(dat[, .(mz, log_snr)]),
          interval_size = interval_size,
          min_uniq_points_thresh = min_uniq_points_thresh,
          max_uniq_points_thresh = max_uniq_points_thresh,
          clus_log_snr_thresh = clus_log_snr_thresh_factor * log(clus_log_snr_base),
          percentile = var_percentile),
          dots, initialize_var_coefs_fast))),
        error = function(e) c(NA_real_, NA_real_))
      
      if (any(is.na(global_coefs))) {
        log_message(paste0("Global coefficient estimation failed; falling back to c(",
                          paste(signif(fallback_coefs, 6), collapse = ", "), ")"),
                    step = "Step 1", level = "WARN")
        global_coefs <- fallback_coefs
      }
      
      coefs_for_cluster <- global_coefs
      if (coef_mode == "per_file") {
        cluster_coef_mode <- "user"
        log_message(paste0("Coefficient mode: global (estimated from full unfiltered dataset) = c(",
                          paste(round(global_coefs, 8), collapse = ", "), ")"),
                    step = "Step 1", level = "INFO")
      } else {
        cluster_coef_mode <- "per_window"
        log_message(paste0("Coefficient mode: per-subset (fallback = global on full unfiltered dataset = c(",
                          paste(round(global_coefs, 8), collapse = ", "), "))"),
                    step = "Step 1", level = "INFO")
      }
    }
    
    n_snr_filtered <- 0L
    if (snr_threshold > 0) {
      n_before <- nrow(dat)
      dat <- dat[snr >= snr_threshold]
      n_snr_filtered <- n_before - nrow(dat)
      log_message(paste("Pre-filtering data based on SNR threshold (>=", snr_threshold, "):",
                        n_snr_filtered, "points removed,",
                        nrow(dat), "points remaining for clustering"),
                  step = "Step 1")
    }
    
    log_message("Step 1B: Scan-aware Gaussian clustering", step = "Step 1")
    gmm_result <- do.call(cluster_scan_windows, c(with_dots(list(
      dat = dat,
      mz_starts = mz_starts,
      scan_widths = scan_widths,
      coef_mode = cluster_coef_mode,
      model_coefs = coefs_for_cluster,
      sigma_multiplier = sigma_multiplier,
      mz_penalty = mz_penalty,
      window_size = window_size,
      n_dist = n_dist,
      init_interval_size = interval_size,
      init_min_uniq = min_uniq_points_thresh,
      init_max_uniq = max_uniq_points_thresh,
      init_clus_log_snr_thresh = clus_log_snr_thresh_factor * log(clus_log_snr_base), 
      metric = metric,
      var_percentile = var_percentile),
      dots, cluster_scan_windows),
      # names belonging to the nested initialize_var_coefs_fast call, which
      # cluster_scan_windows forwards through its own ...
      dots_for(dots, initialize_var_coefs_fast)))
    
    log_message(paste("Clusters found:", uniqueN(gmm_result$clusters)),
                step = "Step 1")

    if (!is.null(checkpoint_path_b)) {
      save_checkpoint(gmm_result, checkpoint_path_b, "step1_gmm")
    }
  }
  
  ###############################################################################
  # Step C: replicate_scan min_fraction filtering
  ###############################################################################
  n_fraction_filtered <- 0L
  if (min_fraction > 0) {
    log_message("Step 1C: replicate_scan min_fraction filter", step = "Step 1")
    dat[, cluster := gmm_result$clusters]
    ff <- filter_by_replicate_scan_fraction(dat, cluster_col = "cluster",
                                         min_fraction = min_fraction)
    keep <- gmm_result$clusters %in% ff$keep_clusters
    kept <- list(mz = gmm_result$mz[keep],
                 log_snr = gmm_result$log_snr[keep],
                 clusters = gmm_result$clusters[keep])
    # the coefficient attributes describe the fit, not the rows, so they survive the subset
    for (a in c("coef_mode", "global_coefs", "user_coefs"))
      attr(kept, a) <- attr(gmm_result, a)
    gmm_result <- kept
    n_fraction_filtered <- ff$n_removed
    log_message(paste("Removed", ff$n_removed, "of", ff$n_total,
                      "clusters (min_fraction =", min_fraction, ")"),
                step = "Step 1")
  }
  
  ###############################################################################
  # Step D: Ringing detection and removal of artifact peaks
  ###############################################################################
  if (enable_ringing_filter) {
    log_message("Step 1D: Ringing detection & removal of artifactual peaks", step = "Step 1")
    
    r_final <- cbind(mz = gmm_result$mz, log_snr = gmm_result$log_snr,
                     clusters = gmm_result$clusters)
    
    ring_res <- do.call(detect_ringing, c(with_dots(list(
      clustered_features = r_final,
      high_log_snr_quantile_thresh = high_log_snr_quantile_thresh,
      min_abs_log_snr = min_abs_log_snr,
      neighborhood_ppm = neighborhood_ppm,
      min_neighbors = min_neighbors,
      log_snr_diff_threshold = log_snr_diff_threshold,
      neighbor_log_snr_proportion = neighbor_log_snr_proportion,
      check_symmetry = TRUE,
      relative_mz_sd_factor = relative_mz_sd_factor,
      var_percentile = var_percentile),
      dots, detect_ringing),
      dots_for(dots, initialize_var_coefs_fast)))
    
    n_clusters_pre_filter <- nrow(ring_res)
    n_ringing <- sum(ring_res$is_ringing == 1)
    log_message(paste("  Ringing clusters removed:", n_ringing,
                      "of", n_clusters_pre_filter), step = "Step 1")
    
    clean <- ring_res[is_ringing != 1, .(mz, log_snr)]
  } else {
    log_message("Step 1D: Ringing filter DISABLED -- proceeding to collapse step",
                step = "Step 1", level = "INFO")
    clean_dt <- data.table(mz = gmm_result$mz,
                                       log_snr = gmm_result$log_snr,
                                       clusters = gmm_result$clusters)
    clean_dt <- clean_dt[, .(mz = weighted.mean(mz, log_snr), log_snr = mean(log_snr)), by = clusters]
    
    n_clusters_pre_filter <- nrow(clean_dt)
    n_ringing <- 0L
    ring_res <- NULL
    clean <- clean_dt[, .(mz, log_snr)]
  }
  setorder(clean, mz)

  ###############################################################################
  # Step E: Final collapse
  ###############################################################################
  log_message("Step 1E: Final collapse", step = "Step 1")

  if (collapse_ppm == 0) {
    res_collapsed <- clean
  } else {
    res_collapsed <- do.call(collapse_peaks, with_dots(list(mz = clean$mz,
                                                            log_snr = clean$log_snr,
                                                            ppm = collapse_ppm),
                                                       dots, collapse_peaks))
  }
  log_message(paste("Final features:", length(res_collapsed$mz)), step = "Step 1")

  ###############################################################################
  # Save output
  ###############################################################################
  output <- list(
    mz = res_collapsed$mz,
    log_snr = res_collapsed$log_snr,
    obs = res_collapsed$obs,
    n_snr_filtered = n_snr_filtered,
    n_fraction_filtered = n_fraction_filtered,
    ringing_filter_on = enable_ringing_filter,
    n_ringing_removed = n_ringing,
    n_clusters_pre_filter = n_clusters_pre_filter,
    # n_log_snr_filtered = n_pre_log_snr_filter - length(res_collapsed$mz),
    n_peaks_raw = n_peaks_raw)

  if (!is.null(output_path)) {
    saveRDS(output, output_path)
    log_message(paste("Saved:", output_path), step = "Step 1")
  } else {
    log_message("No output_path supplied; returning result without saving.",
                step = "Step 1")
  }

  # Clean up checkpoint if everything succeeded
  if (!is.null(checkpoint_path_b) && file.exists(checkpoint_path_b)) {
    file.remove(checkpoint_path_b)
  }
  
  if (return_intermediates) {
    return(list(raw = dat,
                gmm = gmm_result,
                ringing = ring_res,
                final = res_collapsed,
                coefs = attr(gmm_result, "global_coefs") %||% attr(gmm_result, "user_coefs"),
                coef_mode = attr(gmm_result, "coef_mode"),
                output = output))
  }
  output
}

# NULL-coalescing operator (not exported)
