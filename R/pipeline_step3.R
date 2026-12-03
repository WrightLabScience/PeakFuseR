#' Run Step 3: Replicate joining and feature matrix construction
#'
#' Reads the QC CSV from Step 2, joins all passing replicates per strain
#' pair, pools every joined peak (samples and blanks) into a single 1D GMM
#' clustering that assigns each peak to a master feature, and builds a sparse
#' sample-by-feature matrix directly from those assignments.
#'
#' @section Background subtraction:
#' Where blanks are supplied, a feature is kept only if at least one sample's signal is
#' significantly above the background. The two sides are estimated differently.
#'
#' Medium background is present in every blank injection by construction, so a blank
#' reporting no peak has measured a value below the Step 1 cutoff. The background mean is
#' therefore the censored maximum likelihood estimate over all blank injections
#' (\code{\link{fit_censored_normal}}), and the upper bound of its confidence interval is
#' the bar. Where no blank detected the feature there is no evidence against it and no bar
#' is imposed.
#'
#' In a sample, a non-detection is treated as a true absence rather than as a value below
#' the cutoff, so each sample's mean is the ordinary mean of its detecting replicates,
#' uncorrected. The lower bound of its confidence interval is compared against the bar, on
#' a per sample basis, so that a compound found in one sample is not penalised against the
#' samples that do not contain it.
#'
#' Both quantities the comparison needs are measured from the data before subtraction
#' begins. The censoring point is the floor of the lowest log SNR surviving into the peak
#' lists, which recovers the SNR threshold set in Step 1 since Step 1 discards everything
#' below it. The within-feature standard deviation is the median spread of a feature's log
#' SNR across replicate injections of the same sample, taken over features that sample
#' detected in every replicate, where nothing has been censored.
#'
#' Writing \eqn{c} for the censoring point and \eqn{k} for how many of \eqn{n} blanks
#' detected the feature, the background mean \eqn{\mu} maximises
#' \deqn{\log L(\mu) = \sum_{detected} \log \phi(x_i; \mu, \sigma) +
#'       (n - k) \log \Phi((c - \mu) / \sigma).}
#' The first term pulls \eqn{\mu} towards the mean of what was seen and the second pulls
#' it down, since the more injections came back empty the lower \eqn{\mu} has to be to
#' explain them. A plain fold change over the detected blanks has no second term, so it
#' credits a feature seen in one blank of eight with far more background than the evidence
#' supports, and the overstatement grows as detections become sparser.
#'
#' @param qc_path Character: path to the QC CSV from Step 2.
#' @param output_path Character: path for the output sparse matrix RDS.
#' @param output_value_type Character: the summarised value stored per sample and feature,
#'   one of "mean_log_snr" (default; the average lnSNR across the replicates that detected
#'   the feature), "total_log_snr" (the lnSNR summed over all replicates), "probability"
#'   (the fitted detection probability) or "fraction" (the fraction of replicates in which
#'   the feature was detected). "log_snr" aliases "mean_log_snr".
#' @param min_replicate_peak_frac Numeric: a replicate is kept when its peak count reaches
#'   this proportion of the median peak count across the dataset. Default 0.2. Far fewer
#'   peaks than the others likely reflects a failed injection or strong ion suppression in
#'   that sample.
#' @param min_total_detected Integer: the smallest detecting-replicate count, summed over
#'   the matrix rows, that a feature must reach to be kept.
#' @param cross_sample_coef_fallback Numeric: relative m/z SD used when both the
#'   cross-sample and pooled-m/z estimates fail. Default 5e-6 (5 ppm).
#' @param blank_conf Numeric: confidence level for both intervals. Default 0.95.
#'   The pooled blanks travel with the matrix as their own row, no feature is dropped, and
#'   the measured sigma and censoring point are written alongside the output for
#'   \code{\link{filter_feature_matrix}} to use. Default FALSE, which keeps the historical
#'   behaviour of subtracting in this step.
#' @param join_window_size,min_quality_replicates,max_replicates,min_detected
#'   Replicate-joining parameters (see \code{join_replicates}); \code{max_replicates = Inf} keeps all replicates.
#' @param centroid_window_size Numeric: cross-sample centroiding GMM window (Da).
#' @param centroid_output_path Character or NULL: optional path to save the
#'   master centroid feature list (post blank removal) as an RDS.
#' @param nCores Integer: Number of cores for parallel processing (Default 1, sequential)
#' @param replicate_matrix_path Character or NULL: path for the replicate-by-feature lnSNR
#'   matrix, whose values come from the same cluster assignments as the group matrix. NULL
#'   derives it from \code{output_path}.
#' @param write_replicate_matrix Logical: whether to build that matrix at all. FALSE skips
#'   the work when only the group matrix is wanted. Default TRUE.
#' @param out_val Character or NULL: short form of \code{output_value_type}, which it
#'   overrides when supplied.
#' @param ... Further arguments passed to the internals this step calls:
#'   \code{\link{join_replicates}}, \code{\link{find_true_centroids_parallel}},
#'   \code{\link{initialize_var_coefs_cross_sample}} and
#'   \code{\link{initialize_var_coefs_fast}}. An argument this function sets itself cannot
#'   be passed through, and an unrecognised name is an error rather than a silent no-op.
#' @return Invisible list with matrix, master_mz, and feature counts.
#' @export
build_feature_matrix <- function(qc_path,
                                 output_path,
                                 centroid_output_path = NULL,
                                 replicate_matrix_path = NULL,
                                 write_replicate_matrix = TRUE,
                                 nCores = 1L,
                                 output_value_type = "mean_log_snr",
                                 blank_conf = 0.95,
                                 cross_sample_coef_fallback = 5e-6,
                                 min_replicate_peak_frac = 0.2,
                                 min_total_detected = 1L,
                                 # replicate joining (see join_replicates)
                                 join_window_size = 0.2,
                                 min_quality_replicates = 2,
                                 max_replicates = Inf,
                                 min_detected = 1L,
                                 # cross-sample centroiding
                                 centroid_window_size = 0.2,
                                 # short-form alias; takes precedence when supplied
                                 out_val = NULL,
                                 ...) {
  output_value_type <- resolve_alias(output_value_type, out_val)
  value_type <- output_value_type
  # The logistic detection model only feeds a "probability" output, so it is fitted only
  # when one is asked for -- for any other value type its result would be discarded.
  fit_detection_probability <- identical(value_type, "probability")

  # Reject a mistyped tuning argument here rather than letting it change nothing. window_size
  # and model_coef_mz are reserved because this step sets each of them for a specific
  # internal, and a value arriving through ... would silently override that.
  dots <- list(...)
  check_dots(dots,
             targets = list(join_replicates, find_true_centroids_parallel,
                            initialize_var_coefs_cross_sample, initialize_var_coefs_fast),
             reserved = c("mz_list", "log_snr_list", "fit_detection_probability",
                          "window_size", "min_detected", "return_replicate_matrix",
                          "mz_vec", "prob_vec", "model_coef_mz", "nCores",
                          "return_assignments", "progress", "x", "group_ids"),
             call_name = "build_feature_matrix()")


  ##############################
  # Read QC and filter
  ##############################
  qc <- data.table::fread(qc_path)
  passing <- qc[passes_qc == TRUE]
  log_message(paste("QC replicates:", nrow(qc), "| Passing:", nrow(passing)),
              step = "step3")

  # Separate blanks and samples
  is_blank <- passing$strain1 == -1L & passing$strain2 == -1L
  blank_files <- passing$replicate_file[is_blank]
  # Step 2 calibrates blanks against the same global reference as the samples, so their
  # shifts must be applied here too. Without this the blanks sit on the uncalibrated m/z
  # axis while the samples have moved, and blank peaks stop lining up with the sample
  # features they are supposed to veto.
  blank_shifts <- passing$ppm_shift[is_blank]
  blank_shifts[is.na(blank_shifts)] <- 0
  sample_qc <- passing[!is_blank]

  # Drop grossly degraded sample replicates (peak count a small fraction of the
  # dataset median) -- data-adaptive so it travels across datasets. n_peaks is
  # computed from the replicate files if the QC CSV does not carry it.
  peak_frac <- min_replicate_peak_frac
  if (peak_frac > 0 && nrow(sample_qc) > 0L) {
    if (!"n_peaks" %in% names(sample_qc)) {
      sample_qc[, n_peaks := vapply(replicate_file, function(f)
        tryCatch(length(readRDS(f)$mz), error = function(e) NA_integer_), integer(1))]
    }
    med_peaks <- stats::median(sample_qc$n_peaks, na.rm = TRUE)
    n0 <- nrow(sample_qc)
    sample_qc <- sample_qc[is.na(n_peaks) | n_peaks >= peak_frac * med_peaks]
    log_message(paste("  Dropped", n0 - nrow(sample_qc),
                      "grossly degraded replicates (<", peak_frac, "x median",
                      round(med_peaks), "peaks)"), step = "step3")
  }

  ##############################
  # Group by strain pair and join replicates
  ##############################
  sample_groups <- sample_qc[, .(rep_files   = list(replicate_file),
                                 ppm_shifts  = list(ppm_shift),
                                 mass_shifts = list(mass_shift),
                                 n_reps      = .N),
                             by = .(strain1, strain2)]
  # Filter to min quality replicates
  sample_groups <- sample_groups[n_reps >= min_quality_replicates]
  # Cap at max_replicates
  if (is.finite(max_replicates)) {
    sample_groups[n_reps > max_replicates,
                  `:=`(rep_files = lapply(rep_files, head, max_replicates),
                       ppm_shifts = lapply(ppm_shifts, head, max_replicates),
                       mass_shifts = lapply(mass_shifts, head, max_replicates),
                       n_reps = max_replicates)]
  }

  # Without a surviving pair there is nothing to estimate cross-sample m/z dispersion from,
  # and the failure surfaces much later as an opaque error out of the variance model. The
  # usual cause is a QC gate too strict for the dataset, so name the gates here.
  if (nrow(sample_groups) == 0L)
    stop("no sample group has at least ", min_quality_replicates, " replicates passing QC, ",
         "so there is nothing to join.\n  Of ", nrow(qc), " rows in the QC table, ",
         sum(qc$passes_qc), " passed. Check Step 2's gates (min_peaks, ",
         "min_calibration_matches, ppm_shift_threshold) and min_quality_replicates here.",
         call. = FALSE)

  log_message(paste("Joining", nrow(sample_groups), "strain pairs"),
              step = "step3")

  # The replicate x feature matrix is written by default: Step 4's pooled_censored rule
  # needs it, so leaving it out makes Step 4 fail. An explicit path overrides the derived
  # one, and write_replicate_matrix = FALSE skips it.
  if (is.null(replicate_matrix_path) && isTRUE(write_replicate_matrix)) {
    replicate_matrix_path <- sub("_matrix_[^.]*\\.RDS$", "_replicate_matrix.RDS", output_path)
    if (identical(replicate_matrix_path, output_path))
      replicate_matrix_path <- sub("\\.RDS$", "_replicate_matrix.RDS", output_path)
  }
  want_rep <- isTRUE(write_replicate_matrix) && !is.null(replicate_matrix_path)

  ###### per-strain processing as a function for mclapply ######
  process_one_strain <- function(i) {
    g <- sample_groups[i]
    reps   <- g$rep_files[[1L]]
    shifts <- g$ppm_shifts[[1L]]

    ###### load replicates and apply ppm-multiplicative calibration ######
    mz_list  <- vector("list", length(reps))
    log_snr_list <- vector("list", length(reps))
    for (ri in seq_along(reps)) {
      spec <- readRDS(reps[ri])
      mz_list[[ri]]  <- spec$mz * (1 + shifts[ri] * 1e-6)
      log_snr_list[[ri]] <- spec$log_snr
    }

    joined <- tryCatch(
      do.call(join_replicates,
              with_dots(list(mz_list = mz_list, log_snr_list = log_snr_list,
                             fit_detection_probability = fit_detection_probability,
                             window_size = join_window_size,
                             min_detected = min_detected,
                             return_replicate_matrix = TRUE),
                        dots, join_replicates)),
      error = function(e) {
        log_message(paste("  Join failed for", g$strain1, "/", g$strain2,
                          ":", conditionMessage(e)), step = "step3")
        NULL
      }
    )
    if (is.null(joined)) return(NULL)

    vals <- switch(value_type,
                   "probability"   = joined$prob,
                   "mean_log_snr"  = joined$log_snr,
                   "log_snr"       = joined$log_snr,
                   "total_log_snr" = joined$total_log_snr,
                   "fraction"      = joined$n_detected / joined$n_replicates,
                   joined$prob
    )

    list(mz = joined$mz,
         values = vals,
         n_detected = joined$n_detected,
         label = paste(g$strain1, g$strain2, sep = "/"),
         rep_log_snr_matrix = joined$rep_log_snr_matrix,
         rep_stems = tools::file_path_sans_ext(basename(reps)),
         n_reps = length(reps),
         min_log_snr = min(unlist(log_snr_list), na.rm = TRUE))
  }

  ###### dispatch: parallel if nCores > 1, else sequential ######
  if (nCores > 1L) {
    log_message(paste("Joining", nrow(sample_groups),
                      "strain pairs in parallel (", nCores, "cores)"),
                step = "step3")
    results <- parallel::mclapply(seq_len(nrow(sample_groups)),
                                  process_one_strain,
                                  mc.cores = nCores,
                                  mc.preschedule = FALSE)
  } else {
    log_message(paste("Joining", nrow(sample_groups),
                      "strain pairs sequentially"), step = "step3")
    results <- vector("list", nrow(sample_groups))
    for (i in seq_len(nrow(sample_groups))) {
      if (i %% 50L == 0L || i == nrow(sample_groups)) {
        cat("  [", i, "/", nrow(sample_groups), "]\n")
      }
      results[[i]] <- process_one_strain(i)
    }
  }

  ###### unpack results, dropping any NULL (failed strains) ######
  ok_idx        <- which(!sapply(results, is.null))
  all_mz        <- lapply(results[ok_idx], `[[`, "mz")
  all_values    <- lapply(results[ok_idx], `[[`, "values")
  all_ndet      <- lapply(results[ok_idx], `[[`, "n_detected")
  sample_labels <- sapply(results[ok_idx], `[[`, "label")
  all_rep_ls    <- lapply(results[ok_idx], `[[`, "rep_log_snr_matrix")
  all_rep_stems <- lapply(results[ok_idx], `[[`, "rep_stems")

  ##############################
  # Join blanks (pooled into the same clustering as the samples)
  ##############################
  blank_mz   <- numeric(0)
  blank_val  <- numeric(0)
  blank_ndet <- integer(0)   # blank injections each pooled blank peak was detected in
  blank_min_log_snr <- numeric(0)
  if (length(blank_files) > 0L) {
    blank_mz_list <- vector("list", length(blank_files))
    blank_log_snr_list <- vector("list", length(blank_files))
    for (bi in seq_along(blank_files)) {
      spec <- readRDS(blank_files[bi])
      blank_mz_list[[bi]] <- spec$mz * (1 + blank_shifts[bi] * 1e-6)
      blank_log_snr_list[[bi]] <- spec$log_snr
    }
    blank_min_log_snr <- min(unlist(blank_log_snr_list), na.rm = TRUE)
    if (length(blank_files) >= 2L) {
      log_message(paste("Joining", length(blank_files), "blanks;",
                        format(length(unlist(blank_mz_list)), big.mark = ","),
                        "pooled peaks"), step = "step3")
      blank_joined <- tryCatch(
        do.call(join_replicates,
                with_dots(list(mz_list = blank_mz_list,
                               log_snr_list = blank_log_snr_list,
                               fit_detection_probability = fit_detection_probability,
                               window_size = join_window_size),
                          dots, join_replicates)),
        error = function(e) NULL)
      log_message(paste("Blank join done:",
                        if (is.null(blank_joined)) "FAILED" else
                          paste(format(length(blank_joined$mz), big.mark = ","), "features")),
                  step = "step3")
      if (!is.null(blank_joined)) {
        blank_mz   <- blank_joined$mz
        blank_ndet <- as.integer(blank_joined$n_detected)
        blank_val <- switch(value_type,
                            "probability"   = blank_joined$prob,
                            "mean_log_snr"  = blank_joined$log_snr,
                            "log_snr"       = blank_joined$log_snr,
                            "total_log_snr" = blank_joined$total_log_snr,
                            "fraction"      = blank_joined$n_detected /
                                                blank_joined$n_replicates,
                            blank_joined$prob)
      }
    } else {
      blank_mz   <- blank_mz_list[[1L]]
      blank_ndet <- rep(1L, length(blank_mz))   # one blank file: every peak is seen once
      blank_val <- switch(value_type,
                          "mean_log_snr"  = blank_log_snr_list[[1L]],
                          "log_snr"       = blank_log_snr_list[[1L]],
                          "total_log_snr" = blank_log_snr_list[[1L]],
                          rep(1, length(blank_mz_list[[1L]])))
    }
  }
  has_blanks <- length(blank_mz) > 0L

  ##############################
  # Pool samples + blanks; one 1D GMM clustering assigns every peak a feature
  ##############################
  log_message("Finding global centroid features", step = "step3")
  n_samples <- length(all_mz)
  samp_mz   <- unlist(all_mz)
  samp_val  <- unlist(all_values)
  samp_ndet <- unlist(all_ndet)                           # K (detecting replicates) per per-strain feature
  samp_src  <- rep(seq_len(n_samples), lengths(all_mz))   # matrix row; blanks = 0

  pool_mz   <- c(samp_mz, blank_mz)
  pool_val  <- c(samp_val, blank_val)
  # For samples this is K (detecting replicates per per-strain feature); for blanks it is the number
  pool_ndet <- c(samp_ndet, blank_ndet)
  pool_src  <- c(samp_src, rep(0L, length(blank_mz)))

  # Estimate the cross-sample m/z coefficient from SAMPLE points only, so
  # peak-rich blanks do not widen the estimated within-feature m/z SD.
  mc_mz_cs <- do.call(initialize_var_coefs_cross_sample,
                      with_dots(list(x = samp_mz, group_ids = samp_src),
                                dots, initialize_var_coefs_cross_sample))
  if (is.na(mc_mz_cs)) {
    mc_mz_cs <- suppressWarnings(
      do.call(initialize_var_coefs_fast,
              with_dots(list(x = matrix(samp_mz, ncol = 1L)),
                        dots, initialize_var_coefs_fast)))
    if (is.na(mc_mz_cs)) mc_mz_cs <- cross_sample_coef_fallback
    log_message(paste0("Cross-sample estimate unavailable; using pooled-m/z ",
                       "fallback coefficient: ", signif(mc_mz_cs, 6)),
                step = "step3", level = "WARN")
  }
  log_message(paste0("Cross-sample model_coef_mz: ", signif(mc_mz_cs, 6),
                     " (~", round(mc_mz_cs * 1e6, 3), " ppm )"), step = "step3")

  fc <- do.call(find_true_centroids_parallel,
                with_dots(list(mz_vec = pool_mz, prob_vec = pool_val,
                               model_coef_mz = mc_mz_cs,
                               window_size = centroid_window_size,
                               nCores = nCores,
                               return_assignments = TRUE,
                               progress = TRUE),
                          dots, find_true_centroids_parallel))
  assigned  <- fc$assigned
  assigned[, src := pool_src[orig_index]]
  assigned[, ndet := pool_ndet[orig_index]]  # K per (per-strain feature) carried through
  master_mz <- fc$centroids$mz               # feature == row index, m/z-sorted
  n_features_pre <- length(master_mz)
  log_message(paste("  Master features:", n_features_pre), step = "step3")

  ##############################
  # Build feature matrix directly from cluster assignments
  ##############################
  log_message("Building feature matrix", step = "step3")
  # Aggregation across peaks a sample contributes to one feature: additive for
  # total log SNR, otherwise max (bounded probability / fraction / log SNR).
  agg_fun <- if (identical(value_type, "total_log_snr")) sum else max
  M <- matrix(0, nrow = n_samples, ncol = n_features_pre)
  samp_assigned <- assigned[src > 0L]
  if (nrow(samp_assigned) > 0L) {
    cell <- samp_assigned[, .(v = agg_fun(value)), by = .(src, feature)]
    M[cbind(cell$src, cell$feature)] <- cell$v
  }
  rownames(M) <- sample_labels

  # Exact per-strain reproducibility matrix: K = number of detecting replicates
  # per feature, taken straight from the cluster assignments (no post-hoc mapping).
  Kmat <- matrix(0L, nrow = n_samples, ncol = n_features_pre)
  if (nrow(samp_assigned) > 0L) {
    kcell <- samp_assigned[, .(k = max(ndet)), by = .(src, feature)]
    Kmat[cbind(kcell$src, kcell$feature)] <- as.integer(kcell$k)
  }
  rownames(Kmat) <- sample_labels

  ##############################
  # Parameters for background subtraction, measured from this dataset
  ##############################
  # Censoring point: Step 1 discards every ion below the user's SNR threshold, so the
  # lowest log SNR surviving into these peak lists sits just above it. Taking the floor of
  # that value recovers the threshold itself, and does so from the data, so it always
  # matches whatever Step 1 was run with.
  blank_censor <- floor(min(c(vapply(results[ok_idx], `[[`, numeric(1), "min_log_snr"),
                              if (length(blank_min_log_snr)) blank_min_log_snr else Inf),
                            na.rm = TRUE))

  # Within-feature SD: the spread of a feature's log SNR across replicate injections of
  # the same sample, taken over features that sample detected in EVERY replicate, where
  # nothing has been censored and the ordinary SD is therefore unbiased. The median over
  # all such features is used, so a few unusually variable features cannot move it.
  #
  # Measured on the MASTER features, which is the basis the filter compares on. Grouping by
  # each sample's own joined features instead gives a materially different answer, since
  # cross-sample centroiding regroups them: on AED, 0.516 against 0.483 for the same samples.
  lens_s <- lengths(all_mz)
  offs_s <- c(0L, cumsum(utils::head(lens_s, -1L)))
  sa_s <- assigned[src > 0L]
  sa_s[, j := orig_index - offs_s[src]]        # index within that sample's emitted features
  n_reps_row <- vapply(results[ok_idx], `[[`, numeric(1), "n_reps")
  rep_sds <- unlist(lapply(seq_along(all_rep_ls), function(i) {
    rl <- all_rep_ls[[i]]
    if (is.null(rl) || !nrow(rl)) return(numeric(0))
    d <- merge(rl, sa_s[src == i, .(feature_index = j, feature)], by = "feature_index")
    if (!nrow(d)) return(numeric(0))
    # a replicate can map onto one master feature twice; the replicate matrix takes the
    # max in that case, so take it here too
    d <- d[, .(v = max(rep_log_snr)), by = .(feature, rep_id)]
    full <- d[, .(k = .N, s = stats::sd(v)), by = feature][k == n_reps_row[i]]
    full$s
  }))
  rep_sds <- rep_sds[is.finite(rep_sds)]
  if (length(rep_sds) < 10L)
    stop("could not measure the within-feature SD: only ", length(rep_sds),
         " features were detected in every replicate of a sample")
  if (length(rep_sds) < 50L)
    log_message(paste("  WARNING: within-feature SD measured from only", length(rep_sds),
                      "fully-detected features"), step = "step3", level = "WARN")
  blank_sigma <- stats::median(rep_sds)
  log_message(paste0("  Background parameters measured: sigma = ", signif(blank_sigma, 4),
                     " over ", length(rep_sds), " fully-detected features, censoring point = ",
                     signif(blank_censor, 4)), step = "step3")

  ##############################
  # Blank removal (from the same clustering's blank rows)
  ##############################
  # A master feature must have SAMPLE support: at least one sample replicate
  # detected it. Centroids formed only from pooled blank peaks (no nearby sample
  # peak) otherwise survive blank removal as all-zero "phantom" columns, inflating
  # the feature count. (Computed on the pre-removal Kmat.)
  has_sample <- colSums(Kmat > 0) > 0

  # Blank side as one pooled row: k injections detected the feature, with mean xbar. Wanted
  # whether the subtraction happens here or in Step 4.
  blank_k <- integer(n_features_pre)
  blank_xbar <- numeric(n_features_pre)
  if (has_blanks) {
    bk <- assigned[src == 0L][, .(k = max(ndet), xbar = agg_fun(value)), by = feature]
    blank_k[bk$feature] <- as.integer(bk$k)
    blank_xbar[bk$feature] <- bk$xbar
  }

  n_features_post <- n_features_pre
  keep_features <- has_sample
  # Step 4 decides what to keep, so nothing is dropped here and the blanks ride along as
  # their own row. Sample support is deferred too, or a feature only the blanks saw would
  # be gone before Step 4 could weigh it.
  keep_features <- rep(TRUE, n_features_pre)
  if (has_blanks) {
    M <- rbind(M, blank_xbar)
    Kmat <- rbind(Kmat, blank_k)
    rownames(M)[nrow(M)] <- blank_row_label
    rownames(Kmat)[nrow(Kmat)] <- blank_row_label
  }
  # master_mz travels with the parameters. Column names are character, so recovering the
  # m/z from them costs a unit in the last place, and Step 4 must not perturb the vector.
  saveRDS(list(blank_sigma = blank_sigma, blank_censor = blank_censor,
               n_blank_files = length(blank_files), blank_conf = blank_conf,
               blank_row_label = blank_row_label, has_blanks = has_blanks,
               master_mz = master_mz, value_type = value_type),
          background_params_path(output_path))
  log_message(paste0("  Background parameters recorded for Step 4 (sigma = ",
                     signif(blank_sigma, 4), ", censor = ", signif(blank_censor, 4),
                     ", ", length(blank_files), " blanks kept as row \"",
                     blank_row_label, "\")"), step = "step3")
  # Global reproducibility floor: drop features seen in fewer than
  # min_total_detected replicate-detections across the whole matrix (default 1 = off,
  # byte-identical to prior behaviour). Separate axis from the per-group min_detected.
  if (min_total_detected > 1L) {
    keep_features <- keep_features & (colSums(Kmat) >= min_total_detected)
    log_message(paste("  Global reproducibility filter: min_total_detected =",
                      min_total_detected), step = "step3")
  }
  M <- M[, keep_features, drop = FALSE]
  Kmat <- Kmat[, keep_features, drop = FALSE]
  master_mz <- master_mz[keep_features]
  n_features_post <- ncol(M)
  log_message(paste("  Kept", n_features_post, "of", n_features_pre,
                    "features (blank removal + sample support)"), step = "step3")
  colnames(M) <- master_mz
  colnames(Kmat) <- master_mz

  ##############################
  # Optional: replicate x feature lnSNR matrix (per-replicate values from the
  # SAME cluster assignments -- no post-hoc ppm mapping). Rows = sample replicates.
  ##############################
  if (want_rep) {
    log_message("Building replicate x feature matrix", step = "step3")
    lens <- lengths(all_mz)                       # emitted clusters per strain
    offs <- c(0L, cumsum(utils::head(lens, -1L)))        # pool offset per strain (blanks pooled after)
    sa <- assigned[src > 0L]
    sa[, j := orig_index - offs[src]]             # within-strain emitted feature_index
    rep_lens <- lengths(all_rep_stems)
    rep_offs <- c(0L, cumsum(utils::head(rep_lens, -1L)))
    rep_row_labels <- unlist(all_rep_stems)
    R <- length(rep_row_labels)
    triplets <- vector("list", length(all_rep_ls))
    for (si in seq_along(all_rep_ls)) {
      rl <- all_rep_ls[[si]]
      if (is.null(rl) || nrow(rl) == 0L) next
      fl <- sa[src == si, .(feature_index = j, feature)]
      rl2 <- merge(rl, fl, by = "feature_index")
      if (nrow(rl2) == 0L) next
      triplets[[si]] <- data.table::data.table(row = rep_offs[si] + rl2$rep_id,
                                               col = rl2$feature,
                                               v   = rl2$rep_log_snr)
    }
    trip <- data.table::rbindlist(triplets)
    cell <- trip[, .(v = max(v)), by = .(row, col)]   # aggregate if a rep maps twice
    repM <- Matrix::sparseMatrix(i = cell$row, j = cell$col, x = cell$v,
                                 dims = c(R, n_features_pre))
    repM <- repM[, keep_features, drop = FALSE]
    rownames(repM) <- rep_row_labels
    colnames(repM) <- master_mz
    saveRDS(repM, replicate_matrix_path)
    log_message(paste("Saved replicate x feature matrix:", nrow(repM), "x",
                      ncol(repM), "->", replicate_matrix_path), step = "step3")
  }

  if (!is.null(centroid_output_path)) {
    saveRDS(master_mz, centroid_output_path)
  }

  ##############################
  # Convert to sparse and save
  ##############################
  sparse_mat <- Matrix::Matrix(M, sparse = TRUE)
  log_message(paste("Matrix:", nrow(sparse_mat), "samples x",
                    ncol(sparse_mat), "features"), step = "step3")

  saveRDS(sparse_mat, output_path)
  log_message(paste("Saved:", output_path), step = "step3")

  # Save the exact per-strain reproducibility (K) matrix next to the value matrix.
  ndet_path <- sub("_matrix_[^.]*\\.RDS$", "_ndetected.RDS", output_path)
  if (identical(ndet_path, output_path)) ndet_path <- sub("\\.RDS$", "_ndetected.RDS", output_path)
  ndet_sparse <- Matrix::Matrix(Kmat, sparse = TRUE)
  saveRDS(ndet_sparse, ndet_path)
  log_message(paste("Saved n_detected (K) matrix:", ndet_path), step = "step3")

  invisible(list(
    matrix = sparse_mat,
    n_detected_matrix = ndet_sparse,
    master_mz = master_mz,
    n_features_pre_filter = n_features_pre,
    n_features_post_filter = n_features_post
  ))
}
