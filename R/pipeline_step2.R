#' Run Step 2: Calibration and QC scoring
#'
#' Builds a global reference from processed spectra, calibrates each
#' replicate individually, scores all same-strain replicate pairs, and
#' produces a QC CSV identifying which replicates pass quality thresholds.
#'
#' @param input_dir Character: directory containing processed RDS files.
#' @param sample_ids_path Character: path to the sample IDs RDS file
#'   (matrix with rownames = file stems, 2 columns = strain IDs).
#' @param output_path Character: path for the output QC CSV.
#' @param blanks_dir Character or NULL: directory with blank RDS files.
#' @param top_n_peaks,min_frequency_fraction,reference_window_size,calibration_ppm,top_calibration_peaks
#'   Global-reference and calibration parameters (see \code{build_global_reference}, \code{calibrate_to_reference}).
#' @param overlap_ppm,min_replicates,min_calibration_matches,min_peaks,mass_shift_threshold,ppm_shift_threshold
#'   QC-gate parameters. A file passes if it anchors to the global reference on at least
#'   \code{min_calibration_matches} of \code{top_calibration_peaks}, it carries at least
#'   \code{min_peaks} peaks, and its estimated drift is within \code{ppm_shift_threshold}.
#'
#'   \code{min_calibration_matches} is a proportion in \[0, 1\], not a count: at the default
#'   0.1 with \code{top_calibration_peaks = 1000}, a file needs 100 anchors. The anchor
#'   count is what makes the drift gate meaningful, because \code{ppm_shift} is a weighted
#'   mean over the matched peaks alone and is therefore pulled towards zero when few peaks
#'   match. A file that anchors on 20 peaks reports a small shift no matter how far off it
#'   is. Blanks are gated on the anchor count too: Step 3 moves them onto the sample m/z
#'   axis using this shift, and a misaligned blank stops vetoing the features it should.
#' @param qc_metric Character: replicate-agreement metric reported as \code{qc_score}.
#'   Any metric \code{\link{score_replicate_overlap}} computes. Reported for inspection
#'   only -- it does not gate. Replicate agreement is partly a property of the sample, and
#'   scoring a file against its siblings favours samples with more replicates.
#' @param file_suffix Character: suffix to strip when matching file stems
#'   to sample IDs (default \code{"_pipelinev4_processed"}).
#' @param nCores Integer: cores for the parallel strain-pair scoring (default 1, sequential).
#' @return Invisible \code{data.table} of the QC results.
#' @export
calibrate_files <- function(input_dir,
                            sample_ids_path,
                            output_path,
                            blanks_dir = NULL,
                            file_suffix = "_pipelinev4_processed",
                            # calibration / global reference
                            top_n_peaks = 1000,
                            min_frequency_fraction = 0.1,
                            reference_window_size = 0.2,
                            calibration_ppm = 1,
                            top_calibration_peaks = 1000,
                            # QC gates
                            overlap_ppm = 3,
                            min_replicates = 2,
                            qc_metric = "mae_log_snr",
                            min_calibration_matches = 0.1,
                            min_peaks = 5000,
                            mass_shift_threshold = 0.0015,
                            ppm_shift_threshold = 5,
                            nCores = 1L,
                            # short-form aliases; take precedence when supplied
                            min_freq_frac = NULL,
                            cal_ppm = NULL,
                            top_cal_peaks = NULL) {
  # "weighted_identity" is the pre-1.2.0 spelling of "weighted_overlap"; both are taken
  # and normalised, so the qc_metric recorded in the QC table is always the current name.
  if (identical(qc_metric, "weighted_identity")) qc_metric <- "weighted_overlap"
  qc_metric <- match.arg(qc_metric, c("mae_log_snr", "mae_ppm_mz", "ccc",
                                      "spectral_entropy", "cosine",
                                      "weighted_overlap", "jaccard"))
  # Reported only; error metrics improve downwards, similarity metrics upwards, so the
  # reduction across siblings follows the metric.
  qc_lower_is_better <- startsWith(qc_metric, "mae_")

  if (!is.numeric(min_calibration_matches) || length(min_calibration_matches) != 1L ||
      is.na(min_calibration_matches) ||
      min_calibration_matches < 0 || min_calibration_matches > 1)
    stop("min_calibration_matches is a proportion of top_calibration_peaks in [0, 1], not a count")
  min_anchors <- ceiling(min_calibration_matches * top_calibration_peaks)
  log_message(paste("Calibration anchor floor:", min_anchors, "of", top_calibration_peaks),
              step = "Step 2")

  min_frequency_fraction <- resolve_alias(min_frequency_fraction, min_freq_frac)
  calibration_ppm       <- resolve_alias(calibration_ppm, cal_ppm)
  top_calibration_peaks <- resolve_alias(top_calibration_peaks, top_cal_peaks)

  ##############################
  # Load sample metadata
  ##############################
  all_sample_ids <- readRDS(sample_ids_path)
  sample_names <- rownames(all_sample_ids)

  ##############################
  # List processed files
  ##############################
  file_paths <- list.files(input_dir, pattern = "\\.RDS$", full.names = TRUE)
  file_stems <- tools::file_path_sans_ext(basename(file_paths))
  file_stems <- sub(paste0(file_suffix, "$"), "", file_stems)
  log_message(paste("Found", length(file_paths), "processed files"), step = "Step 2")

  ##############################
  # Build global reference
  ##############################
  ref <- build_global_reference(file_paths,
                                top_n_peaks = top_n_peaks,
                                min_frequency_fraction = min_frequency_fraction,
                                window_size = reference_window_size)

  ##############################
  # Build strain-pair lookup
  ##############################
  pairs <- build_strain_pairs(all_sample_ids, file_stems, sample_names,
                              file_paths, min_replicates)
  log_message(paste("Strain pairs with >=", min_replicates,
                    "replicates:", nrow(pairs)), step = "Step 2")

  ##############################
  # Score pairwise overlaps + calibrate all replicates. Each strain pair is
  # independent (the pairwise scoring is the runtime bottleneck), so the loop is
  # dispatched with mclapply when nCores > 1.
  ##############################
  n_pairs <- nrow(pairs)

  process_one_pair <- function(pi) {
    pair <- pairs[pi]
    reps <- pair$rep_files[[1L]]
    n_reps <- length(reps)
    specs <- lapply(reps, readRDS)

    # Agreement with the other replicates of the same sample. Each file is judged on its
    # best score against any sibling -- the smallest for an error metric, the largest for
    # a similarity metric -- so one degraded replicate does not condemn the rest.
    qc_score <- rep(NA_real_, n_reps)
    if (n_reps >= 2L) {
      for (j in seq_len(n_reps - 1L)) {
        for (k in (j + 1L):n_reps) {
          ov <- tryCatch(
            score_replicate_overlap(
              specs[[j]]$mz, specs[[j]]$log_snr,
              specs[[k]]$mz, specs[[k]]$log_snr,
              ref$mz, ref$frequency,
              ppm = overlap_ppm,
              metrics = qc_metric,
              calibration_ppm = calibration_ppm,
              top_calibration_peaks = top_calibration_peaks),
            error = function(e) NULL)
          if (!is.null(ov) && is.finite(ov$score)) {
            better <- if (qc_lower_is_better) min else max
            qc_score[j] <- better(qc_score[j], ov$score, na.rm = TRUE)
            qc_score[k] <- better(qc_score[k], ov$score, na.rm = TRUE)
          }
        }
      }
    }

    # calibrate each replicate individually
    rep_rows <- vector("list", length(reps))
    for (ri in seq_along(reps)) {
      cal <- calibrate_to_reference(specs[[ri]]$mz, specs[[ri]]$log_snr,
                                    ref$mz, ref$frequency,
                                    ppm   = calibration_ppm,
                                    top_n = top_calibration_peaks)
      n_peaks <- length(specs[[ri]]$mz)
      passes_peaks_anchors <- (n_peaks >= min_peaks && cal$n_matches >= min_anchors)
      passes_qc_da  <- passes_peaks_anchors && abs(cal$mass_shift) <= mass_shift_threshold
      passes_qc_ppm <- passes_peaks_anchors && abs(cal$ppm_shift) <= ppm_shift_threshold
      rep_rows[[ri]] <- data.table::data.table(
        strain1                = pair$strain1,
        strain2                = pair$strain2,
        replicate_file         = reps[ri],
        ppm_shift              = cal$ppm_shift,
        mass_shift             = cal$mass_shift,
        n_calibration_matches  = cal$n_matches,
        n_peaks                = n_peaks,
        qc_metric              = qc_metric,
        qc_score               = qc_score[ri],
        passes_qc_da           = passes_qc_da,
        passes_qc_ppm          = passes_qc_ppm,
        passes_qc              = passes_qc_ppm)
    }
    data.table::rbindlist(rep_rows)
  }

  if (nCores > 1L) {
    log_message(paste("Scoring", n_pairs, "strain pairs in parallel (", nCores, "cores)"),
                step = "Step 2")
    results <- parallel::mclapply(seq_len(n_pairs), process_one_pair,
                                  mc.cores = nCores, mc.preschedule = FALSE)
  } else {
    results <- vector("list", n_pairs)
    for (pi in seq_len(n_pairs)) {
      if (pi %% 50L == 0L || pi == n_pairs) cat("  [", pi, "/", n_pairs, "]\n")
      results[[pi]] <- process_one_pair(pi)
    }
  }
  results <- results[vapply(results, data.table::is.data.table, logical(1))]  # drop any failed pairs

  ##############################
  # Handle blanks
  ##############################
  if (!is.null(blanks_dir)) {
    blank_files <- list.files(blanks_dir, pattern = "\\.RDS$", full.names = TRUE)
    if (length(blank_files) > 0L) {
      log_message(paste("Processing", length(blank_files), "blanks"), step = "Step 2")
      for (bf in blank_files) {
        spec <- readRDS(bf)
        cal <- calibrate_to_reference(spec$mz, spec$log_snr,
                                      ref$mz, ref$frequency,
                                      ppm = calibration_ppm,
                                      top_n = top_calibration_peaks)
        results[[length(results) + 1L]] <- data.table::data.table(
          strain1                = -1L,
          strain2                = -1L,
          replicate_file         = bf,
          ppm_shift              = cal$ppm_shift,
          mass_shift             = cal$mass_shift,
          n_calibration_matches  = cal$n_matches,
          n_peaks                = length(spec$mz),
          qc_metric              = qc_metric,
          qc_score               = NA_real_,
          # A blank has no replicate group, but it does have to be calibratable: Step 3
          # moves blanks onto the sample m/z axis with this shift before subtracting.
          passes_qc_da           = cal$n_matches >= min_anchors,
          passes_qc_ppm          = cal$n_matches >= min_anchors,
          passes_qc              = cal$n_matches >= min_anchors)
      }
    }
  }

  ##############################
  # Write QC CSV
  ##############################
  qc_dt <- data.table::rbindlist(results)
  data.table::fwrite(qc_dt, output_path)
  log_message(paste("QC CSV written:", output_path), step = "Step 2")
  log_message(paste("  Total replicates:", nrow(qc_dt),
                    "| Passing:", sum(qc_dt$passes_qc)), step = "Step 2")

  invisible(qc_dt)
}

# Build strain-pair lookup from sample IDs matrix
build_strain_pairs <- function(sample_ids, file_stems, sample_names,
                               file_paths, min_replicates = 2L) {
  # Match file stems to sample IDs
  matches <- match(file_stems, sample_names)
  valid <- !is.na(matches)

  dt <- data.table::data.table(
    strain1 = sample_ids[matches[valid], 1L],
    strain2 = sample_ids[matches[valid], 2L],
    file_path = file_paths[valid]
  )

  # Remove blanks (strain == -1)
  dt <- dt[strain1 != -1L & strain2 != -1L]

  # Group by strain pair
  pairs <- dt[, .(rep_files = list(file_path),
                   n_reps = .N),
              by = .(strain1, strain2)]
  pairs[n_reps >= min_replicates]
}
