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
#' @param min_replicates,min_calibration_matches,min_peaks,mass_shift_threshold,ppm_shift_threshold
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
#' @param file_suffix Character: suffix to strip when matching file stems
#'   to sample IDs (default \code{"_pipelinev4_processed"}).
#' @param nCores Integer: cores for the parallel strain-pair scoring (default 1, sequential).
#' @param min_freq_frac,cal_ppm,top_cal_peaks Short forms of
#'   \code{min_frequency_fraction}, \code{calibration_ppm} and
#'   \code{top_calibration_peaks}. Each overrides its long form when supplied.
#' @param ... Further arguments passed to the internals this step calls:
#'   \code{\link{build_global_reference}}, \code{\link{calibrate_to_reference}} and
#'   \code{build_strain_pairs}. An argument this function sets itself cannot be passed
#'   through, and an unrecognised name is an error rather than a silent no-op.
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
                            calibration_ppm = 5,
                            top_calibration_peaks = 1000,
                            # QC gates
                            min_replicates = 2,
                            min_calibration_matches = 0.1,
                            min_peaks = 5000,
                            mass_shift_threshold = 0.0015,
                            ppm_shift_threshold = 5,
                            nCores = 1L,
                            # short-form aliases; take precedence when supplied
                            min_freq_frac = NULL,
                            cal_ppm = NULL,
                            top_cal_peaks = NULL,
                            ...) {
  if (!is.numeric(min_calibration_matches) || length(min_calibration_matches) != 1L ||
      is.na(min_calibration_matches) ||
      min_calibration_matches < 0 || min_calibration_matches > 1)
    stop("min_calibration_matches is a proportion of top_calibration_peaks in [0, 1], not a count")
  min_anchors <- ceiling(min_calibration_matches * top_calibration_peaks)

  # Reject a mistyped tuning argument here rather than letting it change nothing.
  dots <- list(...)
  check_dots(dots,
             targets = list(build_global_reference, calibrate_to_reference,
                            build_strain_pairs),
             reserved = c("file_paths", "top_n_peaks", "min_frequency_fraction",
                          "window_size", "min_freq_frac", "mz", "log_snr", "ref_mz",
                          "ref_freq", "ppm", "top_n", "sample_ids", "file_stems",
                          "sample_names", "min_replicates"),
             call_name = "calibrate_files()")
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
  ref <- do.call(build_global_reference,
                 with_dots(list(file_paths = file_paths,
                                top_n_peaks = top_n_peaks,
                                min_frequency_fraction = min_frequency_fraction,
                                window_size = reference_window_size),
                           dots, build_global_reference))

  ##############################
  # Build strain-pair lookup
  ##############################
  pairs <- do.call(build_strain_pairs,
                   with_dots(list(sample_ids = all_sample_ids, file_stems = file_stems,
                                  sample_names = sample_names, file_paths = file_paths,
                                  min_replicates = min_replicates),
                             dots, build_strain_pairs))
  log_message(paste("Strain pairs with >=", min_replicates,
                    "replicates:", nrow(pairs)), step = "Step 2")

  ##############################
  # Calibrate every replicate against the reference. Each strain pair is independent, so
  # the loop is dispatched with mclapply when nCores > 1.
  ##############################
  n_pairs <- nrow(pairs)

  process_one_pair <- function(pi) {
    pair <- pairs[pi]
    reps <- pair$rep_files[[1L]]
    n_reps <- length(reps)
    specs <- lapply(reps, readRDS)

    # calibrate each replicate individually
    rep_rows <- vector("list", length(reps))
    for (ri in seq_along(reps)) {
      cal <- do.call(calibrate_to_reference,
                     with_dots(list(mz = specs[[ri]]$mz, log_snr = specs[[ri]]$log_snr,
                                    ref_mz = ref$mz, ref_freq = ref$frequency,
                                    ppm   = calibration_ppm,
                                    top_n = top_calibration_peaks),
                               dots, calibrate_to_reference))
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
        cal <- do.call(calibrate_to_reference,
                       with_dots(list(mz = spec$mz, log_snr = spec$log_snr,
                                      ref_mz = ref$mz, ref_freq = ref$frequency,
                                      ppm = calibration_ppm,
                                      top_n = top_calibration_peaks),
                                 dots, calibrate_to_reference))
        results[[length(results) + 1L]] <- data.table::data.table(
          strain1                = -1L,
          strain2                = -1L,
          replicate_file         = bf,
          ppm_shift              = cal$ppm_shift,
          mass_shift             = cal$mass_shift,
          n_calibration_matches  = cal$n_matches,
          n_peaks                = length(spec$mz),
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
