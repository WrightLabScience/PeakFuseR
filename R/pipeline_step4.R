# Label given to the pooled blank row that Step 3 leaves in the matrix when the
# removal belongs to Step 4.
blank_row_label <- "blank"

#' Path of the background parameters file written beside a Step 3 matrix
#'
#' @param output_path Character: the Step 3 matrix path.
#' @return Character path.
#' @export
background_params_path <- function(output_path) {
  p <- sub("\\.RDS$", "_background.RDS", output_path)
  if (identical(p, output_path)) p <- paste0(output_path, "_background.RDS")
  p
}

# The n-detected matrix Step 3 saves beside the value matrix.
ndetected_path_for <- function(matrix_path) {
  p <- sub("_matrix_[^.]*\\.RDS$", "_ndetected.RDS", matrix_path)
  if (identical(p, matrix_path)) p <- sub("\\.RDS$", "_ndetected.RDS", matrix_path)
  p
}

#' Filter out the features the samples cannot separate from the medium background
#'
#' Nothing is subtracted: the operation decides which features clear the bar and returns
#' that as a mask. The background operation of Step 4, separated from the file handling so it can be
#' tested and reused on matrices already in memory. Returns the keep mask rather than a
#' subset matrix, so a caller can combine it with the other Step 4 operations before
#' anything is dropped.
#'
#' @section The background side:
#' Medium is present in every blank injection, so a blank reporting no peak has measured a
#' value below the Step 1 cutoff rather than an absence. The background mean is therefore
#' the censored maximum likelihood estimate over all blank injections
#' (\code{\link{fit_censored_normal}}) and the upper bound of its interval is the bar.
#' Where no blank detected the feature there is no evidence against it and no bar is set.
#'
#' @section The sample side:
#' Every sample well is pooled into one estimate and fitted with the same censored model used
#' for the blanks, so non-detections are read as values below the cutoff on both sides. The
#' pooling is over wells rather than over strain means, which is why \code{sample_wells} is
#' required.
#'
#' @param group_means Numeric matrix: groups by features, from Step 3.
#' @param n_detected Integer matrix: detecting replicate counts, same shape.
#' @param blank_row Integer or NA: row holding the pooled blanks.
#' @param params List: the background parameters Step 3 measured.
#' @param sample_wells Matrix: replicate by feature lnSNR, pooled for the sample estimate.
#' @param blank_conf Numeric or NULL: confidence level of the two intervals compared,
#'   defaulting to the one Step 3 used. A feature shared by blanks and samples is retained
#'   when the lower bound of the interval for the pooled samples exceeds the upper bound of
#'   the interval for the pooled blanks.
#' @return Logical vector, one element per feature.
#' @export
filter_background <- function(group_means, n_detected, blank_row, params,
                                sample_wells = NULL, blank_conf = NULL) {
  if (is.null(blank_conf)) blank_conf <- params$blank_conf
  n_features <- ncol(group_means)
  sample_rows <- setdiff(seq_len(nrow(group_means)), blank_row)

  # a feature must have sample support: a centroid formed only from blank peaks would
  # otherwise survive as an all-zero column
  keep <- colSums(n_detected[sample_rows, , drop = FALSE] > 0) > 0
  if (is.na(blank_row)) return(keep)

  blank_hi <- fit_censored_normal(n_detected[blank_row, ], group_means[blank_row, ],
                                  n = params$n_blank_files, sigma = params$blank_sigma,
                                  censor = params$blank_censor, conf = blank_conf)$upper
  blank_hi[n_detected[blank_row, ] == 0L] <- -Inf

  if (is.null(sample_wells))
    stop("the sample estimate pools over wells, so it needs sample_wells")
  n_wells <- Matrix::colSums(sample_wells > 0)
  well_mean <- ifelse(n_wells > 0, Matrix::colSums(sample_wells) / n_wells, 0)
  lo <- fit_censored_normal(n_wells, well_mean, n = nrow(sample_wells),
                            sigma = params$blank_sigma, censor = params$blank_censor,
                            conf = blank_conf)$lower
  lo[n_wells == 0] <- -Inf
  passes <- is.finite(lo) & lo > blank_hi
  keep & passes
}

#' Filter out features whose summed lnSNR across samples is too low
#'
#' The post-hoc intensity filter of Step 4, separated from the file handling so it can be
#' tested and reused on matrices already in memory. Returns the keep mask rather than a
#' subset matrix, so a caller can combine it with the other Step 4 operations before
#' anything is dropped.
#'
#' A feature's evidence is the total lnSNR the samples report for it, so the statistic is
#' the column sum rather than any single sample's value: a feature seen weakly in many
#' samples and one seen strongly in a single sample are both retained, and a feature seen
#' once and faintly is not. The threshold is given as an SNR and compared on the log scale,
#' so a threshold of 1 gives \code{log(1) = 0} and keeps every feature carrying any signal
#' at all. The default of zero gives \code{log(0) = -Inf} and disables the filter outright,
#' which also keeps a feature whose samples sum to exactly zero.
#'
#' @param group_means Numeric matrix: groups by features, from Step 3.
#' @param blank_row Integer or NA: row holding the pooled blanks, excluded from the sum.
#' @param snr Numeric: the threshold as a raw SNR; a feature is kept when its summed lnSNR
#'   across sample rows exceeds \code{log(snr)}. Zero disables the filter.
#' @return Logical vector, one element per feature.
#' @export
filter_total_snr <- function(group_means, blank_row = NA_integer_, snr = 0) {
  stopifnot(length(snr) == 1L, !is.na(snr), snr >= 0)
  sample_rows <- setdiff(seq_len(nrow(group_means)), blank_row)
  colSums(group_means[sample_rows, , drop = FALSE]) > log(snr)
}

#' Run Step 4: post-processing of the feature matrix
#'
#' Takes the matrix Step 3 built and removes what should not be reported. Step 3 must have
#' left the pooled blanks in the
#' matrix as their own row and records the measured sigma and censoring point alongside it.
#'
#' Four operations contribute to one keep mask, and nothing is dropped until all of them
#' have had their say. The background filter (\code{\link{filter_background}}) decides what
#' clears the medium; the three collapses keep one feature per group.
#'
#' Groups are found on the matrix as Step 3 left it, before the background filter, because
#' filtering thins a series and a series needs every member to be found at all. On AED,
#' searching the filtered matrix finds 21 polymer chains where the unfiltered one gives 183.
#' The collapse then applies to whichever members survived.
#'
#' @param matrix_path Character: the Step 3 matrix.
#' @param output_path Character: path for the processed matrix.
#' @param background Logical: run the background filter. Default TRUE.
#' @param deisotope,collapse_polymers,collapse_adducts Logical: keep one feature per
#'   isotope envelope, polymer series and adduct group. All default FALSE.
#' @param drop_background_groups Logical: when the background filter rejects any member of
#'   a detected group, remove the whole group (\code{\link{drop_incomplete_groups}}).
#'   Applies to whichever group kinds were detected. Default FALSE.
#' @param repeat_mass Numeric: the polymer repeating unit. Default 44.026215 (C2H4O).
#' @param adduct_masses Named numeric: ion masses sought beside the protonated form.
#' @param group_ppm Numeric: matching tolerance for all three group kinds. Default 1.
#' @param min_envelope_length,min_abundance_rank,max_charge Passed to
#'   \code{\link{find_isotope_envelopes}}: the shortest envelope kept, how far down the
#'   intensity list a parent may sit, and the highest charge searched. Default 3, no cap,
#'   and singly charged only.
#' @param replicate_matrix_path Character or NULL: replicate by feature matrix from Step 3,
#'   required by \code{"pooled_censored"}.
#' @param replicate_output_path Character or NULL: where to write the processed replicate
#'   matrix, if one was supplied.
#' @param centroid_output_path Character or NULL: optional path for the surviving m/z list.
#' @param keep_blank_row Logical: keep the blank row in the output. Default FALSE.
#' @param blank_conf Numeric or NULL: confidence level, defaulting to the one Step 3 used.
#' @param min_polymer_length Integer: shortest polymer chain kept, in repeating units.
#'   Default 8. Named separately from \code{min_envelope_length} because the two group
#'   finders each take a \code{min_length} with a different meaning.
#' @param ... Further arguments passed to the internals this step calls:
#'   \code{\link{filter_background}}, \code{\link{filter_total_snr}},
#'   \code{\link{find_isotope_envelopes}}, \code{\link{find_adduct_groups}},
#'   \code{\link{find_polymer_chains}} and \code{drop_incomplete_groups}. Every argument
#'   those take is already a parameter of this function, so \code{...} is here for
#'   consistency with the other steps rather than to reach anything new; an unrecognised
#'   name is an error rather than a silent no-op.
#' @param snr Numeric: post-hoc total-lnSNR threshold, given as a raw SNR. A feature is
#'   kept when the lnSNR its sample rows report sums above \code{log(snr)}, so the evidence
#'   weighed is the feature's total across samples rather than any one sample's value. Zero
#'   (the default) gives \code{-Inf} and disables the filter.
#' @return Invisible list with the matrix, the surviving m/z, and feature counts.
#' @export
filter_feature_matrix <- function(matrix_path,
                                  output_path,
                                  background = TRUE,
                                  deisotope = FALSE,
                                  collapse_polymers = FALSE,
                                  collapse_adducts = FALSE,
                                  drop_background_groups = FALSE,
                                  repeat_mass = 44.026215,
                                  adduct_masses = c("[M+Na]" = 22.989218,
                                                    "[M+NH4]" = 18.033823,
                                                    "[M+K]" = 38.963158),
                                  group_ppm = 1,
                                  min_envelope_length = 3,
                                  min_abundance_rank = Inf,
                                  max_charge = 1,
                                  replicate_matrix_path = NULL,
                                  replicate_output_path = NULL,
                                  centroid_output_path = NULL,
                                  keep_blank_row = FALSE,
                                  blank_conf = NULL,
                                  snr = 0,
                                  min_polymer_length = 8,
                                  ...) {
  params_path <- background_params_path(matrix_path)
  if (!file.exists(params_path))
    stop("no background parameters beside ", matrix_path,
         " -- rebuild the Step 3 output")
  params <- readRDS(params_path)

  M <- as.matrix(readRDS(matrix_path))
  Kmat <- as.matrix(readRDS(ndetected_path_for(matrix_path)))
  # Taken from the parameters, never rebuilt from the column names: those are character and
  # the round trip back to double costs a unit in the last place.
  master_mz <- params$master_mz
  if (is.null(master_mz))
    stop("the background parameters carry no master_mz -- rebuild the Step 3 output, ",
         "recovering it from the column names would perturb the values")
  stopifnot(length(master_mz) == ncol(M))
  n_features_pre <- ncol(M)

  blank_row <- if (isTRUE(params$has_blanks)) match(params$blank_row_label, rownames(M)) else NA_integer_
  if (isTRUE(params$has_blanks) && is.na(blank_row))
    stop("the matrix has no row named \"", params$blank_row_label, "\"")
  sample_rows <- setdiff(seq_len(nrow(M)), blank_row)

  wells <- if (!is.null(replicate_matrix_path)) readRDS(replicate_matrix_path) else NULL
  keep_features <- rep(TRUE, n_features_pre)

  # Reject a mistyped tuning argument. min_length is reserved: find_isotope_envelopes and
  # find_polymer_chains each take one with a different meaning, so a value arriving through
  # ... would reach both. Use min_envelope_length or min_polymer_length instead.
  dots <- list(...)
  check_dots(dots,
             targets = list(filter_background, filter_total_snr, find_isotope_envelopes,
                            find_adduct_groups, find_polymer_chains,
                            drop_incomplete_groups),
             reserved = c("group_means", "n_detected", "blank_row", "params",
                          "sample_wells", "blank_conf", "snr", "mz", "lnsnr", "ppm",
                          "min_length", "max_charge", "min_abundance_rank", "envelopes",
                          "adduct_masses", "repeat_mass", "groups", "keep"),
             call_name = "filter_feature_matrix()")

  # found before anything is dropped, on the matrix Step 3 left
  brightest <- apply(M[sample_rows, , drop = FALSE], 2, max)
  envelopes <- if (deisotope || collapse_adducts)
    do.call(find_isotope_envelopes,
            with_dots(list(mz = master_mz, lnsnr = brightest, ppm = group_ppm,
                           min_length = min_envelope_length,
                           min_abundance_rank = min_abundance_rank,
                           max_charge = max_charge),
                      dots, find_isotope_envelopes)) else list()
  chains <- if (collapse_polymers)
    do.call(find_polymer_chains,
            with_dots(list(mz = master_mz, repeat_mass = repeat_mass, ppm = group_ppm,
                           min_length = min_polymer_length),
                      dots, find_polymer_chains)) else list()
  adduct_groups <- if (collapse_adducts)
    do.call(find_adduct_groups,
            with_dots(list(mz = master_mz, envelopes = envelopes,
                           adduct_masses = adduct_masses, ppm = group_ppm),
                      dots, find_adduct_groups)) else list()

  if (background) {
    if (is.null(wells))
      stop("the background filter pools over wells, so it needs replicate_matrix_path")
    # The censored model is fitted on the log scale, so the matrix must hold a per-replicate
    # mean in lnSNR. Step 3 records which it wrote; outputs predating that record carry no
    # value_type and are let through, there being nothing to check them against.
    if (!is.null(params$value_type) &&
        !params$value_type %in% c("mean_log_snr", "log_snr"))
      stop("the background filter needs a per-replicate mean on the log scale, but this ",
           "matrix holds \"", params$value_type, "\" -- rebuild Step 3 with ",
           "output_value_type = \"mean_log_snr\"")
    keep_features <- do.call(filter_background,
                             with_dots(list(group_means = M, n_detected = Kmat,
                                            blank_row = blank_row, params = params,
                                            sample_wells = wells,
                                            blank_conf = blank_conf),
                                       dots, filter_background))
    log_message(paste0("  Background filter: ",
                       sum(keep_features), " of ", n_features_pre,
                       " features clear the blanks"), step = "step4")
  }

  # after the background filter, which is the order the parameter sweep used to choose the
  # operating point: the ladder was scored on the blank_conf variants, not on the deferred
  # Step 3 matrix
  if (snr > 0) {
    before <- sum(keep_features)
    keep_features <- keep_features &
      do.call(filter_total_snr, with_dots(list(group_means = M, blank_row = blank_row,
                                               snr = snr), dots, filter_total_snr))
    log_message(paste0("  Total lnSNR filter (snr ", snr, "): ",
                       before - sum(keep_features), " further features removed"),
                step = "step4")
  }

  # a group is one compound seen several times, so the background claiming any member is
  # taken as claiming all of them
  if (drop_background_groups) {
    before <- sum(keep_features)
    for (gs in list(envelopes, chains, adduct_groups))
      if (length(gs)) keep_features <- drop_incomplete_groups(gs, keep_features)
    log_message(paste0("  Group background removal: ", before - sum(keep_features),
                       " further features removed"), step = "step4")
  }

  # the collapses come after the filter, so a group is reduced to whatever survived it
  if (deisotope) {
    before <- sum(keep_features)
    keep_features <- collapse_groups(envelopes, keep_features)
    log_message(paste0("  Deisotoping: ", length(envelopes), " envelopes, ",
                       before - sum(keep_features), " features collapsed"), step = "step4")
  }
  if (collapse_polymers) {
    before <- sum(keep_features)
    keep_features <- collapse_groups(chains, keep_features)
    log_message(paste0("  Polymer collapse: ", length(chains), " series, ",
                       before - sum(keep_features), " features collapsed"), step = "step4")
  }
  if (collapse_adducts) {
    before <- sum(keep_features)
    keep_features <- collapse_groups(adduct_groups, keep_features)
    log_message(paste0("  Adduct collapse: ", length(adduct_groups), " groups, ",
                       before - sum(keep_features), " features collapsed"), step = "step4")
  }

  out_rows <- if (keep_blank_row) seq_len(nrow(M)) else sample_rows
  M <- M[out_rows, keep_features, drop = FALSE]
  Kmat <- Kmat[out_rows, keep_features, drop = FALSE]
  master_mz <- master_mz[keep_features]
  log_message(paste("  Kept", length(master_mz), "of", n_features_pre, "features"),
              step = "step4")

  sparse_mat <- Matrix::Matrix(M, sparse = TRUE)
  saveRDS(sparse_mat, output_path)
  saveRDS(Matrix::Matrix(Kmat, sparse = TRUE), ndetected_path_for(output_path))
  if (!is.null(centroid_output_path)) saveRDS(master_mz, centroid_output_path)
  if (!is.null(wells) && !is.null(replicate_output_path))
    saveRDS(wells[, keep_features, drop = FALSE], replicate_output_path)
  log_message(paste("Saved:", output_path), step = "step4")

  invisible(list(matrix = sparse_mat, master_mz = master_mz,
                 n_features_pre_filter = n_features_pre,
                 n_features_post_filter = length(master_mz)))
}

#' Step 4 of the PeakFuseR workflow (deprecated name)
#'
#' @description
#' \code{process_feature_matrix()} was renamed to
#' \code{\link{filter_feature_matrix}} in PeakFuseR 1.2.0, to say what the step does
#' rather than how it is positioned in the workflow. The old name still works and
#' forwards every argument unchanged, so analyses written against earlier versions keep
#' running, but it warns once per session and will be removed in a future release.
#'
#' @param ... Arguments passed to \code{\link{filter_feature_matrix}}.
#' @return Whatever \code{\link{filter_feature_matrix}} returns.
#' @seealso \code{\link{filter_feature_matrix}}
#' @export
process_feature_matrix <- function(...) {
  warn_once_deprecated_step4()
  filter_feature_matrix(...)
}

# One warning per session, so a loop over files does not fill the log with repeats.
.peakfuser_warned <- new.env(parent = emptyenv())
warn_once_deprecated_step4 <- function() {
  if (isTRUE(.peakfuser_warned$step4)) return(invisible(NULL))
  .peakfuser_warned$step4 <- TRUE
  warning("process_feature_matrix() was renamed to filter_feature_matrix() in ",
          "PeakFuseR 1.2.0; the old name still works but will be removed.",
          call. = FALSE)
  invisible(NULL)
}
