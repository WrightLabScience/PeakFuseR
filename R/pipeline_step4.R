# Label given to the pooled blank row that Step 3 leaves in the matrix when the
# subtraction is deferred to Step 4.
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
#' \code{"per_sample_plain"} is the rule that used to live in Step 3: each sample's mean is
#' the ordinary mean of its detecting replicates, uncorrected, and a feature is kept if any
#' single sample clears the bar. It reads a non-detection as a true absence.
#'
#' \code{"pooled_censored"} pools every sample well into one estimate and fits the same
#' censored model used for the blanks, so non-detections are read as values below the
#' cutoff on both sides. It needs \code{sample_wells}, because the pooling is over wells
#' rather than over strain means.
#'
#' @param group_means Numeric matrix: groups by features, from Step 3.
#' @param n_detected Integer matrix: detecting replicate counts, same shape.
#' @param blank_row Integer or NA: row holding the pooled blanks.
#' @param params List: the background parameters Step 3 measured.
#' @param sample_rule Character: \code{"pooled_censored"} or \code{"per_sample_plain"}.
#' @param sample_wells Matrix or NULL: replicate by feature lnSNR, needed by the pooled rule.
#' @param blank_conf Numeric or NULL: confidence level, defaulting to the one Step 3 used.
#' @return Logical vector, one element per feature.
#' @export
filter_background <- function(group_means, n_detected, blank_row, params,
                                sample_rule = c("pooled_censored", "per_sample_plain"),
                                sample_wells = NULL, blank_conf = NULL) {
  sample_rule <- match.arg(sample_rule)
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

  if (identical(sample_rule, "per_sample_plain")) {
    z_conf <- stats::qnorm(1 - (1 - blank_conf) / 2)
    passes <- rep(FALSE, n_features)
    for (s_i in sample_rows) {
      k_s <- n_detected[s_i, ]
      lo <- group_means[s_i, ] - z_conf * params$blank_sigma / sqrt(pmax(k_s, 1L))
      lo[k_s == 0L] <- -Inf
      passes <- passes | (is.finite(lo) & lo > blank_hi)
    }
  } else {
    if (is.null(sample_wells))
      stop("pooled_censored pools over wells, so it needs sample_wells")
    n_wells <- Matrix::colSums(sample_wells > 0)
    well_mean <- ifelse(n_wells > 0, Matrix::colSums(sample_wells) / n_wells, 0)
    lo <- fit_censored_normal(n_wells, well_mean, n = nrow(sample_wells),
                              sigma = params$blank_sigma, censor = params$blank_censor,
                              conf = blank_conf)$lower
    lo[n_wells == 0] <- -Inf
    passes <- is.finite(lo) & lo > blank_hi
  }
  keep & passes
}

#' Run Step 4: post-processing of the feature matrix
#'
#' Takes the matrix Step 3 built and removes what should not be reported. Step 3 must have
#' been run with \code{defer_background = TRUE}, which leaves the pooled blanks in the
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
#' @param matrix_path Character: Step 3 matrix written with \code{defer_background = TRUE}.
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
#' @param sample_rule Character: \code{"pooled_censored"} or \code{"per_sample_plain"}.
#' @param replicate_matrix_path Character or NULL: replicate by feature matrix from Step 3,
#'   required by \code{"pooled_censored"}.
#' @param replicate_output_path Character or NULL: where to write the processed replicate
#'   matrix, if one was supplied.
#' @param centroid_output_path Character or NULL: optional path for the surviving m/z list.
#' @param keep_blank_row Logical: keep the blank row in the output. Default FALSE.
#' @param blank_conf Numeric or NULL: confidence level, defaulting to the one Step 3 used.
#' @return Invisible list with the matrix, the surviving m/z, and feature counts.
#' @export
filter_feature_matrix <- function(matrix_path,
                                  output_path,
                                  background = TRUE,
                                  deisotope = FALSE,
                                  collapse_polymers = FALSE,
                                  collapse_adducts = FALSE,
                                  drop_background_groups = FALSE,
                                  sample_rule = c("pooled_censored", "per_sample_plain"),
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
                                  blank_conf = NULL) {
  sample_rule <- match.arg(sample_rule)
  params_path <- background_params_path(matrix_path)
  if (!file.exists(params_path))
    stop("no background parameters beside ", matrix_path,
         " -- run Step 3 with defer_background = TRUE")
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

  # found before anything is dropped, on the matrix Step 3 left
  brightest <- apply(M[sample_rows, , drop = FALSE], 2, max)
  envelopes <- if (deisotope || collapse_adducts)
    find_isotope_envelopes(master_mz, brightest, ppm = group_ppm,
                           min_length = min_envelope_length,
                           min_abundance_rank = min_abundance_rank,
                           max_charge = max_charge) else list()
  chains <- if (collapse_polymers)
    find_polymer_chains(master_mz, repeat_mass, ppm = group_ppm) else list()
  adduct_groups <- if (collapse_adducts)
    find_adduct_groups(master_mz, envelopes, adduct_masses, ppm = group_ppm) else list()

  if (background) {
    if (identical(sample_rule, "pooled_censored") && is.null(wells))
      stop("pooled_censored pools over wells, so it needs replicate_matrix_path")
    keep_features <- filter_background(M, Kmat, blank_row, params, sample_rule,
                                         sample_wells = wells, blank_conf = blank_conf)
    log_message(paste0("  Background filter (", sample_rule, "): ",
                       sum(keep_features), " of ", n_features_pre,
                       " features clear the blanks"), step = "step4")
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
