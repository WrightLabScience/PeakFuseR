# Background subtraction moved out of Step 3 into Step 4. The move must not change what
# the pipeline keeps, so the same spectra are run both ways and the outputs compared: Step 3
# subtracting for itself, against Step 3 deferring and Step 4 applying the identical rule.
# Anything that differs is a bug in the move, not a change of rule.

make_run <- function(dir) {
  set.seed(11)
  true_mz <- sort(c(seq(150, 450, length.out = 40), seq(500, 900, length.out = 30)))
  blank_mz <- sort(c(true_mz[seq(1, 40, by = 4)], seq(950, 1100, length.out = 8)))
  mk <- function(stem, mz) {
    p <- file.path(dir, paste0(stem, ".RDS"))
    n <- length(mz)
    saveRDS(list(mz = mz * (1 + stats::rnorm(n, 0, 5e-7)),
                 log_snr = stats::runif(n, 1.5, 3.5),
                 obs = rep(1L, n)), p)
    p
  }
  rows <- list()
  for (s in 1:2) for (i in 1:3) {
    p <- mk(paste0("sample_", s, "_", i), true_mz)
    rows[[length(rows) + 1L]] <- data.frame(strain1 = s, strain2 = s, replicate_file = p,
                                            ppm_shift = 0, n_peaks = length(true_mz))
  }
  for (i in 1:3) {
    p <- mk(paste0("blank_", i), blank_mz)
    rows[[length(rows) + 1L]] <- data.frame(strain1 = -1L, strain2 = -1L, replicate_file = p,
                                            ppm_shift = 0, n_peaks = length(blank_mz))
  }
  qc <- do.call(rbind, rows)
  qc$mass_shift <- 0; qc$n_calibration_matches <- 10L
  qc$pair_score <- 1; qc$passes_qc_da <- TRUE; qc$passes_qc_ppm <- TRUE; qc$passes_qc <- TRUE
  qc_path <- file.path(dir, "qc.csv")
  utils::write.csv(qc, qc_path, row.names = FALSE)
  qc_path
}

run_step3 <- function(qc_path, dir, tag, defer) {
  build_feature_matrix(
    qc_path = qc_path,
    output_path = file.path(dir, paste0(tag, "_matrix_mean_log_snr.RDS")),
    replicate_matrix_path = file.path(dir, paste0(tag, "_reps.RDS")),
    defer_background = defer,
    min_quality_replicates = 2,
    min_replicate_peak_frac = 0,
    join_window_size = 0.2,
    centroid_window_size = 0.2)
}

test_that("deferring to Step 4 keeps exactly what Step 3 used to keep", {
  dir <- file.path(tempdir(), "step4_regression")
  dir.create(dir, showWarnings = FALSE)
  qc_path <- make_run(dir)

  legacy <- run_step3(qc_path, dir, "legacy", defer = FALSE)
  deferred <- run_step3(qc_path, dir, "deferred", defer = TRUE)

  # nothing is dropped while the decision is deferred
  expect_gte(deferred$n_features_post_filter, legacy$n_features_post_filter)

  step4 <- filter_feature_matrix(
    matrix_path = file.path(dir, "deferred_matrix_mean_log_snr.RDS"),
    output_path = file.path(dir, "step4_matrix_mean_log_snr.RDS"),
    sample_rule = "per_sample_plain",
    replicate_matrix_path = file.path(dir, "deferred_reps.RDS"),
    replicate_output_path = file.path(dir, "step4_reps.RDS"))

  expect_identical(length(step4$master_mz), length(legacy$master_mz))
  expect_equal(step4$master_mz, legacy$master_mz)
  expect_equal(as.matrix(step4$matrix), as.matrix(legacy$matrix))
  expect_equal(rownames(step4$matrix), rownames(legacy$matrix))
})

test_that("Step 3 leaves the blanks in the matrix and records the fitted parameters", {
  dir <- file.path(tempdir(), "step4_blankrow")
  dir.create(dir, showWarnings = FALSE)
  qc_path <- make_run(dir)
  run_step3(qc_path, dir, "deferred", defer = TRUE)

  mat_path <- file.path(dir, "deferred_matrix_mean_log_snr.RDS")
  m <- readRDS(mat_path)
  expect_true(blank_row_label %in% rownames(m))

  params <- readRDS(background_params_path(mat_path))
  expect_true(params$has_blanks)
  expect_identical(params$n_blank_files, 3L)
  expect_true(is.finite(params$blank_sigma) && params$blank_sigma > 0)
  expect_true(is.finite(params$blank_censor))
})

test_that("the pooled censored rule runs and is no less strict than the per-sample rule", {
  dir <- file.path(tempdir(), "step4_pooled")
  dir.create(dir, showWarnings = FALSE)
  qc_path <- make_run(dir)
  run_step3(qc_path, dir, "deferred", defer = TRUE)
  args <- list(matrix_path = file.path(dir, "deferred_matrix_mean_log_snr.RDS"),
               replicate_matrix_path = file.path(dir, "deferred_reps.RDS"))

  plain <- do.call(filter_feature_matrix, c(args, list(
    output_path = file.path(dir, "plain_matrix_mean_log_snr.RDS"),
    sample_rule = "per_sample_plain")))
  pooled <- do.call(filter_feature_matrix, c(args, list(
    output_path = file.path(dir, "pooled_matrix_mean_log_snr.RDS"),
    sample_rule = "pooled_censored")))

  expect_lte(length(pooled$master_mz), length(plain$master_mz))
  expect_true(all(pooled$master_mz %in% plain$master_mz))
})

test_that("the blank row can be kept in the Step 4 output", {
  dir <- file.path(tempdir(), "step4_keepblank")
  dir.create(dir, showWarnings = FALSE)
  qc_path <- make_run(dir)
  run_step3(qc_path, dir, "deferred", defer = TRUE)
  kept <- filter_feature_matrix(
    matrix_path = file.path(dir, "deferred_matrix_mean_log_snr.RDS"),
    output_path = file.path(dir, "kept_matrix_mean_log_snr.RDS"),
    sample_rule = "per_sample_plain",
    keep_blank_row = TRUE)
  expect_true(blank_row_label %in% rownames(kept$matrix))
})

test_that("Step 4 refuses a matrix that was already subtracted in Step 3", {
  dir <- file.path(tempdir(), "step4_refuse")
  dir.create(dir, showWarnings = FALSE)
  qc_path <- make_run(dir)
  run_step3(qc_path, dir, "legacy", defer = FALSE)
  expect_error(
    filter_feature_matrix(matrix_path = file.path(dir, "legacy_matrix_mean_log_snr.RDS"),
                        output_path = file.path(dir, "nope.RDS")),
    "defer_background")
})

test_that("the m/z vector passes through Step 4 bit for bit", {
  # Column names are character, so recovering m/z from them costs a unit in the last place.
  # Step 4 must carry the vector Step 3 measured, not rebuild it.
  dir <- file.path(tempdir(), "step4_mz")
  dir.create(dir, showWarnings = FALSE)
  qc_path <- make_run(dir)
  deferred <- run_step3(qc_path, dir, "deferred", defer = TRUE)
  step4 <- filter_feature_matrix(
    matrix_path = file.path(dir, "deferred_matrix_mean_log_snr.RDS"),
    output_path = file.path(dir, "mz_matrix_mean_log_snr.RDS"),
    sample_rule = "per_sample_plain")

  expect_true(all(step4$master_mz %in% deferred$master_mz))
  # and the round trip it must not be doing would perturb at least one value
  round_tripped <- as.numeric(as.character(deferred$master_mz))
  expect_false(identical(round_tripped, deferred$master_mz))
})

test_that("Step 4 refuses a Step 3 output that predates master_mz being carried", {
  dir <- file.path(tempdir(), "step4_oldparams")
  dir.create(dir, showWarnings = FALSE)
  qc_path <- make_run(dir)
  run_step3(qc_path, dir, "deferred", defer = TRUE)
  mat <- file.path(dir, "deferred_matrix_mean_log_snr.RDS")
  params <- readRDS(background_params_path(mat))
  params$master_mz <- NULL
  saveRDS(params, background_params_path(mat))
  expect_error(
    filter_feature_matrix(matrix_path = mat,
                        output_path = file.path(dir, "nope.RDS"),
                        sample_rule = "per_sample_plain"),
    "master_mz")
})


test_that("the deprecated process_feature_matrix name forwards to filter_feature_matrix", {
  expect_true(is.function(process_feature_matrix))
  expect_true(is.function(filter_feature_matrix))
  # the alias body calls the new name, so there is one implementation, not two
  expect_true(any(grepl("filter_feature_matrix", deparse(body(process_feature_matrix)))))
})

test_that("the deprecated name warns once per session", {
  rlang_env <- get(".peakfuser_warned", envir = asNamespace("PeakFuseR"))
  old <- rlang_env$step4
  on.exit(rlang_env$step4 <- old, add = TRUE)
  rlang_env$step4 <- NULL
  expect_warning(PeakFuseR:::warn_once_deprecated_step4(), "renamed to filter_feature_matrix")
  expect_silent(PeakFuseR:::warn_once_deprecated_step4())
})
