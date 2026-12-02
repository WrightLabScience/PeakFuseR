# Step 4 drops what should not be reported from the Step 3 matrix.

make_step3 <- function(dir) {
  set.seed(4)
  sample_mz <- sort(seq(150, 450, length.out = 50))
  blank_mz <- sample_mz[seq(1, 50, by = 5)]          # the background shares every fifth ion
  write_one <- function(stem, m, lo, hi) {
    p <- file.path(dir, paste0(stem, ".RDS"))
    saveRDS(list(mz = m * (1 + rnorm(length(m), 0, 5e-7)),
                 log_snr = runif(length(m), lo, hi),
                 obs = rep(1L, length(m))), p)
    p
  }
  row <- function(s, p, n) data.frame(
    strain1 = s, strain2 = s, replicate_file = p, ppm_shift = 0, n_peaks = n,
    mass_shift = 0, n_calibration_matches = 10L, pair_score = 1,
    passes_qc_da = TRUE, passes_qc_ppm = TRUE, passes_qc = TRUE)
  rows <- list()
  for (s in 1:2) for (i in 1:3)
    rows[[length(rows) + 1L]] <- row(s, write_one(paste0("s", s, "_", i), sample_mz, 2, 4),
                                     length(sample_mz))
  for (i in 1:3)
    rows[[length(rows) + 1L]] <- row(-1L, write_one(paste0("b", i), blank_mz, 1, 2),
                                     length(blank_mz))
  qc_path <- file.path(dir, "qc.csv")
  write.csv(do.call(rbind, rows), qc_path, row.names = FALSE)
  out <- file.path(dir, "m.RDS")
  suppressMessages(build_feature_matrix(qc_path = qc_path, output_path = out,
                                        replicate_matrix_path = file.path(dir, "reps.RDS"),
                                        min_replicate_peak_frac = 0, join_window_size = 0.2))
  out
}

test_that("filter_feature_matrix drops the background and returns only samples", {
  dir <- withr::local_tempdir()
  step3 <- make_step3(dir)
  out <- file.path(dir, "filtered.RDS")

  suppressMessages(filter_feature_matrix(matrix_path = step3, output_path = out,
                                         replicate_matrix_path = file.path(dir, "reps.RDS")))

  M <- readRDS(out)
  expect_equal(nrow(M), 2)
  expect_gt(ncol(M), 0)
})

test_that("a higher snr threshold keeps fewer features", {
  dir <- withr::local_tempdir()
  step3 <- make_step3(dir)
  nfeat <- function(snr) {
    out <- file.path(dir, paste0("f", snr, ".RDS"))
    suppressMessages(filter_feature_matrix(matrix_path = step3, output_path = out,
                                           replicate_matrix_path = file.path(dir, "reps.RDS"),
                                           snr = snr))
    ncol(readRDS(out))
  }
  expect_lt(nfeat(exp(8)), nfeat(0))
})

test_that("the background filter refuses a matrix that is not on the log scale", {
  dir <- withr::local_tempdir()
  step3 <- make_step3(dir)
  params_path <- background_params_path(step3)
  params <- readRDS(params_path)
  params$value_type <- "probability_detected"
  saveRDS(params, params_path)

  expect_error(
    suppressMessages(filter_feature_matrix(matrix_path = step3,
                                           output_path = file.path(dir, "x.RDS"),
                                           replicate_matrix_path = file.path(dir, "reps.RDS"))),
    "log scale")
})
