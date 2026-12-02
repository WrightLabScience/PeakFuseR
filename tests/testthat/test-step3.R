# Step 3 joins replicates and aligns samples into one sample-by-feature matrix.

make_qc <- function(dir) {
  set.seed(3)
  mz <- sort(seq(150, 450, length.out = 60))
  write_one <- function(stem, m) {
    p <- file.path(dir, paste0(stem, ".RDS"))
    saveRDS(list(mz = m * (1 + rnorm(length(m), 0, 5e-7)),
                 log_snr = runif(length(m), 1.5, 3.5),
                 obs = rep(1L, length(m))), p)
    p
  }
  rows <- list()
  for (s in 1:2) for (i in 1:3)
    rows[[length(rows) + 1L]] <- data.frame(
      strain1 = s, strain2 = s, replicate_file = write_one(paste0("s", s, "_", i), mz),
      ppm_shift = 0, n_peaks = length(mz), mass_shift = 0,
      n_calibration_matches = 10L, pair_score = 1,
      passes_qc_da = TRUE, passes_qc_ppm = TRUE, passes_qc = TRUE)
  qc_path <- file.path(dir, "qc.csv")
  write.csv(do.call(rbind, rows), qc_path, row.names = FALSE)
  qc_path
}

test_that("build_feature_matrix returns one row per sample group", {
  dir <- withr::local_tempdir()
  out <- file.path(dir, "matrix.RDS")

  suppressMessages(build_feature_matrix(qc_path = make_qc(dir), output_path = out,
                                        min_replicate_peak_frac = 0, join_window_size = 0.2))

  M <- readRDS(out)
  expect_equal(nrow(M), 2)
  expect_gt(ncol(M), 0)
  expect_equal(sort(rownames(M)), c("1/1", "2/2"))
})
