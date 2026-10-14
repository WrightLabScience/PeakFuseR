# --- Tests for build_global_reference (Step 2) ---

# Helper: create temp RDS files with mz/snr data
make_test_files <- function(mz_lists, snr_lists, dir) {
  paths <- character(length(mz_lists))
  for (i in seq_along(mz_lists)) {
    path <- file.path(dir, paste0("sample_", i, ".rds"))
    saveRDS(list(mz = mz_lists[[i]], log_snr = snr_lists[[i]]), path)
    paths[i] <- path
  }
  paths
}

test_that("build_global_reference returns correct structure", {
  tmpdir <- withr::local_tempdir()
  mz1 <- c(200.000, 200.001, 300.000, 300.001, 400.000)
  mz2 <- c(200.000, 200.002, 300.000, 300.002, 400.001)
  snr1 <- rep(10, 5)
  snr2 <- rep(10, 5)
  paths <- make_test_files(list(mz1, mz2), list(snr1, snr2), tmpdir)

  result <- build_global_reference(paths, top_n_peaks = 100,
                                   min_frequency_fraction = 0, model_coef_mz = 1e-5)

  expect_true(is.list(result))
  expect_true("mz" %in% names(result))
  expect_true("frequency" %in% names(result))
  expect_equal(length(result$mz), length(result$frequency))
})

test_that("build_global_reference output is sorted ascending", {
  tmpdir <- withr::local_tempdir()
  # Use distinct m/z values with slight offsets to avoid exact ties
  mz1 <- c(400.000, 200.000, 300.000)
  mz2 <- c(400.001, 200.001, 300.001)
  snr1 <- rep(10, 3)
  snr2 <- rep(10, 3)
  paths <- make_test_files(list(mz1, mz2), list(snr1, snr2), tmpdir)

  result <- build_global_reference(paths, top_n_peaks = 100,
                                   min_frequency_fraction = 0, model_coef_mz = 1e-5)

  # Output should be non-decreasing (sorted)
  expect_false(is.unsorted(result$mz))
})

test_that("build_global_reference applies frequency filter", {
  tmpdir <- withr::local_tempdir()
  # 200.0 appears in all 3 files, 500.0 appears in only 1
  mz1 <- c(200.000, 500.000)
  mz2 <- c(200.001)
  mz3 <- c(200.002)
  snr <- rep(10, 2)
  paths <- make_test_files(list(mz1, mz2, mz3),
                           list(snr, 10, 10), tmpdir)

  # min_frequency_fraction = 0.5 => need at least 2 observations
  result <- build_global_reference(paths, top_n_peaks = 100,
                                   min_frequency_fraction = 0.5, model_coef_mz = 1e-5)

  # 200.0 cluster should have 3 observations (pass), 500.0 has 1 (fail)
  expect_true(any(abs(result$mz - 200.0) < 0.01))
  expect_false(any(abs(result$mz - 500.0) < 0.01))
})

test_that("build_global_reference merges nearby peaks across files", {
  tmpdir <- withr::local_tempdir()
  # All files have a peak near 200.0
  mz1 <- c(200.000)
  mz2 <- c(200.001)
  mz3 <- c(200.002)
  paths <- make_test_files(list(mz1, mz2, mz3),
                           list(10, 10, 10), tmpdir)

  result <- build_global_reference(paths, top_n_peaks = 100,
                                   min_frequency_fraction = 0, model_coef_mz = 1e-5)

  # Should merge into 1 reference feature near 200.001
  nearby <- result$mz[abs(result$mz - 200.001) < 0.01]
  expect_length(nearby, 1)
})

test_that("build_global_reference keeps distant peaks separate", {
  tmpdir <- withr::local_tempdir()
  mz1 <- c(200.000, 300.000, 400.000)
  mz2 <- c(200.001, 300.001, 400.001)
  snr <- rep(10, 3)
  paths <- make_test_files(list(mz1, mz2), list(snr, snr), tmpdir)

  result <- build_global_reference(paths, top_n_peaks = 100,
                                   min_frequency_fraction = 0, model_coef_mz = 1e-5)

  # Should have at least 3 distinct reference features
  expect_true(length(result$mz) >= 3)
})

test_that("build_global_reference works with single file", {
  tmpdir <- withr::local_tempdir()
  mz1 <- c(200.0, 300.0, 400.0)
  paths <- make_test_files(list(mz1), list(rep(10, 3)), tmpdir)

  result <- build_global_reference(paths, top_n_peaks = 100,
                                   min_frequency_fraction = 0, model_coef_mz = 1e-5)

  expect_true(length(result$mz) >= 3)
  expect_true(all(result$frequency >= 1))
})

test_that("build_global_reference respects top_n_peaks", {
  tmpdir <- withr::local_tempdir()
  # File with 100 peaks but we only take top 3
  mz1 <- seq(200, 210, length.out = 100)
  snr1 <- seq(1, 100, length.out = 100)
  paths <- make_test_files(list(mz1), list(snr1), tmpdir)

  result <- build_global_reference(paths, top_n_peaks = 3,
                                   min_frequency_fraction = 0, model_coef_mz = 1e-5)

  # Should only use 3 peaks (highest SNR), so at most 3 features
  expect_true(length(result$mz) <= 3)
})
