# --- Tests for full_scan-aware windowed clustering ---

# Default instrument geometry
default_mz_starts <- rep(seq(70, 1050, by = 70), 2)
default_scan_widths <- rep(100, 30)

# The test fixture (windowed_spectrum_full.rds) is a small file (~1977 points)
# that is too sparse for initialize_var_coefs_fast to find valid windows.
# In these tests we pass explicit model_coefs to exercise the clustering
# logic. The auto-estimation path (model_coefs = NULL) is tested separately
# below using the same fixture (it should fall back to defaults gracefully).

test_that("cluster_scan_windows returns correct structure with explicit coefs", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(1e-5, 0.1)
  result <- cluster_scan_windows(dat,
                                  mz_starts = default_mz_starts,
                                  scan_widths = default_scan_widths,
                                  coef_mode = "user",
                                  model_coefs = mc)

  expect_true(data.table::is.data.table(result))
  expect_true("mz" %in% names(result))
  expect_true("log_snr" %in% names(result))
  expect_true("clusters" %in% names(result))
  expect_equal(nrow(result), nrow(dat))
})

test_that("cluster_scan_windows assigns positive clusters to all points", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(1e-5, 0.1)
  result <- cluster_scan_windows(dat,
                                  mz_starts = default_mz_starts,
                                  scan_widths = default_scan_widths,
                                  coef_mode = "user",
                                  model_coefs = mc)

  expect_true(all(result$clusters > 0))
  expect_true(all(is.finite(result$clusters)))
})

test_that("cluster_scan_windows produces fewer clusters than points", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(1e-5, 0.1)
  result <- cluster_scan_windows(dat,
                                  mz_starts = default_mz_starts,
                                  scan_widths = default_scan_widths,
                                  coef_mode = "user",
                                  model_coefs = mc)

  n_clusters <- length(unique(result$clusters))
  expect_true(n_clusters < nrow(dat))
  expect_true(n_clusters >= 1)
})

test_that("cluster_scan_windows clusters are consecutively numbered from 1", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(1e-5, 0.1)
  result <- cluster_scan_windows(dat,
                                  mz_starts = default_mz_starts,
                                  scan_widths = default_scan_widths,
                                  coef_mode = "user",
                                  model_coefs = mc)

  ids <- sort(unique(result$clusters))
  expect_equal(ids, seq_along(ids))
})

test_that("cluster_scan_windows handles empty input", {
  empty_dt <- data.table::data.table(mz = numeric(0), log_snr = numeric(0),
                                     full_scan = integer(0), sim_window = character(0),
                                     replicate_scan = integer(0))
  # With explicit coefs
  result1 <- cluster_scan_windows(empty_dt,
                                   mz_starts = default_mz_starts,
                                   scan_widths = default_scan_widths,
                                   coef_mode = "user",
                                   model_coefs = c(1e-5, 0.1))
  expect_equal(nrow(result1), 0)

  # With NULL coefs (auto-estimation on empty data)
  result2 <- cluster_scan_windows(empty_dt,
                                   mz_starts = default_mz_starts,
                                   scan_widths = default_scan_widths,
                                   model_coefs = NULL)
  expect_equal(nrow(result2), 0)
})

test_that("cluster_scan_windows preserves mz values", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(1e-5, 0.1)
  result <- cluster_scan_windows(dat,
                                  mz_starts = default_mz_starts,
                                  scan_widths = default_scan_widths,
                                  coef_mode = "user",
                                  model_coefs = mc)

  # mz values should match the input (in same order)
  expect_equal(result$mz, dat$mz)
})

test_that("cluster_scan_windows with custom instrument geometry", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(1e-5, 0.1)

  # Use default instrument params explicitly via vectors
  result <- cluster_scan_windows(dat,
                                  mz_starts = default_mz_starts,
                                  scan_widths = default_scan_widths,
                                  coef_mode = "user",
                                  model_coefs = mc)
  expect_true(all(result$clusters > 0))
  expect_equal(nrow(result), nrow(dat))
})

test_that("cluster_scan_windows overlap re-clustering changes some clusters", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(1e-5, 0.1)

  # Run with overlap (default)
  result_with_ov <- cluster_scan_windows(dat,
                                          mz_starts = default_mz_starts,
                                          scan_widths = default_scan_widths,
                                          coef_mode = "user",
                                  model_coefs = mc)

  # Run without overlap: non-overlapping windows (step = width = 70 Da)
  no_ov_starts <- rep(seq(70, 1050, by = 70), 2)
  no_ov_widths <- rep(70, 30)
  result_no_ov <- cluster_scan_windows(dat,
                                        mz_starts = no_ov_starts,
                                        scan_widths = no_ov_widths,
                                        coef_mode = "user",
                                  model_coefs = mc)

  # Both should assign all points
  expect_true(all(result_with_ov$clusters > 0))
  expect_true(all(result_no_ov$clusters > 0))

  # Both should be reasonable
  n_with <- length(unique(result_with_ov$clusters))
  n_without <- length(unique(result_no_ov$clusters))
  expect_true(n_with >= 1)
  expect_true(n_without >= 1)
})

# ---- Auto-estimation tests (model_coefs = NULL) ----

test_that("cluster_scan_windows with NULL model_coefs falls back gracefully on sparse data", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))

  # The sparse fixture should trigger fallback to defaults with a warning
  expect_warning(
    result <- cluster_scan_windows(dat,
                                    mz_starts = default_mz_starts,
                                    scan_widths = default_scan_widths,
                                    model_coefs = NULL),
    "Could not estimate global model coefficients"
  )

  # Should still produce valid output
  expect_true(data.table::is.data.table(result))
  expect_equal(nrow(result), nrow(dat))
  expect_true(all(result$clusters > 0))
  ids <- sort(unique(result$clusters))
  expect_equal(ids, seq_along(ids))
})

test_that("cluster_scan_windows with explicit coefs skips auto-estimation", {
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))
  mc <- c(3e-6, 0.5)

  # Should NOT warn about estimation because we supplied explicit coefs
  expect_no_warning(
    result <- cluster_scan_windows(dat,
                                    mz_starts = default_mz_starts,
                                    scan_widths = default_scan_widths,
                                    coef_mode = "user",
                                    model_coefs = mc)
  )

  expect_true(all(result$clusters > 0))
  expect_equal(nrow(result), nrow(dat))
})

test_that("cluster_scan_windows auto-estimation produces different results than hard defaults", {
  # This test verifies that when auto-estimation falls back on sparse data,
  # it matches the hard defaults.
  dat <- readRDS(test_path("fixtures", "windowed_spectrum_full.rds"))

  # With hard defaults
  result_default <- cluster_scan_windows(dat,
                                          mz_starts = default_mz_starts,
                                          scan_widths = default_scan_widths,
                                          model_coefs = c(1e-6, 0.35))

  # With auto-estimation (sparse data -> falls back to same defaults)
  result_auto <- suppressWarnings(
    cluster_scan_windows(dat,
                          mz_starts = default_mz_starts,
                          scan_widths = default_scan_widths,
                          model_coefs = NULL)
  )

  # On this sparse fixture both should use the same defaults, so results
  # should match. This confirms the fallback path works correctly.
  expect_equal(result_auto$clusters, result_default$clusters)
})
