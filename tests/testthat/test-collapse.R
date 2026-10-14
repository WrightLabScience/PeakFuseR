test_that("collapse_peaks returns empty for empty input", {
  res <- collapse_peaks(numeric(0), numeric(0), ppm = 5)
  expect_equal(res$mz, numeric(0))
  expect_equal(res$log_snr, numeric(0))
  expect_equal(res$obs, integer(0))
})

test_that("collapse_peaks returns single peak unchanged", {
  res <- collapse_peaks(100.0, 50.0, ppm = 5)
  expect_equal(res$mz, 100.0)
  expect_equal(res$log_snr, 50.0)
  expect_equal(res$obs, 1L)
})

test_that("collapse_peaks merges two peaks within ppm", {
  # Two peaks 2 ppm apart at m/z ~200
  mz <- c(200.0000, 200.0004)  # 2 ppm apart
  snr <- c(100, 100)
  res <- collapse_peaks(mz, snr, ppm = 3)
  expect_length(res$mz, 1)
  expect_equal(res$log_snr, 100)  # mean of (100, 100)
  expect_equal(res$obs, 2L)
  # Weighted mean should be midpoint when equal SNR
  expect_equal(res$mz, mean(mz), tolerance = 1e-8)
})

test_that("collapse_peaks keeps peaks beyond ppm separate", {
  mz <- c(100.0, 100.01)  # ~100 ppm apart
  snr <- c(50, 50)
  res <- collapse_peaks(mz, snr, ppm = 5)
  expect_length(res$mz, 2)
  expect_equal(res$obs, c(1L, 1L))
})

test_that("collapse_peaks computes SNR-weighted mean correctly", {
  mz <- c(200.0000, 200.0002)  # 1 ppm apart
  snr <- c(300, 100)
  res <- collapse_peaks(mz, snr, ppm = 3)
  expect_length(res$mz, 1)
  expected_mz <- (300 * 200.0000 + 100 * 200.0002) / 400
  expect_equal(res$mz, expected_mz, tolerance = 1e-10)
  expect_equal(res$log_snr, 200)  # mean of (300, 100)
  expect_equal(res$obs, 2L)
})

test_that("collapse_peaks handles unordered input", {
  mz <- c(300.0, 100.0, 200.0)
  snr <- c(10, 20, 30)
  res <- collapse_peaks(mz, snr, ppm = 0)
  expect_equal(res$mz, c(100.0, 200.0, 300.0))
  expect_equal(res$log_snr, c(20, 30, 10))
})

test_that("collapse_peaks errors on mismatched lengths", {
  expect_error(collapse_peaks(c(1, 2), c(1, 2, 3)), "same length")
})

test_that("collapse_peaks chain-merges sequential close peaks", {
  # Three peaks that should all merge (each within ppm of previous)
  mz <- c(500.0000, 500.0010, 500.0020)  # ~2 ppm steps
  snr <- c(100, 100, 100)
  res <- collapse_peaks(mz, snr, ppm = 5)
  expect_length(res$mz, 1)
  expect_equal(res$log_snr, 100)  # mean of (100, 100, 100)
  expect_equal(res$obs, 3L)
})

test_that("collapse_peaks averages SNR correctly for chain merges", {
  # Verify correct running mean (not /2 bias) for 3+ peaks
  mz <- c(500.0000, 500.0010, 500.0020)  # ~2 ppm steps
  snr <- c(6, 3, 3)
  res <- collapse_peaks(mz, snr, ppm = 5)
  expect_length(res$mz, 1)
  expect_equal(res$log_snr, 4)  # mean of (6, 3, 3) = 12/3 = 4
  expect_equal(res$obs, 3L)
})
