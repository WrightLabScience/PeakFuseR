library(testthat)

test_that("legacy method argument still produces identical score", {
  set.seed(1)
  mz <- sort(runif(50, 100, 200))
  log_snr <- rgamma(50, 2)
  old <- score_replicate_overlap(mz, log_snr, mz + 1e-5, log_snr * 1.01,
                                 method = 3, skip_calibration = TRUE)
  new <- score_replicate_overlap(mz, log_snr, mz + 1e-5, log_snr * 1.01,
                                 metrics = "spectral_entropy", skip_calibration = TRUE)
  expect_equal(old$score, new$score, tolerance = 1e-9)
  expect_equal(old$matches, new$matches)
})

test_that("multi-metric returns named list with all requested metrics", {
  set.seed(1)
  mz <- sort(runif(50, 100, 200))
  log_snr <- rgamma(50, 2)
  res <- score_replicate_overlap(mz, log_snr, mz + 1e-5, log_snr * 1.01,
                                 metrics = c("spectral_entropy", "ccc",
                                             "mae_log_snr", "jaccard"),
                                 skip_calibration = TRUE)
  expect_true(all(c("spectral_entropy", "ccc",
                    "mae_log_snr", "jaccard") %in% names(res$scores)))
  expect_true(res$scores$spectral_entropy >= 0 & res$scores$spectral_entropy <= 1)
  expect_true(res$scores$jaccard >= 0 & res$scores$jaccard <= 1)
  expect_true(is.finite(res$scores$ccc))
  expect_true(res$scores$ccc > 0.95)         # near-identical inputs
  expect_true(res$scores$mae_log_snr < 0.1)
})

test_that("CCC returns NA when too few matches", {
  res <- score_replicate_overlap(c(100), c(5),
                                 c(200, 300), c(5, 6),
                                 metrics = "ccc", skip_calibration = TRUE)
  expect_true(is.na(res$scores$ccc))
})

test_that("unknown metric raises clear error", {
  expect_error(
    score_replicate_overlap(1, 1, 1, 1, metrics = "nonsense",
                            skip_calibration = TRUE),
    regexp = "Unknown metric"
  )
})

