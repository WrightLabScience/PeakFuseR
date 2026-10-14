# --- Tests for 1D windowed GMM runner ---

test_that("run_windowed_gmm 1D returns correct structure for empty input", {
  x <- matrix(numeric(0), ncol = 1)
  mc <- 1e-5
  result <- run_windowed_gmm(x, mc)

  expect_equal(names(result), c("mz", "clusters"))
  expect_length(result$mz, 0)
  expect_length(result$clusters, 0)
})

test_that("run_windowed_gmm 1D single point returns cluster 1", {
  x <- matrix(200.0, ncol = 1)
  mc <- 1e-5
  result <- run_windowed_gmm(x, mc)

  expect_equal(result$clusters, 1L)
  expect_equal(result$mz, 200.0)
})

test_that("run_windowed_gmm 1D two points returns 2 clusters", {
  x <- matrix(c(200.0, 300.0), ncol = 1)
  mc <- 1e-5
  result <- run_windowed_gmm(x, mc)

  expect_length(result$clusters, 2)
  expect_true(all(result$clusters > 0))
})

test_that("run_windowed_gmm 1D groups well-separated peaks", {
  set.seed(42)
  mz <- c(200.000 + rnorm(5, 0, 0.0003),
          300.000 + rnorm(5, 0, 0.0003),
          400.000 + rnorm(5, 0, 0.0003))
  x <- matrix(mz, ncol = 1)
  mc <- 1e-5
  result <- run_windowed_gmm(x, mc)

  n_clusters <- length(unique(result$clusters))
  # 3 well-separated groups should produce close to 3 clusters
  expect_true(n_clusters >= 3)
  expect_true(n_clusters <= 6)
})

test_that("run_windowed_gmm 1D preserves input order", {
  mz <- c(300.0, 200.0, 400.0, 100.0)
  x <- matrix(mz, ncol = 1)
  mc <- 1e-5
  result <- run_windowed_gmm(x, mc)

  expect_equal(result$mz, mz)
})

test_that("run_windowed_gmm 1D result has no snr element", {
  x <- matrix(c(200.0, 200.001, 300.0), ncol = 1)
  mc <- 1e-5
  result <- run_windowed_gmm(x, mc)

  expect_equal(names(result), c("mz", "clusters"))
  expect_null(result$snr)
})

test_that("run_windowed_gmm_1d basic usage produces valid clusters", {
  mz <- c(200.000, 200.001, 200.002, 300.000, 300.001)
  result <- run_windowed_gmm_1d(mz, model_coef_mz = 1e-5)

  expect_length(result$clusters, 5)
  expect_true(all(result$clusters > 0))
  expect_equal(names(result), c("mz", "clusters"))
})

test_that("run_windowed_gmm_1d auto-estimates model_coef when NULL", {
  set.seed(42)
  # Enough points to have valid windows for variance estimation
  mz <- c(200.000 + rnorm(20, 0, 0.0003),
          200.100 + rnorm(20, 0, 0.0003),
          200.200 + rnorm(20, 0, 0.0003))
  expect_no_error(result <- run_windowed_gmm_1d(mz, model_coef_mz = NULL))
  expect_length(result$clusters, 60)
  expect_true(all(result$clusters > 0))
})

test_that("run_windowed_gmm_1d merges tight points", {
  mz <- c(200.0000, 200.0001, 200.0002)
  result <- run_windowed_gmm_1d(mz, model_coef_mz = 1e-5)

  n_clusters <- length(unique(result$clusters))
  # Points 0.1 mDa apart should merge
  expect_true(n_clusters <= 2)
})

test_that("run_windowed_gmm_1d separates distant points", {
  mz <- c(200.0, 300.0, 400.0)
  result <- run_windowed_gmm_1d(mz, model_coef_mz = 1e-5)

  n_clusters <- length(unique(result$clusters))
  expect_equal(n_clusters, 3)
})
