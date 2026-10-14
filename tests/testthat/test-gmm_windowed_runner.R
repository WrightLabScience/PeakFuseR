# --- Tests using real experimental data fixtures ---

test_that("run_windowed_gmm assigns clusters to all real data points", {
  x <- readRDS(test_path("fixtures", "windowed_gmm_data.rds"))
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(x, mc)

  n <- nrow(x)
  expect_length(result$clusters, n)
  expect_true(all(result$clusters > 0))
  expect_equal(length(result$mz), n)
  expect_equal(length(result$log_snr), n)
})

test_that("run_windowed_gmm handles empty input", {
  data_matrix <- matrix(numeric(0), ncol = 2)
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(data_matrix, mc)
  expect_length(result$clusters, 0)
  expect_length(result$mz, 0)
})

test_that("run_windowed_gmm handles single real point", {
  x <- readRDS(test_path("fixtures", "single_point.rds"))
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(x, mc)
  expect_equal(result$clusters, 1L)
  expect_equal(result$mz, x[1, 1])
})

test_that("run_windowed_gmm handles two real points", {
  x <- readRDS(test_path("fixtures", "two_points.rds"))
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(x, mc)
  expect_length(result$clusters, 2)
  expect_true(all(result$clusters > 0))
})

test_that("run_windowed_gmm preserves original data order", {
  x <- readRDS(test_path("fixtures", "windowed_gmm_data.rds"))
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(x, mc)

  # mz and snr should be returned in original order
  expect_equal(result$mz, as.numeric(x[, 1]))
  expect_equal(result$log_snr, as.numeric(x[, 2]))
})

test_that("run_windowed_gmm respects window_size parameter on real data", {
  x <- readRDS(test_path("fixtures", "windowed_gmm_data.rds"))
  mc <- c(1e-5, 0.1)

  result_small <- run_windowed_gmm(x, mc, window_size = 0.05)
  result_large <- run_windowed_gmm(x, mc, window_size = 0.5)

  # Both should assign all points
  expect_true(all(result_small$clusters > 0))
  expect_true(all(result_large$clusters > 0))
})

test_that("run_windowed_gmm produces fewer clusters than points on real data", {
  x <- readRDS(test_path("fixtures", "windowed_gmm_data.rds"))
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(x, mc)

  # With 88 real points, GMM should merge many into clusters
  n_clusters <- length(unique(result$clusters))
  expect_true(n_clusters < nrow(x))
  expect_true(n_clusters >= 1)
})

test_that("run_windowed_gmm on three real points", {
  x <- readRDS(test_path("fixtures", "three_points.rds"))
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(x, mc)
  expect_length(result$clusters, 3)
  expect_true(all(result$clusters > 0))
})

test_that("run_windowed_gmm on large cluster subset", {
  x <- readRDS(test_path("fixtures", "large_cluster.rds"))
  # Subsample to keep test fast
  if (nrow(x) > 100) {
    set.seed(42)
    idx <- sort(sample(nrow(x), 100))
    x <- x[idx, , drop = FALSE]
  }
  mc <- c(1e-5, 0.1)
  result <- run_windowed_gmm(x, mc)
  expect_length(result$clusters, nrow(x))
  expect_true(all(result$clusters > 0))
})

test_that("run_windowed_gmm handles unsorted input correctly", {
  x <- readRDS(test_path("fixtures", "windowed_gmm_data.rds"))
  # Reverse the order
  x_rev <- x[nrow(x):1, , drop = FALSE]
  mc <- c(1e-5, 0.1)

  result_orig <- run_windowed_gmm(x, mc)
  result_rev <- run_windowed_gmm(x_rev, mc)

  # Both should assign all points
  expect_true(all(result_orig$clusters > 0))
  expect_true(all(result_rev$clusters > 0))

  # The mz values should match the input order
  expect_equal(result_rev$mz, as.numeric(x_rev[, 1]))
})
