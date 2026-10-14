# --- Tests for 1D GMM code paths (core functions) ---

test_that("calculate_likelihood_fast returns correct structure for 1D input", {
  x <- matrix(c(200.001, 200.002, 200.003, 300.001, 300.002), ncol = 1)
  mc <- 1e-5
  m <- initialize_pars_fast(x, mc)
  result <- calculate_likelihood_fast(m, 1)

  expect_true(is.list(result))
  expect_true(is.numeric(result$total_LL))
  expect_length(result$LL, 5)
  expect_equal(result$distinct_clusters, 5)
  expect_length(result$clusters, 5)
})

test_that("calculate_likelihood_fast 1D singleton LL matches formula", {
  x <- matrix(c(200.0, 300.0), ncol = 1)
  mc <- 1e-5
  m <- initialize_pars_fast(x, mc)
  result <- calculate_likelihood_fast(m, 1)

  # At init, each point = its cluster mean, so Mahalanobis = 0
  # LL = -0.5 * (log(2*pi) + log(sigma_var_x))
  vx1 <- (200.0 * 1e-5)^2
  expected_LL1 <- -0.5 * (log(2 * pi) + log(vx1))
  expect_equal(result$LL[1], expected_LL1, tolerance = 1e-10)

  vx2 <- (300.0 * 1e-5)^2
  expected_LL2 <- -0.5 * (log(2 * pi) + log(vx2))
  expect_equal(result$LL[2], expected_LL2, tolerance = 1e-10)
})

test_that("calculate_likelihood_fast 1D works without sigma_var_y", {
  x <- matrix(c(100.0, 100.001, 100.002), ncol = 1)
  mc <- 1e-5
  m <- initialize_pars_fast(x, mc)
  expect_null(m$sigma_var_y)
  expect_no_error(calculate_likelihood_fast(m, 1))
})

test_that("initialize_pars_fast 1D returns correct structure", {
  x <- matrix(c(200.0, 200.001, 300.0, 300.001), ncol = 1)
  mc <- 1e-5
  m <- initialize_pars_fast(x, mc)

  expect_true(is.list(m))
  expected_names <- c("spec", "mu", "sigma_var_x", "clusters",
                      "point_indices", "model_coefs")
  expect_equal(names(m), expected_names)
  expect_null(m$sigma_var_y)
  expect_equal(ncol(m$spec), 1L)
  expect_equal(ncol(m$mu), 1L)
})

test_that("initialize_pars_fast 1D singleton clusters with correct variance", {
  x <- matrix(c(200.0, 300.0, 400.0), ncol = 1)
  mc <- 1e-5
  m <- initialize_pars_fast(x, mc)

  expect_equal(m$clusters, 1:3)
  expect_length(m$point_indices, 3)
  expect_equal(m$point_indices[[1]], 1L)
  expect_equal(m$point_indices[[2]], 2L)
  # Variance = (mu * coef)^2
  expect_equal(m$sigma_var_x[1], (200.0 * 1e-5)^2, tolerance = 1e-15)
  expect_equal(m$sigma_var_x[2], (300.0 * 1e-5)^2, tolerance = 1e-15)
  expect_equal(m$sigma_var_x[3], (400.0 * 1e-5)^2, tolerance = 1e-15)
})

test_that("find_cluster_indices_windowed uses mz-only distance for 1D", {
  # 2-column matrix: (id, mz)
  reps <- cbind(c(1, 2, 3), c(200.0, 200.001, 300.0))
  result <- find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 3)

  expect_true(is.matrix(result))
  expect_equal(ncol(result), 2L)
  # Closest pair should be clusters 1 and 2 (0.001 Da apart)
  first_pair <- sort(result[1, ])
  expect_equal(first_pair, c(1, 2))
})

test_that("find_cluster_indices_windowed accepts 2-column reps for 1D", {
  reps <- cbind(c(1, 2), c(100.0, 100.005))
  expect_no_error(find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 1))
  result <- find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 1)
  expect_equal(nrow(result), 1L)
})

test_that("merge_clusters_fast 1D computes correct weighted mean", {
  x <- matrix(c(200.000, 200.002, 200.004), ncol = 1)
  mc <- 1e-5
  m <- initialize_pars_fast(x, mc)
  # Cluster reps: 2-column (id, mz)
  cluster_reps <- cbind(1:3, x[, 1])

  # Merge clusters 1 and 2
  m_merged <- merge_clusters_fast(m, cluster_reps, c(1, 2))

  # Weighted mean of 200.000 and 200.002 (each singleton, equal weight)
  expected_mu <- (200.000 + 200.002) / 2
  # Both points should have the merged mean
  merged_points <- which(m_merged$clusters == m_merged$clusters[1])
  expect_equal(m_merged$mu[merged_points[1], 1], expected_mu, tolerance = 1e-10)
})

test_that("merge_clusters_fast 1D does not touch second dimension", {
  x <- matrix(c(200.000, 200.002), ncol = 1)
  mc <- 1e-5
  m <- initialize_pars_fast(x, mc)
  cluster_reps <- cbind(1:2, x[, 1])
  m_merged <- merge_clusters_fast(m, cluster_reps, c(1, 2))
  # mu should still be 1-column
  expect_equal(ncol(m_merged$mu), 1L)
})

test_that("model.fit_fast 1D reduces clusters for tight group", {
  set.seed(42)
  # 10 points in a tight group + 5 points far away
  mz_group1 <- 200.000 + rnorm(10, 0, 0.0005)
  mz_group2 <- 300.000 + rnorm(5, 0, 0.0005)
  x <- matrix(c(mz_group1, mz_group2), ncol = 1)
  mc <- 1e-5
  result <- model.fit_fast(x, mc, sigma_multiplier = 1,
                           mz_penalty = 1, n_dist = 10)

  n_final <- length(unique(result$m$clusters))
  # model.fit_fast merges aggressively (BIC stopping is in run_windowed_gmm)
  # Should merge 15 singletons into fewer clusters
  expect_true(n_final < 15)
  expect_true(n_final >= 1)
})

test_that("model.fit_fast 1D BIC history is valid", {
  set.seed(42)
  mz <- c(200.000, 200.001, 200.002, 300.000, 300.001)
  x <- matrix(mz, ncol = 1)
  mc <- 1e-5
  result <- model.fit_fast(x, mc, sigma_multiplier = 1,
                           mz_penalty = 1, n_dist = 10)

  expect_true(length(result$criterion_values) > 1)
  expect_true(all(is.finite(result$criterion_values)))
  # Distinct clusters should decrease monotonically
  diffs <- diff(result$store_distinct_clusters)
  expect_true(all(diffs <= 0))
})
