# --- Tests using real experimental data fixtures ---

test_that("model.fit_fast converges to fewer clusters on real data", {
  x <- readRDS(test_path("fixtures", "gmm_fit_clusters.rds"))
  mc <- initialize_var_coefs_fast(x, min_uniq_points_thresh = 2,
                                   max_uniq_points_thresh = 25,
                                   clus_log_snr_thresh = 2)
  if (any(is.na(mc))) mc <- c(1e-5, 0.1)

  result <- model.fit_fast(x, mc, sigma_multiplier = c(1, 1),
                           mz_penalty = 1, n_dist = 10)

  expect_true(is.list(result))
  expect_true(length(result$criterion_values) > 1)
  # Should converge to fewer clusters than we started with
  expect_true(tail(result$store_distinct_clusters, 1) < nrow(x))
})

test_that("model.fit_fast returns correct structure on real data", {
  x <- readRDS(test_path("fixtures", "gmm_fit_clusters.rds"))
  mc <- c(1e-5, 0.1)
  result <- model.fit_fast(x, mc, c(1, 1), 1, 5)

  expect_true("m" %in% names(result))
  expect_true("LL_hist" %in% names(result))
  expect_true("store_cluster_assignments" %in% names(result))
  expect_true("store_distinct_clusters" %in% names(result))
  expect_true("criterion_values" %in% names(result))
  expect_length(result$criterion_values, length(result$LL_hist))
})

test_that("model.fit_fast with 2 real points doesn't crash", {
  x <- readRDS(test_path("fixtures", "two_points.rds"))
  mc <- c(1e-5, 0.1)
  result <- model.fit_fast(x, mc, c(1, 1), 1, 5)
  expect_true(is.list(result))
  expect_true(length(result$criterion_values) >= 1)
})

test_that("BIC history length matches LL history on real data", {
  x <- readRDS(test_path("fixtures", "gmm_fit_clusters.rds"))
  mc <- c(1e-5, 0.1)
  result <- model.fit_fast(x, mc, c(1, 1), 1, 10)
  expect_equal(length(result$criterion_values), length(result$LL_hist))
  expect_equal(length(result$store_cluster_assignments), length(result$LL_hist))
})

test_that("model.fit_fast with 3 real points produces valid output", {
  x <- readRDS(test_path("fixtures", "three_points.rds"))
  mc <- c(1e-5, 0.1)
  result <- model.fit_fast(x, mc, c(1, 1), 1, 5)
  expect_true(is.list(result))
  # Should start with 3 clusters, end with 1 or 2
  expect_equal(result$store_distinct_clusters[1], 3)
  expect_true(tail(result$store_distinct_clusters, 1) <= 3)
})

test_that("model.fit_fast on large cluster converges", {
  x <- readRDS(test_path("fixtures", "large_cluster.rds"))
  # Subsample if too large (keep test fast)
  if (nrow(x) > 80) {
    set.seed(42)
    idx <- sort(sample(nrow(x), 80))
    x <- x[idx, , drop = FALSE]
  }
  mc <- c(1e-5, 0.1)
  result <- model.fit_fast(x, mc, c(1, 1), 1, 10)
  expect_true(is.list(result))
  expect_true(length(result$criterion_values) > 1)
  # Should reduce significantly
  expect_true(tail(result$store_distinct_clusters, 1) < nrow(x) / 2)
})

test_that("model.fit_fast cluster assignments cover all points", {
  x <- readRDS(test_path("fixtures", "merge_two_groups.rds"))
  mc <- c(1e-5, 0.1)
  result <- model.fit_fast(x, mc, c(1, 1), 1, 5, keep_all_assignments = TRUE)

  # Every step's cluster assignment vector should cover all points
  for (i in seq_along(result$store_cluster_assignments)) {
    clus <- result$store_cluster_assignments[[i]]
    expect_length(clus, nrow(x))
    expect_true(all(clus > 0))
  }
})

test_that("the retained assignment matches the full history at the chosen iteration", {
  x <- readRDS(test_path("fixtures", "merge_two_groups.rds"))
  mc <- c(1e-5, 0.1)
  full <- model.fit_fast(x, mc, c(1, 1), 1, 5, keep_all_assignments = TRUE)
  lean <- model.fit_fast(x, mc, c(1, 1), 1, 5)
  expect_identical(lean$criterion_values, full$criterion_values)
  ind <- which.min(full$criterion_values)
  expect_identical(lean$store_cluster_assignments[[ind]],
                   full$store_cluster_assignments[[ind]])
  expect_length(lean$store_cluster_assignments, length(full$store_cluster_assignments))
})
