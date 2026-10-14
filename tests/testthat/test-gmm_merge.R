# --- Tests using real experimental data fixtures ---

test_that("find_cluster_indices_windowed returns matrix with 2 columns on real data", {
  x <- readRDS(test_path("fixtures", "merge_two_groups.rds"))
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)
  reps <- cbind(1:nrow(x), m$mu[, 1], m$mu[, 2])
  result <- find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 5)
  expect_true(is.matrix(result))
  expect_equal(ncol(result), 2)
  expect_true(nrow(result) <= 5)
})

test_that("find_cluster_indices_windowed returns empty for 1 cluster", {
  reps <- cbind(1, 100, 5)
  result <- find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 3)
  expect_equal(nrow(result), 0)
})

test_that("find_cluster_indices_windowed returns closest pair first", {
  # Two very close clusters and one far away
  reps <- cbind(1:3, c(100, 100.001, 200), c(5, 5, 5))
  result <- find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 3)
  # First pair should be clusters 1 and 2 (closest in mz)
  first_pair <- sort(result[1, ])
  expect_equal(first_pair, c(1, 2))
})

test_that("merge_clusters_fast larger absorbs smaller on real data", {
  x <- readRDS(test_path("fixtures", "three_points.rds"))
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)

  # Merge clusters 1 and 3 first (gives cluster 1 two points)
  reps <- cbind(1:3, m$mu[, 1], m$mu[, 2])
  m <- merge_clusters_fast(m, reps, c(1, 3))

  # Now cluster 1 has 2 points, cluster 2 has 1
  expect_length(m$point_indices[[1]], 2)
  expect_null(m$point_indices[[3]])
  expect_equal(m$clusters[3], 1L)  # Point 3 now assigned to cluster 1
})

test_that("merge_clusters_fast updates weighted means", {
  x <- matrix(c(100, 200, 5, 5), ncol = 2)
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)
  reps <- cbind(1:2, m$mu[, 1], m$mu[, 2])

  m <- merge_clusters_fast(m, reps, c(1, 2))

  # With equal-size clusters, weighted mean = simple mean
  expect_equal(m$mu[1, 1], 150, tolerance = 1e-10)
  expect_equal(m$mu[2, 1], 150, tolerance = 1e-10)
  expect_equal(m$mu[1, 2], 5, tolerance = 1e-10)
})

test_that("merge_clusters_fast on real two-group data", {
  x <- readRDS(test_path("fixtures", "merge_two_groups.rds"))
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)
  reps <- cbind(1:nrow(x), m$mu[, 1], m$mu[, 2])

  # Find the closest pair and merge them
  pairs <- find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 1)
  m <- merge_clusters_fast(m, reps, pairs[1, ])

  # After merge, one cluster should be gone
  expect_true(length(unique(m$clusters)) < nrow(x))
  # All points should still be assigned
  expect_true(all(m$clusters > 0))
})

test_that("merge_clusters_fast preserves total point count", {
  x <- readRDS(test_path("fixtures", "gmm_fit_clusters.rds"))
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)
  reps <- cbind(1:nrow(x), m$mu[, 1], m$mu[, 2])

  pairs <- find_cluster_indices_windowed(reps, multiplier = 1, n_dist = 3)

  for (j in seq_len(min(3, nrow(pairs)))) {
    m <- merge_clusters_fast(m, reps, pairs[j, ])
    # Update reps for the next iteration (keep track of surviving cluster)
    surviving <- if (!is.null(m$point_indices[[pairs[j, 1]]])) pairs[j, 1] else pairs[j, 2]
    any_pt <- m$point_indices[[surviving]][1]
    row_surv <- which(reps[, 1] == surviving)
    reps[row_surv, 2] <- m$mu[any_pt, 1]
    reps[row_surv, 3] <- m$mu[any_pt, 2]
    gone <- if (surviving == pairs[j, 1]) pairs[j, 2] else pairs[j, 1]
    reps <- reps[reps[, 1] != gone, , drop = FALSE]
  }

  # Total points across all non-null clusters should equal nrow(x)
  total_pts <- sum(vapply(m$point_indices, function(pi) {
    if (is.null(pi)) 0L else length(pi)
  }, integer(1)))
  expect_equal(total_pts, nrow(x))
})
