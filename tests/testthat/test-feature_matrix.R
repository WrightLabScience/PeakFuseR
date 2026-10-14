# --- Tests for find_true_centroids and find_true_centroids_parallel ---
# Grouping tests pass an explicit model_coef_mz so they do not depend on the
# data-driven coefficient estimate / fallback for tiny inputs.

test_that("find_true_centroids returns data.table with mz and score", {
  mz_vec <- c(200.000, 200.001, 200.002, 300.000, 300.001)
  prob_vec <- c(0.8, 0.9, 0.7, 0.5, 0.6)

  result <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 1e-5)

  expect_true(data.table::is.data.table(result))
  expect_true("mz" %in% names(result))
  expect_true("score" %in% names(result))
  expect_true(nrow(result) >= 1)
})

test_that("find_true_centroids output is sorted by mz", {
  mz_vec <- c(400.0, 200.0, 300.0, 400.001, 200.001, 300.001)
  prob_vec <- rep(0.5, 6)

  result <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 1e-5)

  expect_true(all(diff(result$mz) > 0))
})

test_that("find_true_centroids groups nearby peaks", {
  mz_vec <- c(200.000, 200.001, 200.002)
  prob_vec <- c(0.5, 0.5, 0.5)

  result <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 1e-5)

  # 3 tight points should merge into 1 centroid
  nearby <- sum(abs(result$mz - 200.001) < 0.01)
  expect_equal(nearby, 1)
})

test_that("find_true_centroids separates distant peaks", {
  mz_vec <- c(200.000, 200.001, 300.000, 300.001, 400.000, 400.001)
  prob_vec <- rep(0.5, 6)

  result <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 1e-5)

  expect_true(nrow(result) >= 3)
})

test_that("find_true_centroids score is sum of probabilities per cluster", {
  mz_vec <- c(200.000, 200.001, 200.002)
  prob_vec <- c(0.3, 0.4, 0.5)

  result <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 1e-5)

  # All should be in one cluster, score = 0.3 + 0.4 + 0.5 = 1.2
  idx <- which(abs(result$mz - 200.001) < 0.01)
  expect_equal(result$score[idx], 1.2, tolerance = 1e-10)
})

test_that("find_true_centroids return_assignments gives one row per input point", {
  mz_vec <- c(200.000, 200.001, 200.002, 300.000, 300.001)
  prob_vec <- c(0.8, 0.9, 0.7, 0.5, 0.6)

  res <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 1e-5,
                             return_assignments = TRUE)

  expect_named(res, c("centroids", "assigned"))
  expect_true(all(c("feature", "mz", "score") %in% names(res$centroids)))
  expect_true(all(c("orig_index", "feature", "value") %in% names(res$assigned)))
  expect_equal(nrow(res$assigned), length(mz_vec))
  expect_setequal(res$assigned$orig_index, seq_along(mz_vec))
  expect_true(all(res$assigned$feature %in% res$centroids$feature))
})

test_that("find_true_centroids assignments reconstruct centroid scores", {
  set.seed(11)
  mz_vec <- sort(c(rnorm(30, 200, 0.001), rnorm(30, 400, 0.002)))
  prob_vec <- runif(length(mz_vec))

  res <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 5e-6,
                             return_assignments = TRUE)
  reb <- res$assigned[, .(score = sum(value)), by = feature][order(feature)]
  ref <- res$centroids[order(feature)]

  expect_equal(reb$feature, ref$feature)
  expect_equal(reb$score, ref$score, tolerance = 1e-10)
})

test_that("find_true_centroids default return matches assignment centroids", {
  set.seed(12)
  mz_vec <- sort(c(rnorm(20, 250, 0.001), rnorm(20, 500, 0.002)))
  prob_vec <- runif(length(mz_vec))

  flat <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 5e-6)
  res  <- find_true_centroids(mz_vec, prob_vec, model_coef_mz = 5e-6,
                              return_assignments = TRUE)

  expect_equal(nrow(flat), nrow(res$centroids))
  expect_equal(sort(flat$mz), sort(res$centroids$mz), tolerance = 1e-10)
})

test_that("find_true_centroids_parallel assigns every point exactly once", {
  set.seed(13)
  mz_vec <- sort(c(rnorm(40, 200, 0.001), rnorm(40, 400, 0.002),
                   rnorm(40, 600, 0.002)))
  prob_vec <- runif(length(mz_vec))

  res <- find_true_centroids_parallel(mz_vec, prob_vec, model_coef_mz = 5e-6,
                                      nCores = 2, band_size = 150,
                                      band_buffer = 2, return_assignments = TRUE)

  expect_equal(nrow(res$assigned), length(mz_vec))
  expect_false(as.logical(anyDuplicated(res$assigned$orig_index)))
  expect_true(all(res$assigned$feature %in% res$centroids$feature))
})

test_that("find_true_centroids_parallel non-assignment path returns mz/score", {
  set.seed(14)
  mz_vec <- sort(c(rnorm(30, 200, 0.001), rnorm(30, 500, 0.002)))
  prob_vec <- runif(length(mz_vec))

  out <- find_true_centroids_parallel(mz_vec, prob_vec, model_coef_mz = 5e-6,
                                      nCores = 2, band_size = 200,
                                      band_buffer = 2)
  expect_true(data.table::is.data.table(out))
  expect_true(all(c("mz", "score") %in% names(out)))
  expect_true(all(diff(out$mz) >= 0))
})

# --- map_to_master utility (standalone; not used by build_feature_matrix) ---

test_that("map_to_master maps exact and within-ppm matches, rejects far peaks", {
  master_mz <- c(200.000, 300.000, 400.000)
  # 200.001 is 5 ppm from 200.000 (within 8); 300.1 is ~333 ppm (rejected)
  res <- map_to_master(c(200.000, 200.001, 300.1), c(0.9, 0.7, 0.5),
                       master_mz, ppm = 8)
  expect_length(res, 3)
  expect_equal(res[1], 0.7)   # last matching peak wins on collision at 200.0
  expect_equal(res[2], 0)     # 300.1 rejected -> 300.0 stays 0
  expect_equal(res[3], 0)     # 400.0 unmatched
})

test_that("map_to_master picks nearest master within tolerance", {
  master_mz <- c(200.000, 200.010, 300.000)
  res <- map_to_master(200.002, 0.9, master_mz, ppm = 20)
  expect_equal(res[1], 0.9)   # 200.002 closer to 200.000 than 200.010
  expect_equal(res[2], 0)
})
