# --- Tests for join_replicates (Step 3) ---

test_that("join_replicates returns correct output structure", {
  mz_list <- list(c(200.000, 300.000), c(200.001, 300.001))
  snr_list <- list(c(10, 20), c(15, 25))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  expect_true(is.list(result))
  expected_names <- c("mz", "rep_log_snr_matrix", "total_log_snr", "prob", "log_snr",
                      "n_detected", "n_replicates",
                      "n_clusters_pre_ring", "n_clusters_post_ring")
  expect_equal(names(result), expected_names)
  expect_equal(length(result$mz), length(result$total_log_snr))
  expect_equal(length(result$mz), length(result$prob))
  expect_equal(length(result$mz), length(result$log_snr))
  expect_equal(length(result$mz), length(result$n_detected))
})

test_that("join_replicates n_replicates equals input length", {
  mz_list <- list(c(200.0), c(200.0), c(200.0))
  snr_list <- list(c(10), c(10), c(10))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  expect_equal(result$n_replicates, 3L)
})

test_that("join_replicates n_detected values in valid range", {
  mz_list <- list(c(200.0, 300.0), c(200.001, 400.0), c(200.002))
  snr_list <- list(c(10, 10), c(10, 10), c(10))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  expect_true(all(result$n_detected >= 1L))
  expect_true(all(result$n_detected <= 3L))
})

test_that("join_replicates detects feature in all reps", {
  # All reps have a peak near 200.0
  mz_list <- list(c(200.000), c(200.001), c(200.002))
  snr_list <- list(c(10), c(10), c(10))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  # The 200.0 cluster should detect all 3 reps
  idx_200 <- which(abs(result$mz - 200.001) < 0.01)
  expect_length(idx_200, 1)
  expect_equal(result$n_detected[idx_200], 3L)
})

test_that("join_replicates detects feature in one rep only", {
  # 200.0 in all reps, 500.0 in rep 1 only
  mz_list <- list(c(200.000, 500.000), c(200.001), c(200.002))
  snr_list <- list(c(10, 10), c(10), c(10))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  idx_500 <- which(abs(result$mz - 500.0) < 0.01)
  expect_length(idx_500, 1)
  expect_equal(result$n_detected[idx_500], 1L)
})

test_that("min_detected drops single-replicate features but keeps reproducible ones", {
  # 200.0 in all 3 reps (K=3), 500.0 in rep 1 only (K=1)
  mz_list <- list(c(200.000, 500.000), c(200.001), c(200.002))
  snr_list <- list(c(10, 10), c(10), c(10))

  # default (min_detected = 1L): both features present
  kept <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)
  expect_length(which(abs(kept$mz - 500.0) < 0.01), 1)

  # min_detected = 2L: the K=1 feature is dropped, the K=3 feature remains
  filt <- join_replicates(mz_list, snr_list, detection_model = "empirical",
                          model_coef_mz = 1e-5, min_detected = 2L)
  expect_length(which(abs(filt$mz - 500.0) < 0.01), 0)   # single-replicate dropped
  expect_length(which(abs(filt$mz - 200.001) < 0.01), 1) # reproducible retained
  expect_true(all(filt$n_detected >= 2L))
})

test_that("join_replicates merges similar mz across reps", {
  # Peaks near 200.0 from 3 reps should merge to 1 feature
  mz_list <- list(c(200.000), c(200.001), c(200.002))
  snr_list <- list(c(10), c(10), c(10))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  nearby_200 <- sum(abs(result$mz - 200.001) < 0.01)
  expect_equal(nearby_200, 1)
})

test_that("join_replicates keeps distant features separate", {
  mz_list <- list(c(200.000, 300.000, 400.000),
                  c(200.001, 300.001, 400.001))
  snr_list <- list(c(10, 10, 10), c(10, 10, 10))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  n_features <- length(result$mz)
  expect_true(n_features >= 3)
})

test_that("join_replicates SNR is sum across replicates", {
  # Use narrow m/z range so length(windows) < 4 → all data fits in one GMM chunk
  # Group A at 200.000, Group B at 200.100 (well-separated for GMM but same window)
  mz_list <- list(
    c(200.000, 200.001, 200.002, 200.100, 200.101, 200.102),
    c(200.000, 200.001, 200.002, 200.100, 200.101, 200.102)
  )
  snr_list <- list(rep(10, 6), rep(15, 6))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  # Find group A cluster — total SNR = 3×10 + 3×15 = 75
  idx_a <- which(abs(result$mz - 200.001) < 0.01)
  expect_length(idx_a, 1)
  expect_equal(result$total_log_snr[idx_a], 3 * 10 + 3 * 15)
})

test_that("join_replicates empirical detection uses K/N", {
  # Narrow m/z range so all data fits in one GMM chunk
  # Group A at 200.000 (both reps), Group B at 200.100 (rep 1 only)
  mz_list <- list(
    c(200.000, 200.001, 200.002, 200.100, 200.101, 200.102),
    c(200.000, 200.001, 200.002)
  )
  snr_list <- list(rep(10, 6), rep(10, 3))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  # Group A in both reps: prob = 2/2 = 1
  idx_a <- which(abs(result$mz - 200.001) < 0.01)
  expect_length(idx_a, 1)
  expect_equal(result$prob[idx_a], 1.0)

  # Group B in rep 1 only: prob = 1/2 = 0.5
  idx_b <- which(abs(result$mz - 200.101) < 0.01)
  expect_length(idx_b, 1)
  expect_equal(result$prob[idx_b], 0.5)
})

test_that("join_replicates prob values between 0 and 1", {
  set.seed(42)
  mz_list <- list(
    c(200.000 + rnorm(5, 0, 0.0003), 300.000 + rnorm(3, 0, 0.0003)),
    c(200.000 + rnorm(5, 0, 0.0003), 400.000 + rnorm(3, 0, 0.0003)),
    c(200.000 + rnorm(5, 0, 0.0003), 300.000 + rnorm(3, 0, 0.0003))
  )
  snr_list <- lapply(mz_list, function(m) rep(10, length(m)))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  expect_true(all(result$prob >= 0))
  expect_true(all(result$prob <= 1))
})

test_that("join_replicates works with exactly 2 replicates", {
  mz_list <- list(c(200.0, 300.0), c(200.001, 300.001))
  snr_list <- list(c(10, 20), c(15, 25))

  result <- join_replicates(mz_list, snr_list, detection_model = "empirical", model_coef_mz = 1e-5)

  expect_equal(result$n_replicates, 2L)
  expect_true(length(result$mz) >= 2)
})

test_that("join_replicates 2-rep NULL coefficient falls back without crashing", {
  # Regression: initialize_var_coefs_cross_sample returns NA for 2 groups;
  # this previously produced NA variances and crashed the merge loop.
  mz_list <- list(c(200.000, 300.000, 400.000),
                  c(200.001, 300.001, 400.001))
  snr_list <- list(c(10, 12, 14), c(11, 13, 15))

  expect_warning(
    result <- join_replicates(mz_list, snr_list, detection_model = "empirical"),
    "fallback"
  )
  expect_true(is.list(result))
  expect_true(length(result$mz) >= 3)
  expect_equal(result$n_replicates, 2L)
})
