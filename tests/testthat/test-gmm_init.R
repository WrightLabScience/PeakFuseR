# --- Fixtures loaded from real experimental data ---

test_that("initialize_var_coefs_fast returns length-2 numeric on real data", {
  x <- readRDS(test_path("fixtures", "init_valid_clusters.rds"))
  result <- initialize_var_coefs_fast(x, interval_size = 0.05,
                                      min_uniq_points_thresh = 2,
                                      max_uniq_points_thresh = 25,
                                      clus_log_snr_thresh = 3)
  expect_length(result, 2)
  expect_true(is.numeric(result))
  expect_false(any(is.na(result)))
  # mz relative SD should be tiny (sub-ppm); snr SD should be positive
  expect_true(result[1] > 0)
  expect_true(result[2] > 0)
})

test_that("initialize_var_coefs_fast warns on no valid windows (low SNR data)", {
  x <- readRDS(test_path("fixtures", "init_low_snr.rds"))
  expect_warning(
    result <- initialize_var_coefs_fast(x, clus_log_snr_thresh = 5),
    "No valid windows"
  )
  expect_true(all(is.na(result)))
})

test_that("initialize_var_coefs_fast rejects non-logged SNR", {
  x <- readRDS(test_path("fixtures", "init_valid_clusters.rds"))
  # Exponentiate to get raw SNR (will exceed 12)
  x_raw <- x
  x_raw[, 2] <- exp(x_raw[, 2])
  expect_error(initialize_var_coefs_fast(x_raw), "logged")
})

test_that("initialize_var_coefs_fast accepts vector input as 1D mode", {
  # Vectors are coerced to 1-column matrix (1D mode)
  result <- initialize_var_coefs_fast(c(100.001, 100.002, 100.003, 200.001, 200.002))
  expect_length(result, 1L)
})

test_that("initialize_var_coefs_fast model coefs are consistent with real data", {
  x <- readRDS(test_path("fixtures", "init_valid_clusters.rds"))
  mc <- initialize_var_coefs_fast(x, interval_size = 0.05,
                                   min_uniq_points_thresh = 2,
                                   max_uniq_points_thresh = 25,
                                   clus_log_snr_thresh = 3)
  # For mass spec data, relative mz SD should be < 1e-3
  # and SNR SD should be < 5 (log scale)
  expect_true(mc[1] < 1e-3)
  expect_true(mc[2] < 5)
})

test_that("initialize_pars_fast returns correct structure on real data", {
  x <- readRDS(test_path("fixtures", "three_points.rds"))
  mc <- c(1e-5, 0.1)
  result <- initialize_pars_fast(x, mc)

  expect_true(is.list(result))
  expect_equal(names(result),
               c("spec", "mu", "sigma_var_x", "sigma_var_y",
                 "clusters", "point_indices", "model_coefs"))
  expect_equal(nrow(result$spec), 3)
  expect_equal(result$clusters, 1:3)
  expect_length(result$point_indices, 3)
  expect_equal(result$point_indices[[2]], 2L)
})

test_that("initialize_pars_fast variance is relative to mz", {
  # Use two points at different m/z to verify scaling
  x <- matrix(c(100, 200, 5, 5), ncol = 2)
  mc <- c(0.001, 0.5)
  result <- initialize_pars_fast(x, mc)
  # var_x = (mz * mc[1])^2, so var for mz=200 should be 4x that for mz=100
  expect_equal(result$sigma_var_x[2] / result$sigma_var_x[1], 4)
})

test_that("initialize_pars_fast works on real GMM input data", {
  x <- readRDS(test_path("fixtures", "gmm_fit_clusters.rds"))
  mc <- c(1e-5, 0.1)
  result <- initialize_pars_fast(x, mc)

  # Every point is its own cluster at init
  expect_equal(length(result$clusters), nrow(x))
  expect_equal(length(unique(result$clusters)), nrow(x))
  # mu should equal the input data at init
  expect_equal(result$mu, x)
  # All variances should be positive
  expect_true(all(result$sigma_var_x > 0))
  expect_true(all(result$sigma_var_y > 0))
})
