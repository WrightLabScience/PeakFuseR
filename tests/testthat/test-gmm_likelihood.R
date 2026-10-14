# --- Tests using real experimental data fixtures ---

test_that("calculate_likelihood_fast returns correct structure on real data", {
  x <- readRDS(test_path("fixtures", "two_points.rds"))
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)
  result <- calculate_likelihood_fast(m, c(1, 1))

  expect_true(is.list(result))
  expect_true(is.numeric(result$total_LL))
  expect_length(result$LL, 2)
  expect_equal(result$distinct_clusters, 2)
})

test_that("singleton clusters have maximum likelihood (zero Mahalanobis) on real data", {
  x <- readRDS(test_path("fixtures", "likelihood_tight_cluster.rds"))
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)
  result <- calculate_likelihood_fast(m, c(1, 1))

  # At initialization, each point IS its cluster mean, so Mahalanobis dist = 0
  # LL should be -0.5 * (2*log(2*pi) + log(vx*vy) + 0)
  vx1 <- (as.numeric(x[1, 1]) * mc[1])^2
  vy1 <- mc[2]^2
  expected_LL1 <- unname(-0.5 * (2 * log(2 * pi) + log(vx1 * vy1)))
  expect_equal(result$LL[1], expected_LL1, tolerance = 1e-10)
})

test_that("likelihood on real GMM data is finite", {
  x <- readRDS(test_path("fixtures", "gmm_fit_clusters.rds"))
  mc <- c(1e-5, 0.1)
  m <- initialize_pars_fast(x, mc)
  result <- calculate_likelihood_fast(m, c(1, 1))

  expect_true(is.finite(result$total_LL))
  expect_true(all(is.finite(result$LL)))
  expect_equal(result$distinct_clusters, nrow(x))
})

test_that("AIC_BIC returns BIC by default", {
  result <- AIC_BIC(loglik = -100, nParams = 5, nObs = 50)
  expected <- -2 * (-100) + log(50) * 5
  expect_equal(result, expected)
})

test_that("AIC_BIC returns AIC when requested", {
  result <- AIC_BIC(loglik = -100, nParams = 5, nObs = 50, metric = "AIC")
  expected <- -2 * (-100) + 2 * 5
  expect_equal(result, expected)
})

test_that("AIC_BIC returns AICc when requested", {
  result <- AIC_BIC(loglik = -100, nParams = 5, nObs = 50, metric = "AICc")
  expected_aic <- -2 * (-100) + 2 * 5
  expected_correction <- (2 * 5 * (5 + 1)) / (50 - 5 - 1)
  expect_equal(result, expected_aic + expected_correction)
})

test_that("AIC_BIC AICc uses safe-large penalty when nObs - nParams - 1 <= 0", {
  # nObs = 5, nParams = 10 -> denominator = 5 - 10 - 1 = -6, must not divide
  result <- AIC_BIC(loglik = -50, nParams = 10, nObs = 5, metric = "AICc")
  aic <- -2 * (-50) + 2 * 10
  expect_equal(result, aic + 1e6)
})

test_that("AIC_BIC AICc approaches AIC for large nObs", {
  # With many observations, the small-sample correction should vanish
  large_n <- 100000
  aic  <- AIC_BIC(loglik = -100, nParams = 5, nObs = large_n, metric = "AIC")
  aicc <- AIC_BIC(loglik = -100, nParams = 5, nObs = large_n, metric = "AICc")
  expect_equal(aicc, aic, tolerance = 1e-2)
})

test_that("AIC_BIC invalid metric errors", {
  # Until 4.0.0 this returned the character string "Function only provides AIC, BIC,
  # or AICc", which callers passed to which.min() -- so a typo'd metric silently
  # changed the selected cluster count instead of failing. See test-custom_ic.R.
  expect_error(AIC_BIC(-100, 5, 50, "INVALID"), "must be")
})

test_that("AIC_BIC vectorized over loglik/nParams", {
  lls <- c(-100, -90, -80)
  nps <- c(10, 8, 6)
  result <- AIC_BIC(lls, nps, 50, "BIC")
  expect_length(result, 3)
  expect_equal(result[1], -2 * (-100) + log(50) * 10)
})

test_that("AIC_BIC AICc vectorizes correctly", {
  lls <- c(-100, -90, -80)
  nps <- c(4, 6, 8)
  nObs <- 50
  result <- AIC_BIC(lls, nps, nObs, "AICc")
  expect_length(result, 3)
  expected_2 <- -2 * (-90) + 2 * 6 + (2 * 6 * 7) / (nObs - 6 - 1)
  expect_equal(result[2], expected_2)
})
