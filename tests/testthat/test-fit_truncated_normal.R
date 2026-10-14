test_that("fit_truncated_normal recovers true sigma on two-sided truncated data", {
  set.seed(42)
  true_mu <- 100
  true_sigma <- 0.5
  a <- 99.5
  b <- 100.5

  # Generate from full normal and clip to [a, b]
  x_full <- rnorm(5000, true_mu, true_sigma)
  x <- x_full[x_full >= a & x_full <= b]

  fit <- fit_truncated_normal(x, a = a, b = b)
  naive_sigma <- sd(x)

  # Truncated MLE should be much closer to truth than naive sd
  expect_lt(abs(fit["sigma"] - true_sigma), abs(naive_sigma - true_sigma))
  # And within 5% of truth
  expect_lt(abs(fit["sigma"] - true_sigma) / true_sigma, 0.05)
})

test_that("fit_truncated_normal recovers true sigma on left-truncated data", {
  set.seed(42)
  true_mu <- 2.0
  true_sigma <- 0.5
  thresh <- 1.5

  x_full <- rnorm(2000, true_mu, true_sigma)
  x <- x_full[x_full >= thresh]

  fit <- fit_truncated_normal(x, a = thresh, b = Inf)
  naive_sigma <- sd(x)

  expect_lt(abs(fit["sigma"] - true_sigma), abs(naive_sigma - true_sigma))
  expect_lt(abs(fit["sigma"] - true_sigma) / true_sigma, 0.10)
})

test_that("fit_truncated_normal handles untruncated data (sanity check)", {
  set.seed(42)
  x <- rnorm(1000, 5, 1)
  fit <- fit_truncated_normal(x, a = -Inf, b = Inf)

  # With no truncation, MLE should match sample mean and sd
  expect_equal(unname(fit["mu"]), mean(x), tolerance = 1e-3)
  expect_equal(unname(fit["sigma"]), sd(x), tolerance = 1e-2)
})

test_that("fit_truncated_normal returns named numeric vector of length 2", {
  fit <- fit_truncated_normal(rnorm(50, 0, 1), a = -2, b = 2)
  expect_type(fit, "double")
  expect_length(fit, 2)
  expect_named(fit, c("mu", "sigma"))
})

test_that("fit_truncated_normal degrades gracefully on degenerate input", {
  # All same value -> sd is 0, function should not error
  expect_silent(fit_truncated_normal(rep(1.0, 10), a = 0, b = 2))
})
