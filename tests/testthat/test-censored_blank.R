test_that("nothing censored reduces to the ordinary sample mean", {
  f <- fit_censored_normal(k = 8L, xbar = 1.4, n = 8L, sigma = 0.5)
  expect_equal(f$mu, 1.4)
  expect_equal(f$se, 0.5 / sqrt(8))
})

test_that("censoring pulls the estimate below the mean of the detected values", {
  f <- fit_censored_normal(k = 3L, xbar = 0.5, n = 8L, sigma = 0.5)
  expect_lt(f$mu, 0.5)
})

test_that("fewer detections give a larger downward correction", {
  xbar <- 0.8
  mu <- fit_censored_normal(k = c(1L, 3L, 6L, 8L), xbar = xbar, n = 8L, sigma = 0.5)$mu
  expect_true(all(diff(mu) > 0))
  expect_equal(mu[4], xbar)
})

test_that("never detected gives -Inf with an informative upper bound", {
  f <- fit_censored_normal(k = 0L, xbar = NA_real_, n = 8L, sigma = 0.5)
  expect_identical(f$mu, -Inf)
  expect_identical(f$lower, -Inf)
  expect_true(is.finite(f$upper))
  # the bound is the largest mean still consistent with 8 straight misses
  expect_equal(f$upper, -0.5 * stats::qnorm(0.05^(1 / 8)))
})

test_that("the estimate matches the closed-form score-equation solution", {
  # Solving m = u + r*h(u) by Newton, with h the inverse Mills ratio, is the
  # analytic route to the same maximum; this pins the optimizer against it.
  closed_form <- function(n, k, xbar, sigma, censor = 0) {
    m <- (xbar - censor) / sigma
    r <- (n - k) / k
    u <- m
    for (i in 1:60) {
      h <- stats::dnorm(u) / stats::pnorm(-u)
      u <- u - (u + r * h - m) / (1 + r * h * (h - u))
    }
    censor + sigma * u
  }
  cases <- list(c(8, 1, 0.19), c(8, 3, 0.50), c(8, 6, 0.83), c(175, 25, 0.83))
  for (cs in cases) {
    got <- fit_censored_normal(k = cs[2], xbar = cs[3], n = cs[1], sigma = 0.499)$mu
    expect_equal(got, closed_form(cs[1], cs[2], cs[3], 0.499), tolerance = 1e-4)
  }
})

test_that("larger sigma widens the interval and deepens the correction", {
  a <- fit_censored_normal(k = 2L, xbar = 0.4, n = 8L, sigma = 0.3)
  b <- fit_censored_normal(k = 2L, xbar = 0.4, n = 8L, sigma = 0.6)
  expect_lt(b$mu, a$mu)
  expect_gt(b$upper - b$lower, a$upper - a$lower)
})

test_that("it is vectorised and validates its inputs", {
  f <- fit_censored_normal(k = c(0L, 4L, 8L), xbar = c(NA, 0.7, 1.1), n = 8L, sigma = 0.5)
  expect_length(f$mu, 3L)
  expect_error(fit_censored_normal(k = 9L, xbar = 1, n = 8L, sigma = 0.5), "cannot exceed")
  expect_error(fit_censored_normal(k = 1L, xbar = 1, n = 8L, sigma = -1))
})
