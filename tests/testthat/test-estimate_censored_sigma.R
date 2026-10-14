# Simulate features with a KNOWN sigma, censor them, and check the estimate comes back.

sim <- function(n_feat, n, sigma, censor = 0, mu_range = c(-1, 4), seed = 1) {
  set.seed(seed)
  mu <- stats::runif(n_feat, mu_range[1], mu_range[2])
  X <- matrix(stats::rnorm(n_feat * n, rep(mu, n), sigma), ncol = n)
  X[X <= censor] <- NA                       # below the cut, nothing is reported
  k <- rowSums(!is.na(X))
  xbar <- rowMeans(X, na.rm = TRUE)
  ss <- rowSums((X - xbar)^2, na.rm = TRUE)
  xbar[k == 0] <- NA_real_
  list(k = k, xbar = xbar, ss = ss, n = n)
}

test_that("it recovers a known sigma from censored data", {
  for (s in c(0.25, 0.5, 0.9)) {
    d <- sim(4000, 8, s, seed = round(s * 100))
    got <- estimate_censored_sigma(d$k, d$xbar, d$ss, d$n)
    expect_equal(got, s, tolerance = 0.06)
  }
})

test_that("it beats the fully-detected-only estimator under heavy censoring", {
  # Features near the cut are detected in all replicates only when their spread is
  # small, so the naive estimator systematically understates sigma exactly where
  # the censoring bites. The likelihood fit uses the censored features too.
  sigma <- 0.6
  d <- sim(6000, 8, sigma, mu_range = c(-0.5, 1.5), seed = 99)

  fitted <- estimate_censored_sigma(d$k, d$xbar, d$ss, d$n)
  full <- d$k == d$n
  naive <- stats::median(sqrt(d$ss[full] / (d$k[full] - 1)))

  expect_lt(abs(fitted - sigma), abs(naive - sigma))
  expect_lt(naive, sigma)                    # the naive one is biased low
})

test_that("it is unbiased when nothing is censored", {
  # With the cut far below every feature this reduces to a pooled SD, where the
  # degrees-of-freedom correction should land it on the true value.
  d <- sim(2000, 6, 0.4, censor = -50, mu_range = c(2, 5), seed = 7)
  expect_equal(estimate_censored_sigma(d$k, d$xbar, d$ss, d$n, censor = -50),
               0.4, tolerance = 0.03)
})

test_that("it returns NA rather than a wild guess on too little data", {
  d <- sim(10, 8, 0.5, seed = 3)
  expect_true(is.na(estimate_censored_sigma(d$k, d$xbar, d$ss, d$n)))
})

test_that("features detected nowhere are ignored", {
  d <- sim(2000, 8, 0.5, seed = 4)
  pad <- function(v, val) c(v, rep(val, 500))
  got <- estimate_censored_sigma(pad(d$k, 0L), pad(d$xbar, NA_real_),
                                 pad(d$ss, 0), d$n)
  expect_equal(got, estimate_censored_sigma(d$k, d$xbar, d$ss, d$n), tolerance = 1e-8)
})
