test_that("AIC_BIC rejects an unrecognised metric instead of returning a string", {
  # Previously returned a character string, which flowed into which.min() and
  # silently mis-selected the cluster count rather than failing.
  expect_error(AIC_BIC(-100, 4, 500, metric = "bic"), "must be")
  expect_error(AIC_BIC(-100, 4, 500, metric = "MDL"), "must be")
})

test_that("AIC_BIC accepts a custom criterion function", {
  strict <- function(loglik, nObs, nParams) -2 * loglik + 2 * log(nObs) * nParams
  expect_equal(AIC_BIC(-100, 4, 500, metric = strict),
               -2 * -100 + 2 * log(500) * 4)
  # penalising harder than BIC must never prefer more parameters
  expect_gt(AIC_BIC(-100, 8, 500, metric = strict),
            AIC_BIC(-100, 8, 500, metric = "BIC"))
})

test_that("a custom criterion is called by name, not position", {
  # Guards the contract: transposing nObs and nParams must not go unnoticed.
  seen <- NULL
  spy <- function(loglik, nObs, nParams) {
    seen <<- c(nObs = nObs, nParams = nParams)
    loglik
  }
  AIC_BIC(loglik = -5, nParams = 3, nObs = 700, metric = spy)
  expect_equal(seen[["nObs"]], 700)
  expect_equal(seen[["nParams"]], 3)
})

test_that("a custom criterion is vectorised over loglik", {
  f <- function(loglik, nObs, nParams) -2 * loglik + nParams
  expect_length(AIC_BIC(c(-10, -20, -30), 2, 100, metric = f), 3L)
})

test_that("a custom criterion reaches the windowed GMM through the metric argument", {
  # metric is passed through untouched, so a custom function works anywhere a
  # string does. Reproducing BIC exactly must reproduce BIC's clustering.
  set.seed(3)
  mz <- c(stats::rnorm(40, 200, 2e-4), stats::rnorm(40, 200.05, 2e-4))
  as_bic <- function(loglik, nObs, nParams) -2 * loglik + log(nObs) * nParams

  ref <- run_windowed_gmm_1d(mz, model_coef_mz = 1e-6, window_size = 0.2, metric = "BIC")
  got <- run_windowed_gmm_1d(mz, model_coef_mz = 1e-6, window_size = 0.2, metric = as_bic)
  expect_equal(got$clusters, ref$clusters)
})
