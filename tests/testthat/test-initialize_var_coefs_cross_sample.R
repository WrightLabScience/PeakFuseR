test_that("cross-sample sigma recovers known value with spread bound", {
  set.seed(42)
  n_groups <- 20
  n_peaks <- 500
  true_sigma <- 2e-6  # 2 ppm
  
  ###### Each true peak observed in all n_groups, with the given drift
  true_mz <- seq(100, 500, length.out = n_peaks)
  pts <- lapply(true_mz, function(m) m * (1 + rnorm(n_groups, sd = true_sigma)))
  flat_mz <- unlist(pts)
  group_ids <- rep(seq_len(n_groups), n_peaks)
  
  est <- initialize_var_coefs_cross_sample(flat_mz, group_ids)
  
  ###### Should recover true_sigma within ~30% (95th pctile expected slightly
  ###### above 2 ppm because of Gaussian tail)
  expect_true(est > 0.8 * true_sigma)
  expect_true(est < 1.7 * true_sigma)
})

test_that("spread filter rejects K-groups spanning multiple peaks", {
  set.seed(42)
  ###### Sparse m/z grid with one point per group at very different m/z
  ###### — clean K-tuple by uniqueness, but spanning huge ppm. Should be
  ###### rejected by the spread filter.
  n_groups <- 20
  mz <- seq(100, 200, length.out = n_groups)
  groups <- seq_len(n_groups)
  
  expect_warning(
    res <- initialize_var_coefs_cross_sample(mz, groups, clus_ppm_thresh = 10),
    "No clean"
  )
  expect_true(is.na(res))
})

test_that("returns NA with warning when no clean tuples exist", {
  expect_warning(
    res <- initialize_var_coefs_cross_sample(c(100, 200, 300), c(1, 1, 1)),
    "No clean"
  )
  expect_true(is.na(res))
})
