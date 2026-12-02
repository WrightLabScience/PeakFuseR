# Step 1 calls peaks from one file's scans.

test_that("call_peaks recovers the ions that were planted", {
  set.seed(1)
  mz <- rep(seq(150, 190, length.out = 12), each = 6)
  dat <- data.frame(mz   = mz * (1 + rnorm(length(mz), 0, 1e-6)),
                    snr  = exp(runif(length(mz), 1.5, 3.5)),
                    scan = rep(1:6, times = 12))

  res <- suppressMessages(call_peaks(input_data = dat, mz_starts = 150, scan_widths = 50))

  expect_true(all(c("mz", "log_snr", "obs") %in% names(res)))
  expect_equal(length(res$mz), 12)
  expect_equal(res$mz, unique(round(mz, 6)), tolerance = 1e-4)
  expect_true(all(res$log_snr > 0))
})

# The two operations inside Step 1 that decide which clusters survive.

test_that("merge_clusters_fast folds the smaller cluster into the larger", {
  x <- readRDS(test_path("fixtures", "three_points.rds"))
  m <- initialize_pars_fast(x, c(1e-5, 0.1))
  reps <- cbind(1:3, m$mu[, 1], m$mu[, 2])

  m <- merge_clusters_fast(m, reps, c(1, 3))

  expect_length(m$point_indices[[1]], 2)
  expect_null(m$point_indices[[3]])
  expect_equal(m$clusters[3], 1L)
})

test_that("detect_ringing labels every cluster as core, neighbour or clean", {
  cf <- readRDS(test_path("fixtures", "clustered_for_ringing.rds"))
  cf <- data.table::data.table(mz = cf[, "mz"], log_snr = cf[, "snr"],
                               clusters = cf[, "clusters"])

  res <- detect_ringing(cf)

  expect_true(data.table::is.data.table(res))
  expect_true(all(c("mz", "log_snr", "clusters", "is_ringing") %in% names(res)))
  expect_true(all(res$is_ringing %in% c(0L, 1L, 2L)))
  expect_setequal(unique(res$clusters), unique(cf$clusters))
})

test_that("detect_ringing flags nothing when the thresholds cannot be met", {
  cf <- readRDS(test_path("fixtures", "clustered_for_ringing.rds"))
  cf <- data.table::data.table(mz = cf[, "mz"], log_snr = cf[, "snr"],
                               clusters = cf[, "clusters"])

  res <- detect_ringing(cf, min_abs_log_snr = 1e6)

  expect_true(all(res$is_ringing == 0L))
})
