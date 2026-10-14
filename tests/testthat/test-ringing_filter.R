# --- Tests using real experimental data ---
# The fixture's second column is already on the log scale but is labelled
# "snr"; relabel it to the current "log_snr" contract when loading.

load_ring_cf <- function() {
  cf <- readRDS(test_path("fixtures", "clustered_for_ringing.rds"))
  data.table::data.table(mz = cf[, "mz"], log_snr = cf[, "snr"],
                         clusters = cf[, "clusters"])
}

test_that("detect_ringing returns correct structure", {
  cf <- load_ring_cf()
  result <- detect_ringing(cf)

  expect_true(data.table::is.data.table(result))
  expect_true("clusters" %in% names(result))
  expect_true("mz" %in% names(result))
  expect_true("log_snr" %in% names(result))
  expect_true("is_ringing" %in% names(result))
  # is_ringing should be 0, 1, or 2
  expect_true(all(result$is_ringing %in% c(0L, 1L, 2L)))
})

test_that("detect_ringing preserves all clusters", {
  cf <- load_ring_cf()
  n_clusters_in <- length(unique(cf$clusters))
  result <- detect_ringing(cf)

  # Output should have one row per unique cluster
  expect_equal(nrow(result), n_clusters_in)
})

test_that("detect_ringing with strict thresholds flags nothing", {
  cf <- load_ring_cf()
  # Set impossibly high thresholds
  result <- detect_ringing(
    cf,
    high_log_snr_quantile_thresh = 0.999,
    min_abs_log_snr = 100,
    min_neighbors = 100
  )
  expect_true(all(result$is_ringing == 0L))
})

test_that("detect_ringing errors on bad input", {
  bad_input <- data.table::data.table(x = 1:5, y = 1:5)
  expect_error(detect_ringing(bad_input), "mz, log_snr, clusters")
})

test_that("detect_ringing with check_symmetry = FALSE", {
  cf <- load_ring_cf()
  result <- detect_ringing(cf, check_symmetry = FALSE)

  expect_true(data.table::is.data.table(result))
  expect_true(all(result$is_ringing %in% c(0L, 1L, 2L)))
})

test_that("detect_ringing cores flagged as 2, neighbours as 1", {
  cf <- load_ring_cf()
  # Use very permissive thresholds to force some flagging
  result <- detect_ringing(
    cf,
    high_log_snr_quantile_thresh = 0.5,
    min_abs_log_snr = 2,
    neighborhood_ppm = 500,
    min_neighbors = 1,
    log_snr_diff_threshold = 0.1,
    neighbor_log_snr_proportion = 0.3
  )

  # If any ringing was detected, cores should be 2 and neighbours 1
  if (any(result$is_ringing == 2L)) {
    expect_true(any(result$is_ringing == 1L))
  }
})
