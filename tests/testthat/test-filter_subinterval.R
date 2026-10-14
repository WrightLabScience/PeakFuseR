library(testthat)

test_that("min_fraction = 0 keeps all clusters", {
  dat <- data.table::data.table(
    mz = c(70.1, 70.2, 70.3, 100.1, 100.2),
    full_scan = 1L, sim_window = "i1",
    replicate_scan = c(1L, 2L, 3L, 1L, 2L),
    cluster = c(1L, 1L, 1L, 2L, 2L))
  res <- filter_by_replicate_scan_fraction(dat, min_fraction = 0)
  expect_setequal(res$keep_clusters, c(1L, 2L))
  expect_equal(res$n_removed, 0L)
})

test_that("min_fraction filters clusters below threshold", {
  # cluster 1: 3 of 3 replicate scans (fraction = 1.0)
  # cluster 2: 1 of 3 replicate scans (fraction = 0.333)
  dat <- data.table::data.table(
    mz = c(70.1, 70.2, 70.3, 70.4),
    full_scan = 1L, sim_window = "i1",
    replicate_scan = c(1L, 2L, 3L, 1L),
    cluster = c(1L, 1L, 1L, 2L))
  res <- filter_by_replicate_scan_fraction(dat, min_fraction = 0.5)
  expect_equal(res$keep_clusters, 1L)
  expect_equal(res$n_removed, 1L)
})

test_that("multi-cell cluster gets summed denominator", {
  # cell A has 3 replicate scans, cell B has 4.
  # cluster 1 spans both: present in {1,2} of A and {1} of B.
  # n_si = 3 (2 from A + 1 from B), total_si = 7 -> fraction 0.429
  dat <- data.table::data.table(
    mz           = c(70.1, 70.2, 70.3,  140.1, 140.2, 140.3, 140.4),
    full_scan         = 1L,
    sim_window     = c("A","A","A",      "B","B","B","B"),
    replicate_scan = c(1L, 2L, 3L,        1L, 2L, 3L, 4L),
    cluster      = c(1L, 1L, NA,        1L, NA, NA, NA))
  res <- filter_by_replicate_scan_fraction(dat, min_fraction = 0.4)
  expect_equal(res$keep_clusters, 1L)
  res2 <- filter_by_replicate_scan_fraction(dat, min_fraction = 0.5)
  expect_length(res2$keep_clusters, 0)
})

test_that("missing required column raises clear error", {
  dat <- data.table::data.table(mz = 1, cluster = 1L)
  expect_error(filter_by_replicate_scan_fraction(dat),
               regexp = "missing required columns")
})
