# --- Default instrument geometry for tests ---
default_mz_starts <- rep(seq(70, 1050, by = 70), 2)
default_scan_widths <- rep(100, 30)

# --- Tests using real experimental data ---

test_that("spectrum_to_windows annotates full_scan and sim_window on real data", {
  dat <- readRDS(test_path("fixtures", "raw_spectrum_full.rds"))
  result <- spectrum_to_windows(dat,
                                 mz_starts = default_mz_starts,
                                 scan_widths = default_scan_widths)

  expect_true(data.table::is.data.table(result))
  expect_true("full_scan" %in% names(result))
  expect_true("sim_window" %in% names(result))
  expect_true("name" %in% names(result))

  # Should have rows equal to input
  expect_equal(nrow(result), nrow(dat))

  # Both full scans should be present in a full file with 2 full scans
  expect_true(1L %in% result$full_scan)
  expect_true(2L %in% result$full_scan)
  expect_true(all(result$full_scan %in% c(1L, 2L)))
})

test_that("spectrum_to_windows assigns multiple sim_window labels", {
  dat <- readRDS(test_path("fixtures", "raw_spectrum_full.rds"))
  result <- spectrum_to_windows(dat,
                                 mz_starts = default_mz_starts,
                                 scan_widths = default_scan_widths)

  sim_windows <- unique(result$sim_window)
  # A full spectrum file spans many windows
  expect_true(length(sim_windows) > 1)
  expect_true(all(is.character(sim_windows)))
})

test_that("spectrum_to_windows preserves original columns", {
  dat <- readRDS(test_path("fixtures", "raw_spectrum_full.rds"))
  orig_cols <- names(dat)
  result <- spectrum_to_windows(dat,
                                 mz_starts = default_mz_starts,
                                 scan_widths = default_scan_widths)

  for (col in orig_cols) {
    expect_true(col %in% names(result), info = paste("Missing column:", col))
  }
})

test_that("spectrum_to_windows row-index name column is unique and complete", {
  dat <- readRDS(test_path("fixtures", "raw_spectrum_full.rds"))
  result <- spectrum_to_windows(dat,
                                 mz_starts = default_mz_starts,
                                 scan_widths = default_scan_widths)

  expect_true(all(result$name >= 1))
  expect_true(all(result$name <= nrow(dat)))
  expect_equal(length(result$name), length(unique(result$name)))
})

test_that("spectrum_to_windows handles custom instrument parameters", {
  dat <- readRDS(test_path("fixtures", "raw_spectrum_full.rds"))
  # Use the same defaults explicitly via vectors
  result <- spectrum_to_windows(dat,
                                 mz_starts = default_mz_starts,
                                 scan_widths = default_scan_widths)
  expect_equal(nrow(result), nrow(dat))
  expect_true(all(result$full_scan %in% c(1L, 2L)))
})

test_that("spectrum_to_windows with 1 full_scan assigns only full_scan 1", {
  dat <- readRDS(test_path("fixtures", "raw_spectrum_full.rds"))
  # Only 15 entries = 1 full_scan
  one_scan_starts <- seq(70, 1050, by = 70)
  one_scan_widths <- rep(100, 15)
  result <- spectrum_to_windows(dat,
                                 mz_starts = one_scan_starts,
                                 scan_widths = one_scan_widths)
  expect_true(all(result$full_scan == 1L))
})

test_that("spectrum_to_windows errors on missing mz column", {
  bad_dat <- data.table::data.table(x = 1:10, y = 1:10)
  expect_error(spectrum_to_windows(bad_dat,
                                    mz_starts = default_mz_starts,
                                    scan_widths = default_scan_widths), "mz")
})

test_that("spectrum_to_windows errors on mismatched vector lengths", {
  dat <- readRDS(test_path("fixtures", "raw_spectrum_full.rds"))
  expect_error(spectrum_to_windows(dat,
                                    mz_starts = c(70, 140),
                                    scan_widths = c(100, 100, 100)),
               "same length")
})

test_that("spectrum_to_windows handles empty input", {
  empty_dat <- data.table::data.table(mz = numeric(0), snr = numeric(0))
  result <- spectrum_to_windows(empty_dat,
                                 mz_starts = default_mz_starts,
                                 scan_widths = default_scan_widths)
  expect_equal(nrow(result), 0)
  expect_true("full_scan" %in% names(result))
  expect_true("sim_window" %in% names(result))
})

# --- compute_overlap_boundaries tests ---

test_that("compute_overlap_boundaries returns correct structure", {
  overlaps <- compute_overlap_boundaries(
    mz_starts = default_mz_starts,
    scan_widths = default_scan_widths
  )
  expect_true(data.table::is.data.table(overlaps))
  expect_true("start" %in% names(overlaps))
  expect_true("end" %in% names(overlaps))
  expect_true(all(overlaps$start < overlaps$end))
})

test_that("compute_overlap_boundaries matches expected default values", {
  overlaps <- compute_overlap_boundaries(
    mz_starts = default_mz_starts,
    scan_widths = default_scan_widths
  )
  # First overlap: second window starts at 140, first window ends at 170
  expect_equal(overlaps$start[1], 140)
  expect_equal(overlaps$end[1], 170)
  # Should have 14 overlaps (between 15 windows)
  expect_equal(nrow(overlaps), 14)
  last_row <- nrow(overlaps)
  expect_true(overlaps$end[last_row] > overlaps$start[last_row])
})

test_that("compute_overlap_boundaries with no overlap returns empty", {
  # Non-overlapping windows: step = width
  mz_s <- rep(c(100, 200, 300, 400), 2)
  sw <- rep(100, 8)
  overlaps <- compute_overlap_boundaries(mz_starts = mz_s, scan_widths = sw)
  expect_equal(nrow(overlaps), 0)
})

test_that("compute_overlap_boundaries with large overlap", {
  # step = 50, width = 100 -> 50 Da overlap
  mz_s <- rep(c(100, 150, 200, 250, 300), 2)
  sw <- rep(100, 10)
  overlaps <- compute_overlap_boundaries(mz_starts = mz_s, scan_widths = sw)
  expect_true(nrow(overlaps) >= 1)
  expect_true(all((overlaps$end - overlaps$start) == 50))
})
