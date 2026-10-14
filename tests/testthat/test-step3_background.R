# Background subtraction in Step 3. The background is estimated by censored MLE over the
# blank injections, each strain by the ordinary mean of its detecting replicates, and a
# feature is kept where some strain's lower bound clears the background's upper bound.

make_run <- function(dir, true_mz, blank_mz, blank_in_n, n_blank = 6L, seed = 11L) {
  set.seed(seed)
  mk <- function(stem, mz, ls) {
    p <- file.path(dir, paste0(stem, ".RDS"))
    n <- length(mz)
    # jitter is required: m/z identical to the last bit gives a cluster zero variance
    saveRDS(list(mz = mz * (1 + stats::rnorm(n, 0, 5e-7)), log_snr = ls,
                 obs = rep(1L, n)), p)
    p
  }
  rows <- list()
  for (i in 1:4) {
    p <- mk(paste0("s", i), true_mz, stats::runif(length(true_mz), 2.5, 3.5))
    rows[[length(rows) + 1L]] <- data.frame(strain1 = 1L, strain2 = 1L, replicate_file = p,
                                            ppm_shift = 0, n_peaks = length(true_mz))
  }
  for (i in seq_len(n_blank)) {
    mz_i <- if (i <= blank_in_n) blank_mz else blank_mz[0]
    p <- mk(paste0("b", i), mz_i, stats::runif(length(mz_i), 2.5, 3.5))
    rows[[length(rows) + 1L]] <- data.frame(strain1 = -1L, strain2 = -1L, replicate_file = p,
                                            ppm_shift = 0, n_peaks = length(mz_i))
  }
  qc <- do.call(rbind, rows)
  qc$mass_shift <- 0; qc$n_calibration_matches <- 10L; qc$pair_score <- 1
  qc$passes_qc_da <- TRUE; qc$passes_qc_ppm <- TRUE; qc$passes_qc <- TRUE
  p <- file.path(dir, "qc.csv")
  utils::write.csv(qc, p, row.names = FALSE)
  p
}

kept_near <- function(res, targets, tol_ppm = 5) {
  sum(vapply(targets, function(t)
    any(abs(res$master_mz - t) / t * 1e6 <= tol_ppm), logical(1)))
}

run_step3 <- function(qc, dir, tag, ...) {
  build_feature_matrix(qc_path = qc, output_path = file.path(dir, paste0("m_", tag, ".RDS")),
                       min_quality_replicates = 2, min_replicate_peak_frac = 0,
                       join_window_size = 0.2, centroid_window_size = 0.2, ...)
}

test_that("a feature the blanks saw once is not treated as background", {
  dir <- file.path(tempdir(), "bg_rare")
  dir.create(dir, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  set.seed(5)
  true_mz <- sort(stats::runif(40, 200, 500))
  rare <- true_mz[seq(2, 40, by = 8)]          # seen in 1 of 6 blanks
  other <- setdiff(true_mz, rare)

  res <- run_step3(make_run(dir, true_mz, rare, blank_in_n = 1L), dir, "rare")
  # a single blank detection is weak evidence, so these should survive at close to the
  # rate of features the blanks never saw at all
  expect_gt(kept_near(res, rare) / length(rare), 0.5 * kept_near(res, other) / length(other))
})

test_that("a feature present in every blank is vetoed", {
  dir <- file.path(tempdir(), "bg_common")
  dir.create(dir, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  set.seed(5)
  true_mz <- sort(stats::runif(40, 200, 500))
  common <- true_mz[seq(2, 40, by = 8)]        # seen in all 6 blanks
  other <- setdiff(true_mz, common)

  res <- run_step3(make_run(dir, true_mz, common, blank_in_n = 6L), dir, "common")
  # compared against the features absent from the blanks in the SAME run, since
  # cross-sample centroiding over-splits and a surviving fragment would otherwise read
  # as a filter failure
  expect_lt(kept_near(res, common) / length(common), kept_near(res, other) / length(other))
})

test_that("blank_conf sets how strict the comparison is", {
  dir <- file.path(tempdir(), "bg_conf")
  dir.create(dir, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  set.seed(5)
  true_mz <- sort(stats::runif(60, 200, 700))
  qc <- make_run(dir, true_mz, true_mz[seq(1, 60, by = 4)], blank_in_n = 4L)
  # a wider interval on both sides makes the bar harder to clear
  lo <- run_step3(qc, dir, "lo", blank_conf = 0.80)
  hi <- run_step3(qc, dir, "hi", blank_conf = 0.99)
  expect_lte(length(hi$master_mz), length(lo$master_mz))
})

test_that("a value type that is not a per-replicate log mean is refused", {
  dir <- file.path(tempdir(), "bg_type")
  dir.create(dir, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  set.seed(5)
  true_mz <- sort(stats::runif(20, 200, 500))
  qc <- make_run(dir, true_mz, true_mz[1:3], blank_in_n = 2L)
  expect_error(run_step3(qc, dir, "prob", output_value_type = "probability"),
               "mean_log_snr")
})
