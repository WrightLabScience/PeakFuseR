# Blanks must have their Step-2 ppm shift applied before being pooled with the samples.
# If they do not, blank peaks sit on the uncalibrated m/z axis while sample peaks have
# moved, so a blank peak stops co-clustering with the sample feature it should veto and
# the blank filter silently under-removes. Nothing errors, which is why this needs a test.
#
# The check is differential: the same spectra are run twice, once with the blanks' true
# shifts in the QC table and once with them zeroed. Only the alignment differs, so any
# difference in how many blank-borne features survive is down to the calibration.

# Writes a Step-1-shaped RDS per replicate plus the Step-2 QC CSV that build_feature_matrix reads.
# data_ppm is how far off the true axis the spectra actually sit; qc_ppm is what the QC
# table claims, and the two are deliberately allowed to disagree.
setup_run <- function(dir, true_mz, blank_mz, sample_ppm, blank_data_ppm, blank_qc_ppm) {
  mk <- function(stem, mz, off) {
    p <- file.path(dir, paste0(stem, ".RDS"))
    # The sub-ppm jitter is required, not cosmetic: m/z identical to the last bit across
    # replicates gives a cluster zero variance and the GMM fit degenerates.
    n <- length(mz)
    saveRDS(list(mz = mz * (1 - off * 1e-6) * (1 + stats::rnorm(n, 0, 5e-7)),
                 log_snr = stats::runif(n, 1.5, 3.5),
                 obs = rep(1L, n)), p)
    p
  }
  rows <- list()
  for (i in 1:3) {
    p <- mk(paste0("sample_", i), true_mz, sample_ppm)
    rows[[length(rows) + 1L]] <- data.frame(strain1 = 1L, strain2 = 1L,
                                            replicate_file = p, ppm_shift = sample_ppm,
                                            n_peaks = length(true_mz))
  }
  for (i in 1:3) {
    p <- mk(paste0("blank_", i), blank_mz, blank_data_ppm)
    rows[[length(rows) + 1L]] <- data.frame(strain1 = -1L, strain2 = -1L,
                                            replicate_file = p, ppm_shift = blank_qc_ppm,
                                            n_peaks = length(blank_mz))
  }
  qc <- do.call(rbind, rows)
  qc$mass_shift <- 0; qc$n_calibration_matches <- 10L
  qc$pair_score <- 1; qc$passes_qc_da <- TRUE; qc$passes_qc_ppm <- TRUE; qc$passes_qc <- TRUE
  qc_path <- file.path(dir, "qc.csv")
  utils::write.csv(qc, qc_path, row.names = FALSE)
  qc_path
}

# Number of blank-borne masses still represented in the output feature list.
survivors <- function(qc_path, dir, blank_mz, tag) {
  res <- build_feature_matrix(
    qc_path = qc_path,
    output_path = file.path(dir, paste0("matrix_", tag, ".RDS")),
    min_quality_replicates = 2,
    min_replicate_peak_frac = 0,
    join_window_size = 0.2,
    centroid_window_size = 0.2)
  kept <- res$master_mz
  sum(vapply(blank_mz, function(t) any(abs(kept - t) / t * 1e6 <= 5), logical(1)))
}

test_that("blanks are calibrated onto the sample m/z axis before blank removal", {
  dir <- file.path(tempdir(), "step3_blank_cal")
  dir.create(dir, showWarnings = FALSE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  set.seed(42)
  true_mz <- sort(stats::runif(40, 200, 500))
  in_blank <- true_mz[seq(1, 40, by = 4)]      # every 4th feature is medium background

  # Samples and blanks are mis-measured in opposite directions, so a blank left
  # uncalibrated sits 40 ppm from the sample feature it is meant to veto.
  set.seed(7)
  qc_ok <- setup_run(dir, true_mz, in_blank, sample_ppm = 20,
                     blank_data_ppm = -20, blank_qc_ppm = -20)
  n_ok <- survivors(qc_ok, dir, in_blank, "ok")

  set.seed(7)
  qc_bad <- setup_run(dir, true_mz, in_blank, sample_ppm = 20,
                      blank_data_ppm = -20, blank_qc_ppm = 0)
  n_bad <- survivors(qc_bad, dir, in_blank, "bad")

  # Aligned blanks veto the background features; misaligned ones largely miss them.
  # Asserted as a margin rather than an absolute count: cross-sample centroiding
  # over-splits these 40 masses into ~48 clusters, so a split fragment of a blank
  # feature survives even under correct alignment, and a tight bound on n_ok would
  # only be encoding that over-split rate.
  expect_lt(n_ok, n_bad)
  expect_gte(n_bad - n_ok, 2)
  expect_gte(n_bad, length(in_blank) - 2)
})
