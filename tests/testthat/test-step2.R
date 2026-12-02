# Step 2 calibrates every file to a global reference and scores replicate agreement.

test_that("calibrate_files writes one QC row per input file", {
  dir <- withr::local_tempdir()
  set.seed(2)
  mz <- sort(runif(300, 100, 500))
  snr <- runif(300, 3, 9)
  stems <- c("s1_rep1", "s1_rep2", "s2_rep1", "s2_rep2")
  for (stem in stems)
    saveRDS(list(mz = mz, log_snr = snr + rnorm(300, 0, 0.02)),
            file.path(dir, paste0(stem, "_step1.RDS")))
  ids <- cbind(strain1 = c(1L, 1L, 2L, 2L), strain2 = c(1L, 1L, 2L, 2L))
  rownames(ids) <- stems
  ids_path <- file.path(dirname(dir), "ids.RDS")
  saveRDS(ids, ids_path)
  out <- file.path(dir, "qc.csv")

  suppressMessages(calibrate_files(input_dir = dir, sample_ids_path = ids_path,
                                   output_path = out, file_suffix = "_step1",
                                   top_n_peaks = 200, top_calibration_peaks = 200))

  qc <- read.csv(out)
  expect_equal(nrow(qc), length(stems))
  expect_true(all(c("replicate_file", "strain1", "ppm_shift", "passes_qc") %in% names(qc)))
  expect_type(qc$passes_qc, "logical")
})
