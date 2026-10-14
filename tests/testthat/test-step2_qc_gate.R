library(data.table)

# Two strain pairs and a blank. The second replicate of strain 2 is offset in log SNR, so
# it disagrees with its sibling while remaining perfectly calibratable.
make_step2_fixture <- function(dir, suffix = "_step1", snr_offset = 1.5) {
  set.seed(11)
  mz <- sort(runif(400, 100, 500))
  base_snr <- runif(400, 3, 9)

  write_one <- function(stem, log_snr, m = mz) {
    saveRDS(list(mz = m, log_snr = log_snr),
            file.path(dir, paste0(stem, suffix, ".RDS")))
  }
  write_one("s1_rep1", base_snr)
  write_one("s1_rep2", base_snr + rnorm(400, 0, 0.02))
  write_one("s2_rep1", base_snr)
  write_one("s2_rep2", base_snr + snr_offset)
  write_one("blank1", base_snr)

  ids <- cbind(strain1 = c(1L, 1L, 2L, 2L, -1L), strain2 = c(1L, 1L, 2L, 2L, -1L))
  rownames(ids) <- c("s1_rep1", "s1_rep2", "s2_rep1", "s2_rep2", "blank1")
  # deliberately outside dir: build_global_reference() reads every RDS in the input
  # directory, so a sample map left there would be parsed as a spectrum
  ids_path <- file.path(dirname(dir), paste0(basename(dir), "_sample_ids.RDS"))
  saveRDS(ids, ids_path)
  ids_path
}

run_gate <- function(dir, ids_path, ...) {
  blanks <- file.path(dirname(dir), paste0(basename(dir), "_blanks"))
  dir.create(blanks, showWarnings = FALSE)
  file.copy(file.path(dir, "blank1_step1.RDS"),
            file.path(blanks, "blank1_step1.RDS"), overwrite = TRUE)
  out <- file.path(dir, "qc.csv")
  suppressMessages(calibrate_files(
    input_dir              = dir,
    sample_ids_path        = ids_path,
    output_path            = out,
    blanks_dir             = blanks,
    file_suffix            = "_step1",
    min_peaks              = 10,
    min_frequency_fraction = 0,
    ...))
  fread(out)
}

test_that("the anchor floor is a proportion of top_calibration_peaks", {
  dir <- withr::local_tempdir()
  ids_path <- make_step2_fixture(dir)

  # 400 peaks per file, so no file can anchor on more than 400 of the 1000 requested
  passes <- run_gate(dir, ids_path, min_calibration_matches = 0.1)   # needs 100
  expect_true(all(passes$n_calibration_matches >= 100))
  expect_true(all(passes$passes_qc))

  fails <- run_gate(dir, ids_path, min_calibration_matches = 0.9)    # needs 900
  expect_false(any(fails$passes_qc))

  # the same proportion against a smaller request is a smaller bar
  smaller <- run_gate(dir, ids_path, min_calibration_matches = 0.9,
                      top_calibration_peaks = 200)                   # needs 180
  expect_true(any(smaller$passes_qc))
})

test_that("replicate disagreement is reported but does not gate", {
  dir <- withr::local_tempdir()
  ids_path <- make_step2_fixture(dir)
  qc <- run_gate(dir, ids_path)

  differ <- qc[grepl("^s2_", basename(replicate_file))]
  expect_true(all(differ$qc_score > 0.3))   # they genuinely disagree
  expect_true(all(differ$passes_qc))        # and are kept anyway
  expect_true(all(qc$qc_metric == "mae_log_snr"))
})

test_that("blanks are gated on the anchor count", {
  dir <- withr::local_tempdir()
  ids_path <- make_step2_fixture(dir)

  blank_row <- function(qc) qc[strain1 == -1L]
  expect_true(all(blank_row(run_gate(dir, ids_path, min_calibration_matches = 0.1))$passes_qc))
  expect_false(any(blank_row(run_gate(dir, ids_path, min_calibration_matches = 0.9))$passes_qc))
})

test_that("a count is refused where a proportion is expected", {
  dir <- withr::local_tempdir()
  ids_path <- make_step2_fixture(dir)
  expect_error(run_gate(dir, ids_path, min_calibration_matches = 100), "proportion")
  expect_error(run_gate(dir, ids_path, qc_metric = "not_a_metric"))
})
