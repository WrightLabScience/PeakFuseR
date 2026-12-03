#!/usr/bin/env Rscript
# PeakFuseR worked example: eight injections from raw peaklists to a filtered feature matrix.
#
# The data are a subset of an exometabolomics dataset acquired by direct-infusion FT-MS:
# two Streptomyces strains at three replicate injections each, plus two medium blanks,
# trimmed to the first two SIM windows (m/z 70-450) so the whole thing runs in about two
# minutes. See examples/README.md.
#
# Usage:  Rscript examples/run_example.R  [output_dir]
library(data.table)
library(PeakFuseR)

# Running from a clone with an older copy installed is the one failure that looks like a bug
# in the example rather than a stale library, so check it up front. From an installed package
# there is no DESCRIPTION to compare against and the check is skipped.
local({
  repo_v <- tryCatch(read.dcf("DESCRIPTION", "Version")[[1]], error = function(e) NA_character_)
  pkg_v <- as.character(utils::packageVersion("PeakFuseR"))
  if (!is.na(repo_v) && !identical(pkg_v, repo_v))
    stop("PeakFuseR ", pkg_v, " is loaded, but this repository is ", repo_v,
         ".\n  Install this copy first:  R CMD INSTALL .", call. = FALSE)
})

##############################
# Paths
##############################
# The data ship with the package, so this works from an installed copy as well as from a
# clone of the repository.
data_d <- system.file("extdata", "aed_subset", package = "PeakFuseR")
if (!nzchar(data_d)) data_d <- file.path("inst", "extdata", "aed_subset")
if (!dir.exists(data_d)) stop("cannot find the example data; run from the repository root")
args  <- commandArgs(trailingOnly = TRUE)
out_d <- if (length(args) >= 1) args[1] else file.path(tempdir(), "peakfuser_example")
dir.create(file.path(out_d, "step1"), recursive = TRUE, showWarnings = FALSE)
cat("data :", data_d, "\noutput:", out_d, "\n\n")

##############################
# Acquisition geometry
##############################
# The two SIM windows this subset covers. They overlap by 20 Da, as in the full dataset;
# Step 1 uses the overlap to tie neighbouring windows together.
mz_starts   <- c(70, 250)
scan_widths <- c(200, 200)

# The sample map is a two-column matrix of strain labels whose ROW NAMES are the file
# stems. Step 2 matches files to samples by those row names, and reads blanks as strain -1.
ids   <- readRDS(file.path(data_d, "sample_ids.RDS"))
stems <- rownames(ids)

##############################
# Step 1: call peaks in each file
##############################
# Each file is clustered independently in m/z x lnSNR. After the ringing filter runs,
# collapse_ppm merges cluster centres that fall within 3 ppm of one another.
cat("Step 1: calling peaks in", length(stems), "files\n")
for (s in stems) {
  dst <- file.path(out_d, "step1", paste0(s, "_step1.RDS"))
  if (file.exists(dst)) { cat("  ", s, "(already done)\n"); next }
  r <- call_peaks(input_path    = file.path(data_d, paste0(s, ".csv.gz")),
                  mz_starts     = mz_starts,
                  scan_widths   = scan_widths,
                  collapse_ppm  = 3,
                  snr_threshold = 1,
                  min_fraction  = 0,
                  enable_ringing_filter = TRUE,
                  coef_mode     = "per_window",
                  output_path   = dst)
  cat("  ", s, ":", format(length(r$mz), big.mark = ","), "peaks\n")
}

##############################
# Step 2: calibrate files against an internal reference
##############################
# A reference set is built from the peaks seen most often across files, each file is
# matched to it, and the resulting ppm offset is applied. Files that cannot anchor to the
# reference fail QC here and are left out of Step 3.
cat("\nStep 2: calibrating\n")
# Blanks are passed separately so Step 2 emits blank QC rows, which Step 3 needs in order
# to measure the background.
blank_dir <- file.path(out_d, "step1_blanks")
dir.create(blank_dir, showWarnings = FALSE)
for (st in rownames(ids)[ids[, 1] == -1L]) {
  f <- paste0(st, "_step1.RDS")
  file.copy(file.path(out_d, "step1", f), file.path(blank_dir, f), overwrite = TRUE)
}
qc_path <- file.path(out_d, "step2_qc.csv")
calibrate_files(input_dir       = file.path(out_d, "step1"),
                sample_ids_path = file.path(data_d, "sample_ids.RDS"),
                output_path     = qc_path,
                blanks_dir      = blank_dir,
                file_suffix     = "_step1",
                calibration_ppm = 1,
                min_peaks       = 2000)   # lowered: this subset spans 2 windows, not 12
qc <- fread(qc_path)
cat("  ", sum(qc$passes_qc), "of", nrow(qc), "files passed QC\n")
cat("   ppm shifts:", paste(sprintf("%+.2f", qc$ppm_shift), collapse = ", "), "\n")

##############################
# Step 3: join replicates and build the feature matrix
##############################
# Replicates of a strain are joined by 1D Gaussian clustering in m/z, then features are
# matched across strains. The blanks stay in the matrix as their own row: Step 3 measures
# the background but never subtracts it, which is always Step 4's decision.
cat("\nStep 3: building the feature matrix\n")
mat_path <- file.path(out_d, "step3_matrix_mean_log_snr.RDS")
build_feature_matrix(qc_path           = qc_path,
                     output_path       = mat_path,
                     output_value_type = "mean_log_snr")
# Step 3 also writes a replicate x feature matrix beside the main one, which Step 4 needs.
rep_path <- sub("_matrix_[^.]*\\.RDS$", "_replicate_matrix.RDS", mat_path)
M <- readRDS(mat_path)
cat("  matrix:", nrow(M), "rows x", format(ncol(M), big.mark = ","), "features\n")

##############################
# Step 4: background removal
##############################
# The blank row measured in Step 3 sets the bar each feature has to clear.
cat("\nStep 4: removing background\n")
final_path <- file.path(out_d, "step4_matrix.RDS")
filter_feature_matrix(matrix_path           = mat_path,
                      output_path           = final_path,
                      replicate_matrix_path = rep_path,
                      background            = TRUE)
filtered <- readRDS(final_path)
cat("  final matrix:", nrow(filtered), "rows x",
    format(ncol(filtered), big.mark = ","), "features\n")
cat("\nDone. Outputs are in", out_d, "\n")
