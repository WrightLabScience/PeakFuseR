#!/usr/bin/env Rscript
# PeakFuseR worked example: 20 raw input peaklists processed into a filtered sample-by-feature matrix.
#
# The data are a subset of an exometabolomics dataset acquired by direct-infusion FT-MS:
# six Streptomyces strains at three replicate injections each, plus two medium blanks,
# truncated to the first two SIM windows (m/z 70-450) so the pipeline runs quickly. See examples/README.md.
#
# Usage:  Rscript examples/run_example.R  [output_dir]
library(data.table)
library(PeakFuseR)

##############################
# Paths
##############################
data_d <- file.path("inst", "extdata", "aed_subset")
if (!dir.exists(data_d)) stop("cannot find the example data, run from the repository root")
args <- commandArgs(trailingOnly = TRUE)
out_d <- if (length(args) >= 1) args[1] else file.path(tempdir(), "peakfuser_example")
dir.create(file.path(out_d, "step1"), recursive = TRUE, showWarnings = FALSE)

##############################
# Acquisition geometry
##############################
# The two SIM windows this subset covers. They overlap by 20 Da, as in the full dataset.
mz_starts <- c(70, 250)
scan_widths <- c(200, 200)

# The sample map is a two-column matrix of strain labels whose ROW NAMES are the file
# prefixes Step 2 matches files to samples by those row names, and reads blanks as strain -1.
ids <- readRDS(file.path(data_d, "sample_ids.RDS"))
file_prefixes <- rownames(ids)

##############################
# Step 1: Call peaks in each file
##############################
# Each file is clustered independently in m/z x lnSNR. Defaults are used throughout: the
# scan occurrence filter at 0.15, the ringing filter on, and a 5 ppm final collapse.
# Files already processed are skipped, so a re-run picks up where it left off.
for (s in file_prefixes) {
  dst <- file.path(out_d, "step1", paste0(s, "_step1.RDS"))
  if (file.exists(dst)) next
  call_peaks(input_path = file.path(data_d, paste0(s, ".csv.gz")),
             mz_starts = mz_starts,
             scan_widths = scan_widths,
             coef_mode = "per_window",
             output_path = dst)
}

##############################
# Step 2: Calibrate files against an internal reference
##############################
# A reference set is built from the peaks seen most often across files, each file is
# matched to it, and the resulting ppm offset is applied. 
# Files that fail QC are left out of Step 3.
blank_dir <- file.path(out_d, "step1_blanks")
dir.create(blank_dir, showWarnings = FALSE)
for (s in file_prefixes[ids[, 1] == -1L])
  file.copy(file.path(out_d, "step1", paste0(s, "_step1.RDS")),
            file.path(blank_dir, paste0(s, "_step1.RDS")), overwrite = TRUE)

qc_path <- file.path(out_d, "step2_qc.csv")
calibrate_files(input_dir = file.path(out_d, "step1"),
                sample_ids_path = file.path(data_d, "sample_ids.RDS"),
                output_path = qc_path,
                blanks_dir = blank_dir,
                file_suffix = "_step1",
                min_peaks = 1000)

##############################
# Step 3: Join replicates and build the feature matrix
##############################
# Replicates of a strain are joined by 1D Gaussian clustering in m/z, then features are
# matched across strains. The blanks stay in the matrix.
mat_path <- file.path(out_d, "step3_matrix_mean_log_snr.RDS")
build_feature_matrix(qc_path = qc_path, output_path = mat_path)

##############################
# Step 4: Background removal
##############################
# The blanks are used to remove background-associated features. Step 3 also writes a
# replicate x feature matrix beside the main one, which is required for Step 4.
rep_path <- sub("_matrix_[^.]*\\.RDS$", "_replicate_matrix.RDS", mat_path)
final_path <- file.path(out_d, "step4_matrix.RDS")
filter_feature_matrix(matrix_path = mat_path,
                      output_path = final_path,
                      replicate_matrix_path = rep_path)

print(dim(readRDS(mat_path)))
print(dim(readRDS(final_path)))
print(out_d)
