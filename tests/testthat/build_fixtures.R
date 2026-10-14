#!/usr/bin/env Rscript
# build_fixtures.R
# -----------------------------------------------------------------------
# Reads ~30 random experimental CSV files and extracts subsets that
# satisfy boundary conditions for each test module. Saves them as
# compact .rds fixtures in tests/testthat/fixtures/.
#
# Run from the PeakFuseR root:
#   Rscript tests/testthat/build_fixtures.R
# -----------------------------------------------------------------------

library(data.table)

DATA_DIR <- "/Users/Nishant_1/PhD_Project/MassSpecData/processed/Erik_MSData_Processed_Outputs/AllData_v1/dat"
FIXTURE_DIR <- "tests/testthat/fixtures"
dir.create(FIXTURE_DIR, recursive = TRUE, showWarnings = FALSE)

set.seed(2026)

# ---- Helper: read a CSV file (plain or gzipped) ----
read_spectrum <- function(path) {
  dt <- tryCatch(
    fread(path, header = TRUE),
    error = function(e) {
      fread(cmd = paste("gzip -dc", shQuote(path)), header = TRUE)
    }
  )
  setnames(dt, tolower(names(dt)))
  if ("snr" %in% names(dt)) {
    dt[, log_snr := log(snr)]
  }
  dt
}

# ---- Collect random files ----
all_files <- list.files(DATA_DIR, pattern = "\\.csv$", full.names = TRUE)
cat("Total files available:", length(all_files), "\n")

sample_files <- sample(all_files, min(30, length(all_files)))
cat("Sampling", length(sample_files), "files\n")

# Read all sampled files into a list
spectra <- list()
for (i in seq_along(sample_files)) {
  f <- sample_files[i]
  tryCatch({
    dt <- read_spectrum(f)
    dt[, file := basename(f)]
    spectra[[length(spectra) + 1L]] <- dt
  }, error = function(e) {
    message("Skipping ", basename(f), ": ", e$message)
  })
}
cat("Successfully read", length(spectra), "files\n")

# Combine for convenience
all_data <- rbindlist(spectra, fill = TRUE)
cat("Total rows:", nrow(all_data), "\n")
cat("Columns:", paste(names(all_data), collapse = ", "), "\n\n")

# Quick sanity: column availability
stopifnot("mz" %in% names(all_data), "log_snr" %in% names(all_data))

# =====================================================================
# FIXTURE 1: initialize_var_coefs_fast
# Need: A region with several tight clusters (2-25 points each) that
# have ppm spread < 10 and all log(SNR) >= 3. Also need a region where
# no valid windows exist (all low SNR).
# =====================================================================
cat("=== Fixture 1: initialize_var_coefs_fast ===\n")

all_data[, mz_window := floor(mz / 0.05)]
window_stats <- all_data[, .(
  count = .N,
  spread = max(mz) - min(mz),
  mean_mz = mean(mz),
  min_log_snr = min(log_snr),
  max_log_snr = max(log_snr)
), by = .(file, mz_window)]

window_stats[, ppm_spread := spread / mean_mz * 1e6]
valid_windows <- window_stats[
  count >= 3 & count <= 25 &
  ppm_spread < 10 &
  min_log_snr >= 3
]

cat("  Valid tight-cluster windows found:", nrow(valid_windows), "\n")

if (nrow(valid_windows) >= 5) {
  valid_windows[, mz_bin := floor(mean_mz / 100)]
  selected_windows <- valid_windows[, .SD[sample(.N, min(2, .N))], by = mz_bin]
  selected_windows <- head(selected_windows, 8)

  fixture_init_valid <- all_data[
    paste(file, mz_window) %in% paste(selected_windows$file, selected_windows$mz_window)
  ][, .(mz, log_snr)]

  cat("  Rows in valid fixture:", nrow(fixture_init_valid), "\n")
} else {
  high_snr <- all_data[log_snr >= 3]
  fixture_init_valid <- head(high_snr[order(mz)], 100)[, .(mz, log_snr)]
  cat("  Fallback: using", nrow(fixture_init_valid), "high-SNR rows\n")
}

low_snr <- all_data[log_snr < 1 & log_snr > 0]
if (nrow(low_snr) > 0) {
  fixture_init_low_snr <- head(low_snr[order(mz)], 50)[, .(mz, log_snr)]
  cat("  Rows in low-SNR fixture:", nrow(fixture_init_low_snr), "\n")
} else {
  fixture_init_low_snr <- data.table(mz = seq(100, 101, length.out = 10), log_snr = rep(0.5, 10))
  cat("  No low-SNR data found, using synthetic fallback\n")
}

saveRDS(as.matrix(fixture_init_valid), file.path(FIXTURE_DIR, "init_valid_clusters.rds"))
saveRDS(as.matrix(fixture_init_low_snr), file.path(FIXTURE_DIR, "init_low_snr.rds"))

# =====================================================================
# FIXTURE 2: model.fit_fast (GMM fitting)
# Need: 10-50 points that form 2-4 distinct groups in m/z x log(SNR)
# =====================================================================
cat("\n=== Fixture 2: model.fit_fast ===\n")

fixture_fit <- NULL
for (k in seq_along(spectra)) {
  spec_k <- copy(spectra[[k]])
  spec_k[, narrow_window := floor(mz / 0.2)]
  wstats <- spec_k[log_snr >= 2, .N, by = narrow_window]
  good_windows <- wstats[N >= 10 & N <= 50]
  if (nrow(good_windows) > 0) {
    chosen_win <- good_windows[which.max(N)]$narrow_window
    fixture_fit <- spec_k[narrow_window == chosen_win & log_snr >= 2, .(mz, log_snr)]
    if (nrow(fixture_fit) >= 10) {
      cat("  Found cluster region:", nrow(fixture_fit), "points around mz ~",
          round(mean(fixture_fit$mz), 2), "\n")
      break
    }
  }
}

if (is.null(fixture_fit) || nrow(fixture_fit) < 5) {
  high_snr_sorted <- all_data[log_snr >= 3][order(mz)]
  mid_idx <- nrow(high_snr_sorted) %/% 2
  fixture_fit <- high_snr_sorted[max(1, mid_idx - 15):min(nrow(high_snr_sorted), mid_idx + 14),
                                  .(mz, log_snr)]
  cat("  Fallback: using", nrow(fixture_fit), "points from mid-range\n")
}

saveRDS(as.matrix(fixture_fit), file.path(FIXTURE_DIR, "gmm_fit_clusters.rds"))

# =====================================================================
# FIXTURE 3: run_windowed_gmm (sliding window runner)
# Need: 50-200 points spanning a wider m/z range (>0.5 Da)
# =====================================================================
cat("\n=== Fixture 3: run_windowed_gmm ===\n")

fixture_windowed <- NULL
for (k in seq_along(spectra)) {
  spec_k <- spectra[[k]]
  for (base_mz in seq(100, 800, by = 50)) {
    subset_k <- spec_k[mz >= base_mz & mz <= (base_mz + 1) & log_snr >= 1.5]
    if (nrow(subset_k) >= 50 && nrow(subset_k) <= 300) {
      fixture_windowed <- subset_k[, .(mz, log_snr)]
      cat("  Found windowed region:", nrow(fixture_windowed), "points in mz [",
          round(min(fixture_windowed$mz), 2), ",",
          round(max(fixture_windowed$mz), 2), "]\n")
      break
    }
  }
  if (!is.null(fixture_windowed) && nrow(fixture_windowed) >= 50) break
}

if (is.null(fixture_windowed) || nrow(fixture_windowed) < 20) {
  ordered_data <- all_data[log_snr >= 2][order(mz)]
  mid <- nrow(ordered_data) %/% 2
  fixture_windowed <- ordered_data[max(1, mid - 50):min(nrow(ordered_data), mid + 49),
                                    .(mz, log_snr)]
  cat("  Fallback: using", nrow(fixture_windowed), "points\n")
}

saveRDS(as.matrix(fixture_windowed), file.path(FIXTURE_DIR, "windowed_gmm_data.rds"))

# =====================================================================
# FIXTURE 4: collapse_peaks
# Need: A set of peaks with known close-ppm neighbors
# =====================================================================
cat("\n=== Fixture 4: collapse_peaks ===\n")

ordered_all <- all_data[log_snr >= 2][order(mz)]
ordered_all[, ppm_to_next := c(diff(mz) / mz[-.N] * 1e6, NA)]

close_pairs <- ordered_all[ppm_to_next <= 10 & ppm_to_next > 0]
cat("  Pairs within 10 ppm:", nrow(close_pairs), "\n")

very_close <- close_pairs[ppm_to_next <= 2]
medium <- close_pairs[ppm_to_next > 2 & ppm_to_next <= 5]
wide <- close_pairs[ppm_to_next > 5 & ppm_to_next <= 10]

get_with_neighbor <- function(dt, oa, n = 5) {
  if (nrow(dt) == 0) return(data.table(mz = numeric(0), snr = numeric(0)))
  selected <- head(dt, n)
  result <- rbindlist(lapply(seq_len(nrow(selected)), function(i) {
    row_mz <- selected$mz[i]
    idx <- which.min(abs(oa$mz - row_mz))
    if (idx < nrow(oa)) {
      oa[c(idx, idx + 1), .(mz, snr = exp(log_snr))]
    } else {
      oa[idx, .(mz, snr = exp(log_snr))]
    }
  }))
  unique(result, by = "mz")
}

fixture_collapse <- rbindlist(list(
  get_with_neighbor(very_close, ordered_all, 5),
  get_with_neighbor(medium, ordered_all, 5),
  get_with_neighbor(wide, ordered_all, 5)
))
fixture_collapse <- unique(fixture_collapse, by = "mz")
setorder(fixture_collapse, mz)
cat("  Collapse fixture rows:", nrow(fixture_collapse), "\n")

saveRDS(fixture_collapse, file.path(FIXTURE_DIR, "collapse_real_peaks.rds"))

# =====================================================================
# FIXTURE 5: Edge cases
# =====================================================================
cat("\n=== Fixture 5: Edge cases ===\n")

# Single point
single_point <- all_data[log_snr >= 4][sample(.N, 1), .(mz, log_snr)]
cat("  Single point: mz =", single_point$mz, ", log_snr =", single_point$log_snr, "\n")

# Two points: pick two nearby real peaks
two_nearby <- all_data[log_snr >= 3][order(mz)]
two_nearby[, ppm_diff := c(diff(mz) / mz[-.N] * 1e6, NA)]
close_pair_idx <- which(two_nearby$ppm_diff <= 5 & two_nearby$ppm_diff > 0)[1]
two_points <- two_nearby[c(close_pair_idx, close_pair_idx + 1), .(mz, log_snr)]
cat("  Two points: mz =", paste(round(two_points$mz, 4), collapse = ", "), "\n")

# Three points clustered
three_nearby_idx <- which(two_nearby$ppm_diff <= 3 & two_nearby$ppm_diff > 0)
three_points <- NULL
for (idx in three_nearby_idx) {
  if ((idx + 1) %in% three_nearby_idx) {
    three_points <- two_nearby[c(idx, idx + 1, idx + 2), .(mz, log_snr)]
    break
  }
}
if (is.null(three_points)) {
  three_points <- two_nearby[three_nearby_idx[1]:(three_nearby_idx[1] + 2), .(mz, log_snr)]
}
cat("  Three points: mz =", paste(round(three_points$mz, 4), collapse = ", "), "\n")

# Large cluster: a dense m/z region with > 100 points
large_cluster <- NULL
for (k in seq_along(spectra)) {
  spec_k <- spectra[[k]]
  dense_window <- spec_k[, .N, by = .(floor_val = floor(mz / 0.1))]
  dense_window <- dense_window[N >= 100]
  if (nrow(dense_window) > 0) {
    win_val <- dense_window[which.max(N)]$floor_val
    large_cluster <- spec_k[floor(mz / 0.1) == win_val, .(mz, log_snr)]
    cat("  Large cluster:", nrow(large_cluster), "points around mz ~",
        round(mean(large_cluster$mz), 2), "\n")
    break
  }
}

if (is.null(large_cluster) || nrow(large_cluster) < 50) {
  large_cluster <- all_data[log_snr >= 1][order(mz)][1:150, .(mz, log_snr)]
  cat("  Fallback large cluster:", nrow(large_cluster), "points\n")
}

saveRDS(as.matrix(single_point), file.path(FIXTURE_DIR, "single_point.rds"))
saveRDS(as.matrix(two_points), file.path(FIXTURE_DIR, "two_points.rds"))
saveRDS(as.matrix(three_points), file.path(FIXTURE_DIR, "three_points.rds"))
saveRDS(as.matrix(large_cluster), file.path(FIXTURE_DIR, "large_cluster.rds"))

# =====================================================================
# FIXTURE 6: Merge-specific data
# Need: two tight groups well separated from each other
# =====================================================================
cat("\n=== Fixture 6: Merge test data ===\n")

merge_data <- NULL
for (k in seq_along(spectra)) {
  spec_k <- copy(spectra[[k]])
  spec_k[, win_01 := floor(mz / 0.1)]
  win_counts <- spec_k[log_snr >= 2, .(n = .N, mean_mz = mean(mz)), by = win_01]
  win_counts <- win_counts[n >= 5 & n <= 20]
  if (nrow(win_counts) >= 2) {
    setorder(win_counts, mean_mz)
    win_counts[, gap := c(diff(mean_mz), NA)]
    pair_win <- win_counts[gap > 0.02 & gap < 0.15]
    if (nrow(pair_win) > 0) {
      w1 <- pair_win$win_01[1]
      w2 <- w1 + 1
      merge_data <- spec_k[win_01 %in% c(w1, w2) & log_snr >= 2, .(mz, log_snr)]
      if (nrow(merge_data) >= 8) {
        cat("  Merge fixture:", nrow(merge_data), "points in two groups\n")
        break
      }
    }
  }
}

if (is.null(merge_data) || nrow(merge_data) < 5) {
  merge_data <- fixture_fit
  cat("  Reusing GMM fit fixture for merge test\n")
}

saveRDS(as.matrix(merge_data), file.path(FIXTURE_DIR, "merge_two_groups.rds"))

# =====================================================================
# FIXTURE 7: Likelihood test data
# Need: a very tight cluster for predictable likelihood computations
# =====================================================================
cat("\n=== Fixture 7: Likelihood test data ===\n")

tight <- all_data[log_snr >= 4]
tight[, win_tiny := floor(mz / 0.01)]
tight_wins <- tight[, .(n = .N, sd_mz = sd(mz), mean_mz = mean(mz),
                          sd_snr = sd(log_snr)), by = win_tiny]
tight_wins[, ppm_sd := sd_mz / mean_mz * 1e6]
best_tight <- tight_wins[n >= 3 & n <= 10 & ppm_sd < 5 & !is.na(ppm_sd)]

if (nrow(best_tight) > 0) {
  chosen <- best_tight[which.min(ppm_sd)]
  fixture_likelihood <- tight[win_tiny == chosen$win_tiny, .(mz, log_snr)]
  cat("  Likelihood fixture:", nrow(fixture_likelihood), "points, ppm_sd =",
      round(chosen$ppm_sd, 3), "\n")
} else {
  fixture_likelihood <- as.data.table(fixture_fit)[1:min(5, nrow(fixture_fit))]
  cat("  Fallback: using first 5 points from fit fixture\n")
}

saveRDS(as.matrix(fixture_likelihood), file.path(FIXTURE_DIR, "likelihood_tight_cluster.rds"))

# =====================================================================
# Summary
# =====================================================================
cat("\n=== Summary of fixtures ===\n")
fixtures <- list.files(FIXTURE_DIR, pattern = "\\.rds$", full.names = TRUE)
for (f in sort(fixtures)) {
  obj <- readRDS(f)
  if (is.matrix(obj)) {
    cat(sprintf("  %-35s %d x %d  (matrix)\n", basename(f), nrow(obj), ncol(obj)))
  } else if (is.data.table(obj) || is.data.frame(obj)) {
    cat(sprintf("  %-35s %d x %d  (data.table)\n", basename(f), nrow(obj), ncol(obj)))
  }
}
cat("\nAll fixtures saved to:", normalizePath(FIXTURE_DIR), "\n")
