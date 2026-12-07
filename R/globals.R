# data.table evaluates column names inside [ ], which static analysis cannot see: to R CMD
# check they look like undefined global variables.
globalVariables(c(
  ".", ".row_idx", "band_id", "center_mz", "centroid_mz", "cluster", "clusters", "count",
  "feature", "feature_index", "file_path", "fraction", "full_scan", "i.cluster",
  "i.feature", "i.lower_edge", "i.new_cluster", "i.upper_edge", "is_ring", "is_ringing",
  "j", "k", "local_feature", "log_snr", "lower_edge", "mass_shift", "mass_shifts",
  "max_mz", "min_log_snr", "min_mz", "mx", "mz", "n_peaks", "n_reps", "n_si",
  "n_si_in_cell", "name", "ndet", "orig_index", "passes_qc", "ppm_shift", "ppm_shifts",
  "rep_files", "rep_id", "rep_log_snr", "replicate_file", "replicate_scan", "score",
  "sim_window", "snr", "spread_ppm", "src", "strain1", "strain2", "sw", "total_log_snr",
  "total_si", "upper_edge", "v", "value", "w", "win_lower", "win_upper", "window",
  "z_log_snr", "z_mz"
))
