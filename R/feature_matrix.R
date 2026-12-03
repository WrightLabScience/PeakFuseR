#' Find true centroid features via 1D GMM clustering
#'
#' Pools all m/z values across samples, applies 1D windowed GMM clustering
#' to discover distinct features, and computes per-feature centres and
#' aggregate scores. Because the clustering already assigns every input point
#' to a feature, the per-point assignment is returned on request so callers
#' can build a sample-by-feature matrix directly, without a second ppm match.
#'
#' @param mz_vec Numeric: all m/z values (concatenated across samples).
#' @param prob_vec Numeric: corresponding values (probabilities or scores).
#' @param window_size Numeric: sliding window width in Da (default 0.2).
#' @param metric Character: Information criterion applied to select GMM fit - AIC, BIC or AICc (default BIC).
#' @param return_assignments Logical: if FALSE (default) return a
#'   \code{data.table} of \code{mz}, \code{score} as before. If TRUE, return a
#'   list with \code{centroids} (\code{feature}, \code{mz}, \code{score}) and
#'   \code{assigned} (\code{orig_index}, \code{feature}, \code{value}), one
#'   \code{assigned} row per input point. \code{feature} is the row index of
#'   the point's cluster in the m/z-sorted centroid list.
#' @param model_coef_mz Numeric or NULL: coefficient relating a feature's within-feature
#'   m/z standard deviation to its m/z, used to parameterise the Gaussian fit across the
#'   mass range. NULL estimates it from \code{mz_vec}.
#' @return See \code{return_assignments}.
#' @importFrom Matrix Matrix
#' @export
find_true_centroids <- function(mz_vec, prob_vec,
                                model_coef_mz = NULL,
                                window_size = 0.2,
                                metric = "BIC",
                                return_assignments = FALSE) {
  gmm_result <- run_windowed_gmm_1d(mz_vec,
                                    model_coef_mz = model_coef_mz,
                                    window_size = window_size,
                                    metric = metric)
  dt <- data.table::data.table(orig_index = seq_along(mz_vec),
                               mz = mz_vec, value = prob_vec,
                               cluster = gmm_result$clusters)
  centroids <- dt[, .(mz = mean(mz), score = sum(value)), by = cluster]
  data.table::setorder(centroids, mz)
  centroids[, feature := .I]
  if (!return_assignments) {
    return(centroids[, .(mz, score)])
  }
  dt[centroids, feature := i.feature, on = "cluster"]
  list(centroids = centroids[, .(feature, mz, score)],
       assigned  = dt[, .(orig_index, feature, value)])
}

#' Parallelized m/z based centroid discovery across samples
#'
#' Splits the m/z range into non-overlapping middle
#' zones, each surrounded by a buffer of width \code{band_buffer} Da. Runs
#' \code{\link{find_true_centroids}} on each band's full processing window
#' (middle + buffers) in parallel via \code{parallel::mclapply}. A feature (and
#' all of its member points) is emitted by exactly one band -- the band whose
#' middle zone contains the feature's centroid -- even when its members
#' straddle the middle boundary.
#'
#' The band buffer must exceed the GMM sliding window width (\code{4 *
#' window_size} = 0.8 Da by default) so each band has access to the same
#' neighbours \code{find_true_centroids} would have seen on the full input.
#' At \code{band_buffer = 2} Da this is comfortably satisfied.
#'
#' If \code{nCores <= 1} or only one band would result, falls back directly
#' to \code{\link{find_true_centroids}} with no overhead.
#'
#' @param mz_vec,prob_vec,model_coef_mz,window_size,metric Same as for
#'   \code{\link{find_true_centroids}}. \code{model_coef_mz} should be
#'   pre-computed (e.g., via
#'   \code{\link{initialize_var_coefs_cross_sample}}) on the full input,
#'   not re-estimated per band.
#' @param nCores Integer: number of parallel workers. Default 1 (sequential).
#' @param band_size Numeric: width of each band's middle zone in Da. Default 25.
#' @param band_buffer Numeric: buffer width on each side of the middle zone
#'   in Da. Must be > 0.8 Da; default 2.
#' @param progress Logical: if TRUE, emit a per-band progress line to stderr as
#'   each band is processed (default FALSE).
#' @param return_assignments Logical: passed through to
#'   \code{\link{find_true_centroids}}; if TRUE the return is the same
#'   \code{list(centroids, assigned)} shape, with globally-unique
#'   \code{feature} IDs and \code{orig_index} indexing \code{mz_vec}.
#' @return If \code{return_assignments = FALSE} (default), a \code{data.table}
#'   of \code{mz}, \code{score} sorted by \code{mz}. If TRUE, a
#'   \code{list(centroids, assigned)} as in \code{\link{find_true_centroids}}.
#' @param band_buffer_window_mult Numeric: \code{band_buffer} must exceed this multiple
#'   of \code{window_size}, so each band sees the neighbours an unbanded fit would have.
#'   Default 4.
#' @param band_buffer_pad Numeric: padding added when \code{band_buffer} has to be raised
#'   to satisfy that rule. Default 0.2.
#' @export
find_true_centroids_parallel <- function(mz_vec, prob_vec,
                                         model_coef_mz = NULL,
                                         window_size = 0.2,
                                         metric = "BIC",
                                         nCores = 1L,
                                         band_size = 25,
                                         band_buffer = 2,
                                         return_assignments = FALSE,
                                         progress = FALSE,
                                         band_buffer_window_mult = 4,
                                         band_buffer_pad = 0.2) {
  if (band_buffer <= band_buffer_window_mult * window_size) {
    warning(sprintf(
      "band_buffer (%.2f) must exceed 4*window_size (%.2f); using %.2f.",
      band_buffer, band_buffer_window_mult * window_size,
      band_buffer_window_mult * window_size + band_buffer_pad))
    band_buffer <- band_buffer_window_mult * window_size + band_buffer_pad
  }

  mz_min <- min(mz_vec)
  mz_max <- max(mz_vec)
  starts <- seq(mz_min, mz_max, by = band_size)
  n_bands <- length(starts)

  ###### single-band or sequential fallback
  if (nCores <= 1L || n_bands <= 1L) {
    return(find_true_centroids(mz_vec, prob_vec,
                               model_coef_mz = model_coef_mz,
                               window_size   = window_size,
                               metric        = metric,
                               return_assignments = return_assignments))
  }

  ###### band table: middle [mid_start, mid_end), processing [proc_start, proc_end)
  bands <- data.frame(
    band_id      = seq_len(n_bands),
    mid_start    = starts,
    mid_end      = c(starts[-1], mz_max + 1e-9),
    proc_start   = pmax(starts - band_buffer, mz_min),
    proc_end     = pmin(c(starts[-1], mz_max + 1e-9) + band_buffer,
                        mz_max + band_buffer + 1e-9)
  )

  ###### sort once for efficient subsetting
  ord <- order(mz_vec)
  mz_sorted   <- mz_vec[ord]
  prob_sorted <- prob_vec[ord]

  process_band <- function(b) {
    if (progress) cat(sprintf("  [centroid band %d/%d]\n", b, n_bands), file = stderr())
    lo <- findInterval(bands$proc_start[b], mz_sorted, all.inside = FALSE)
    hi <- findInterval(bands$proc_end[b],   mz_sorted, all.inside = FALSE)
    lo <- max(lo, 1L)
    if (hi < lo) return(NULL)
    band_idx  <- lo:hi
    band_mz   <- mz_sorted[band_idx]
    band_prob <- prob_sorted[band_idx]
    if (length(band_mz) < 2L) return(NULL)

    fc <- find_true_centroids(band_mz, band_prob,
                              model_coef_mz = model_coef_mz,
                              window_size   = window_size,
                              metric        = metric,
                              return_assignments = TRUE)

    ###### keep points whose cluster centroid falls in this band's middle zone
    cent_mz <- fc$centroids$mz[fc$assigned$feature]
    own <- cent_mz >= bands$mid_start[b] & cent_mz < bands$mid_end[b]
    if (!any(own)) return(NULL)

    orig_flat <- ord[band_idx]
    data.table::data.table(
      orig_index    = orig_flat[fc$assigned$orig_index][own],
      band_id       = b,
      local_feature = fc$assigned$feature[own],
      centroid_mz   = cent_mz[own],
      value         = fc$assigned$value[own])
  }

  results <- parallel::mclapply(seq_len(n_bands), process_band,
                                mc.cores = nCores,
                                mc.preschedule = FALSE)
  pts <- data.table::rbindlist(results[!sapply(results, is.null)])

  if (nrow(pts) == 0L) {
    if (!return_assignments)
      return(data.table::data.table(mz = numeric(0), score = numeric(0)))
    return(list(
      centroids = data.table::data.table(feature = integer(0),
                                         mz = numeric(0), score = numeric(0)),
      assigned  = data.table::data.table(orig_index = integer(0),
                                         feature = integer(0),
                                         value = numeric(0))))
  }

  ###### globally-unique feature IDs: (band_id, local_feature) ordered by m/z
  feat <- pts[, .(mz = centroid_mz[1L]), by = .(band_id, local_feature)]
  data.table::setorder(feat, mz)
  feat[, feature := .I]
  pts[feat, feature := i.feature, on = .(band_id, local_feature)]

  centroids <- pts[, .(mz = centroid_mz[1L], score = sum(value)), by = feature]
  data.table::setorder(centroids, feature)

  if (!return_assignments)
    return(centroids[, .(mz, score)])

  list(centroids = centroids[, .(feature, mz, score)],
       assigned  = pts[, .(orig_index, feature, value)])
}

#' Map an arbitrary peaklist onto a master feature list
#'
#' Standalone utility for placing the peaks of one spectrum/replicate onto an
#' existing sorted master m/z list, using nearest-neighbour matching within a
#' ppm tolerance (checks the left and right master candidate). This is NOT used
#' by \code{\link{build_feature_matrix}} (which builds its matrix directly from cluster
#' assignments); it is provided for downstream analyses that need to project a
#' raw peaklist onto a fixed feature list, e.g. per-replicate reproducibility
#' matrices. On collision the last matching peak wins.
#'
#' @param sample_mz Numeric: sample m/z values.
#' @param sample_values Numeric: values to map (probabilities, log SNR, etc.).
#' @param master_mz Numeric: sorted master m/z feature list.
#' @param ppm Numeric: maximum matching tolerance (default 8).
#' @return Numeric vector of \code{length(master_mz)} with mapped values.
#' @export
map_to_master <- function(sample_mz, sample_values, master_mz, ppm = 8) {
  row_values <- rep(0, length(master_mz))
  idx <- findInterval(sample_mz, master_mz)

  for (i in seq_along(sample_mz)) {
    candidates <- c(idx[i], idx[i] + 1L)
    candidates <- candidates[candidates > 0L & candidates <= length(master_mz)]
    if (length(candidates) == 0L) next

    dists <- abs(sample_mz[i] - master_mz[candidates]) /
             master_mz[candidates] * 1e6
    best <- which.min(dists)

    if (dists[best] <= ppm) {
      row_values[candidates[best]] <- sample_values[i]
    }
  }
  row_values
}
