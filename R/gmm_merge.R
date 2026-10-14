#' Find nearest cluster pairs using a windowed search
#'
#' Given a matrix of cluster representatives, finds the closest cluster pairs
#' by sorting on m/z and searching within a sliding window of \code{k_neighbors}
#' offset positions. Supports 1D (2-col: ID, mz) and 2D (3-col: ID, mz, log_snr).
#'
#' @param cluster_reps Numeric matrix. 2 columns (ID, mu_mz) for 1D mode,
#'   3 columns (ID, mu_mz, mu_log_snr) for 2D mode.
#' @param multiplier Numeric: penalty weight applied to the m/z axis.
#' @param n_dist Integer: number of closest pairs to return.
#' @param k_neighbors Integer: maximum offset in the sorted order to search.
#' @return A 2-column integer matrix of cluster ID pairs, sorted by distance.
#' @export
find_cluster_indices_windowed <- function(cluster_reps, multiplier, n_dist, k_neighbors = 20) {
  n <- nrow(cluster_reps)
  if (n < 2) return(matrix(numeric(0), ncol = 2))
  is_1d <- ncol(cluster_reps) == 2L
  ord <- sort.int(cluster_reps[, 2], index.return = TRUE)$ix
  mz_sorted <- cluster_reps[ord, 2] * multiplier
  ids_sorted <- cluster_reps[ord, 1]
  if (!is_1d) log_snr_sorted <- cluster_reps[ord, 3]
  limit_k <- min(k_neighbors, n - 1)
  total_pairs <- n * limit_k
  res_id1 <- integer(total_pairs)
  res_id2 <- integer(total_pairs)
  res_dist <- numeric(total_pairs)
  counter <- 0L
  for (k in 1:limit_k) {
    valid_len <- n - k
    idx_i <- 1:valid_len
    idx_j <- (1 + k):n
    d_sq <- (mz_sorted[idx_i] - mz_sorted[idx_j])^2
    if (!is_1d) d_sq <- d_sq + (log_snr_sorted[idx_i] - log_snr_sorted[idx_j])^2
    start_pos <- counter + 1L
    end_pos <- counter + valid_len
    res_id1[start_pos:end_pos] <- ids_sorted[idx_i]
    res_id2[start_pos:end_pos] <- ids_sorted[idx_j]
    res_dist[start_pos:end_pos] <- d_sq
    counter <- end_pos
  }
  if (counter > 0) {
    length(res_dist) <- counter
    length(res_id1) <- counter
    length(res_id2) <- counter
    n_take <- min(n_dist, counter)
    # Only the n_take closest pairs are ever used, so select them rather than ordering
    # every candidate: fully sorting all n*k_neighbors distances was the largest single
    # cost in the fit. The shortlist is then ordered by the same comparison the full sort
    # used, so both the chosen pairs and their order are unchanged.
    if (n_take < counter) {
      cutoff <- sort.int(res_dist, partial = n_take)[n_take]
      cand <- which(res_dist <= cutoff)
    } else {
      cand <- seq_len(counter)
    }
    ord_cand <- sort.int(res_dist[cand], index.return = TRUE, method = "quick")$ix
    top <- cand[ord_cand[1:n_take]]
    return(cbind(res_id1[top], res_id2[top]))
  } else {
    return(matrix(numeric(0), ncol = 2))
  }
}


#' Merge two clusters
#'
#' The larger cluster absorbs the smaller. Cluster means are recomputed as
#' weighted averages, and m/z variance is updated from the model coefficients.
#' Supports 1D and 2D modes, detected from \code{ncol(input$mu)}.
#'
#' @param input GMM state list from \code{\link{initialize_pars_fast}}.
#' @param cluster_reps_input Numeric matrix of cluster representatives.
#'   2 columns (ID, mz) for 1D, 3 columns (ID, mz, log_snr) for 2D.
#' @param cluster_pair Integer vector of length 2: the two cluster IDs to merge.
#' @return The updated \code{input} list with the merge applied.
#' @export
merge_clusters_fast <- function(input, cluster_reps_input, cluster_pair) {
  id_1 <- cluster_pair[1]
  id_2 <- cluster_pair[2]
  idx_1 <- input$point_indices[[id_1]]
  idx_2 <- input$point_indices[[id_2]]
  count_1 <- length(idx_1)
  count_2 <- length(idx_2)
  if (count_1 >= count_2) {
    new_cluster_index <- id_1
    old_cluster_index <- id_2
    points_moving <- idx_2
    all_points <- c(idx_1, idx_2)
    old_cluster_npoints <- count_2
    new_cluster_npoints <- count_1
  } else {
    new_cluster_index <- id_2
    old_cluster_index <- id_1
    points_moving <- idx_1
    all_points <- c(idx_2, idx_1)
    old_cluster_npoints <- count_1
    new_cluster_npoints <- count_2
  }
  input$clusters[points_moving] <- new_cluster_index
  input$point_indices[[new_cluster_index]] <- all_points
  input$point_indices[old_cluster_index] <- list(NULL)
  row_old <- which(cluster_reps_input[, 1] == old_cluster_index)
  row_new <- which(cluster_reps_input[, 1] == new_cluster_index)
  old_mu_x <- cluster_reps_input[row_old, 2]
  new_mu_x <- cluster_reps_input[row_new, 2]
  total_pts <- old_cluster_npoints + new_cluster_npoints
  weighted_mu_x <- (old_mu_x * old_cluster_npoints +
                     new_mu_x * new_cluster_npoints) / total_pts
  input$mu[all_points, 1] <- weighted_mu_x
  ndim <- ncol(input$mu)
  if (ndim >= 2L) {
    old_mu_y <- cluster_reps_input[row_old, 3]
    new_mu_y <- cluster_reps_input[row_new, 3]
    weighted_mu_y <- (old_mu_y * old_cluster_npoints +
                       new_mu_y * new_cluster_npoints) / total_pts
    input$mu[all_points, 2] <- weighted_mu_y
  }
  input$sigma_var_x[all_points] <- (weighted_mu_x * input$model_coefs[1])^2
  input
}
