#' Fit agglomerative Gaussian mixture model
#'
#' Iteratively merges the pair of clusters that maximizes the total
#' log-likelihood, tracking BIC at each step. Stops when no more valid
#' merge candidates exist. Supports 1D (m/z only) and 2D (m/z + log SNR).
#'
#' @param x Numeric matrix: 1 column for 1D, 2 columns for 2D.
#' @param model_coefs Numeric vector from \code{\link{initialize_var_coefs_fast}}.
#'   Length 1 for 1D, length 2 for 2D.
#' @param sigma_multiplier Numeric vector: scaling factors for variances.
#'   Length 1 for 1D, length 2 for 2D.
#' @param mz_penalty Numeric: penalty weight for the m/z axis in cluster search.
#' @param n_dist Integer: number of nearest cluster pairs to evaluate per iteration.
#' @param plot_iter Logical: currently unused, reserved for future plotting.
#' @param k_neighbors Integer: how many nearest clusters are considered as merge
#'   candidates on each iteration. Default 20.
#' @param keep_all_assignments Logical: retain the cluster assignment from every
#'   merge iteration rather than only the criterion-optimal one. Costs O(n^2)
#'   memory and is only needed for diagnostics; the fit is unaffected.
#' @param metric Character or function: the information criterion used to choose the
#'   number of components -- "AIC", "BIC" or "AICc" -- or a function computing one from the
#'   log-likelihood, parameter count and observation count. Default "BIC".
#' @return A list with:
#'   \describe{
#'     \item{m}{Final GMM state list.}
#'     \item{LL_hist}{Log-likelihood history.}
#'     \item{store_cluster_assignments}{List of cluster assignment vectors at each step.}
#'     \item{store_distinct_clusters}{Number of distinct clusters at each step.}
#'     \item{BICs}{BIC values at each step.}
#'   }
#' @export
model.fit_fast <- function(x, model_coefs, sigma_multiplier, mz_penalty,
                           n_dist = 10, plot_iter = FALSE, metric = "BIC",
                           k_neighbors = 20L, keep_all_assignments = FALSE) {
  if (!is.matrix(x)) x <- as.matrix(x)
  ndim <- ncol(x)
  m <- initialize_pars_fast(x, model_coefs)
  l2p <- log(2 * pi)
  if (ndim == 1L) {
    get_LL_values <- function(m_obj, indices) {
      dat_x <- m_obj$spec[indices, 1]
      mu_x <- m_obj$mu[indices, 1]
      vx <- m_obj$sigma_var_x[indices] * sigma_multiplier[1]
      -0.5 * (l2p + log(vx) + (dat_x - mu_x)^2 / vx)
    }
  } else {
    get_LL_values <- function(m_obj, indices) {
      dat_x <- m_obj$spec[indices, 1]
      dat_y <- m_obj$spec[indices, 2]
      mu_x <- m_obj$mu[indices, 1]
      mu_y <- m_obj$mu[indices, 2]
      vx <- m_obj$sigma_var_x[indices] * sigma_multiplier[1]
      vy <- m_obj$sigma_var_y[indices] * sigma_multiplier[2]
      ldet <- log(vx * vy)
      mdsq <- ((dat_x - mu_x)^2 / vx) + ((dat_y - mu_y)^2 / vy)
      -0.5 * (2 * l2p + ldet + mdsq)
    }
  }
  n_points <- nrow(x)
  current_LL_values <- get_LL_values(m, 1:n_points)
  current_total_LL <- sum(current_LL_values)
  uniq_clus <- unique(m$clusters)
  first_occ_idx <- match(uniq_clus, m$clusters)
  if (ndim == 1L) {
    cluster_reps <- cbind(uniq_clus, m$mu[first_occ_idx, 1])
  } else {
    cluster_reps <- cbind(uniq_clus, m$mu[first_occ_idx, 1],
                          m$mu[first_occ_idx, 2])
  }
  max_iterations <- n_points
  LL_hist <- numeric(max_iterations)
  store_distinct_clusters <- numeric(max_iterations)
  store_cluster_assignments <- vector("list", max_iterations)
  current_iteration <- 1L
  LL_hist[current_iteration] <- current_total_LL
  store_distinct_clusters[current_iteration] <- length(uniq_clus)
  # Only the assignment at the criterion-optimal iteration is ever read, so keeping one
  # per iteration cost n_points vectors of length n_points -- quadratic, and the reason
  # dense cross-sample bands exhausted memory. Track the running optimum instead and fill
  # that single slot at the end. The rule below is exactly which.min: strictly-better wins,
  # so the first minimum is kept. A user-supplied metric function may not be elementwise,
  # so that case keeps the original behaviour.
  track_best <- !is.function(metric) && !keep_all_assignments
  if (track_best) {
    best_crit <- AIC_BIC(loglik = current_total_LL, nParams = ndim * length(uniq_clus),
                         nObs = n_points, metric = metric)
    best_iter <- current_iteration
    best_assignments <- m$clusters
  } else {
    store_cluster_assignments[[current_iteration]] <- m$clusters
  }
  while (current_iteration < max_iterations) {
    cluster_indices <- find_cluster_indices_windowed(
      cluster_reps, multiplier = mz_penalty, n_dist = n_dist, k_neighbors = k_neighbors
    )
    if (nrow(cluster_indices) == 0L) break
    n_clus_merge <- nrow(cluster_indices)
    best_loglik <- -Inf
    best_merge_idx <- 0
    # One vectorised lookup for every candidate pair. Matching inside the loop
    # rescanned the cluster table once per pair, which dominated the runtime.
    cand_rows <- matrix(match(cluster_indices, cluster_reps[, 1]),
                        nrow = n_clus_merge)
    for (j in seq_len(n_clus_merge)) {
      id1 <- cluster_indices[j, 1]
      id2 <- cluster_indices[j, 2]
      r1 <- cand_rows[j, 1]
      r2 <- cand_rows[j, 2]
      idx1 <- m$point_indices[[id1]]
      idx2 <- m$point_indices[[id2]]
      all_idx <- c(idx1, idx2)
      mu_x1 <- cluster_reps[r1, 2]
      mu_x2 <- cluster_reps[r2, 2]
      n1 <- length(idx1)
      n2 <- length(idx2)
      wt_mu_x <- (mu_x1 * n1 + mu_x2 * n2) / (n1 + n2)
      dat_x <- m$spec[all_idx, 1]
      new_vx <- ((wt_mu_x * m$model_coefs[1])^2) * sigma_multiplier[1]
      if (ndim == 1L) {
        ldet <- log(new_vx)
        mdsq <- (dat_x - wt_mu_x)^2 / new_vx
        new_LL_chunk <- -0.5 * (l2p + ldet + mdsq)
      } else {
        mu_y1 <- cluster_reps[r1, 3]
        mu_y2 <- cluster_reps[r2, 3]
        wt_mu_y <- (mu_y1 * n1 + mu_y2 * n2) / (n1 + n2)
        dat_y <- m$spec[all_idx, 2]
        new_vy <- ((m$model_coefs[2])^2) * sigma_multiplier[2]
        ldet <- log(new_vx * new_vy)
        mdsq <- ((dat_x - wt_mu_x)^2 / new_vx) +
                ((dat_y - wt_mu_y)^2 / new_vy)
        new_LL_chunk <- -0.5 * (2 * l2p + ldet + mdsq)
      }
      delta_LL <- sum(new_LL_chunk) - sum(current_LL_values[all_idx])
      if ((current_total_LL + delta_LL) > best_loglik) {
        best_loglik <- current_total_LL + delta_LL
        best_merge_idx <- j
      }
    }
    best_pair <- cluster_indices[best_merge_idx, ]
    m <- merge_clusters_fast(m, cluster_reps, best_pair)
    id1 <- best_pair[1]
    id2 <- best_pair[2]
    if (!is.null(m$point_indices[[id1]])) {
      kept_id <- id1
      gone_id <- id2
    } else {
      kept_id <- id2
      gone_id <- id1
    }
    indices_changed <- m$point_indices[[kept_id]]
    new_vals <- get_LL_values(m, indices_changed)
    current_LL_values[indices_changed] <- new_vals
    current_total_LL <- best_loglik
    row_kept <- match(kept_id, cluster_reps[, 1])
    any_pt <- indices_changed[1]
    cluster_reps[row_kept, 2] <- m$mu[any_pt, 1]
    if (ndim >= 2L) cluster_reps[row_kept, 3] <- m$mu[any_pt, 2]
    cluster_reps <- cluster_reps[cluster_reps[, 1] != gone_id, , drop = FALSE]
    current_iteration <- current_iteration + 1L
    LL_hist[current_iteration] <- current_total_LL
    store_distinct_clusters[current_iteration] <- nrow(cluster_reps)
    if (track_best) {
      crit <- AIC_BIC(loglik = current_total_LL,
                      nParams = ndim * nrow(cluster_reps),
                      nObs = n_points, metric = metric)
      if (crit < best_crit) {
        best_crit <- crit
        best_iter <- current_iteration
        best_assignments <- m$clusters
      }
    } else {
      store_cluster_assignments[[current_iteration]] <- m$clusters
    }
  }
  # Each GMM cluster has 2 free parameters: m/z mean and log SNR mean.
  # Variances are fixed by model_coefs and mixing weights are not estimated.
  # The previous version passed nParams = k, which under-penalized model
  # complexity by half and caused systematic oversplitting.
  if (track_best) store_cluster_assignments[[best_iter]] <- best_assignments
  criterion_values <- AIC_BIC(
    loglik = LL_hist[1:current_iteration],
    nParams = ndim * store_distinct_clusters[1:current_iteration],
    nObs = nrow(x),
    metric = metric)
  list(
    m = m,
    LL_hist = LL_hist[1:current_iteration],
    store_cluster_assignments = store_cluster_assignments[1:current_iteration],
    store_distinct_clusters = store_distinct_clusters[1:current_iteration],
    criterion_values = criterion_values,
    metric = metric)
}
