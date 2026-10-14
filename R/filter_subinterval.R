#' Filter GMM clusters by replicate_scan presence fraction
#'
#' For each cluster, computes the fraction of replicate scans, i.e. acquisition
#' repetitions within a (full_scan, sim_window) cell, that contained at least one
#' of the cluster's points. Returns the cluster IDs at or above the
#' threshold.
#'
#' @param dat data.table with columns: \code{full_scan}, \code{sim_window},
#'   \code{replicate_scan}, and a cluster column (see \code{cluster_col}).
#'   Typically the post-\code{spectrum_to_windows} data with cluster
#'   assignments from \code{cluster_scan_windows} attached row-wise.
#' @param cluster_col Character: name of the cluster column. Default
#'   \code{"cluster"}.
#' @param min_fraction Numeric in (0, 1): minimum per-cluster fraction.
#'   Default 0.25.
#' @return A list:
#'   \describe{
#'     \item{keep_clusters}{Integer vector of cluster IDs at or above the
#'       threshold (NAs in cluster col are excluded).}
#'     \item{cluster_info}{data.table with one row per cluster:
#'       \code{cluster, n_si, total_si, fraction}.}
#'     \item{n_removed}{Integer: clusters removed.}
#'     \item{n_total}{Integer: clusters before filter.}
#'   }
#' @export
filter_by_replicate_scan_fraction <- function(dat,
                                           cluster_col = "cluster",
                                           min_fraction = 0.25) {
  stopifnot(is.numeric(min_fraction),
            length(min_fraction) == 1L,
            min_fraction >= 0, min_fraction <= 1)
  required <- c("full_scan", "sim_window", "replicate_scan", cluster_col)
  missing  <- setdiff(required, names(dat))
  if (length(missing))
    stop("dat is missing required columns: ", paste(missing, collapse = ", "))
  
  ###### per (cluster, full_scan, sim_window) numerator ######
  per_cell_num <- dat[!is.na(get(cluster_col)),
                      .(n_si_in_cell = data.table::uniqueN(replicate_scan)),
                      by = c(cluster_col, "full_scan", "sim_window")]
  
  ###### per (full_scan, sim_window) denominator ######
  per_cell_den <- dat[, .(total_si = data.table::uniqueN(replicate_scan)),
                      by = .(full_scan, sim_window)]
  
  per_cell <- merge(per_cell_num, per_cell_den,
                    by = c("full_scan", "sim_window"), all.x = TRUE)
  
  cluster_info <- per_cell[, .(n_si     = sum(n_si_in_cell),
                               total_si = sum(total_si)),
                           by = c(cluster_col)]
  cluster_info[, fraction := n_si / total_si]
  
  keep <- cluster_info[fraction >= min_fraction, get(cluster_col)]
  n_total <- nrow(cluster_info)
  list(keep_clusters = keep,
       cluster_info  = cluster_info,
       n_removed     = n_total - length(keep),
       n_total       = n_total)
}