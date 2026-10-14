#' Segment a raw spectrum into m/z windows with full_scan labels
#'
#' Detects instrument window boundaries from the m/z gap pattern in the data,
#' classifies chunks as SIM or survey (full-range scans), excludes survey
#' chunks, assigns each SIM point to a named full_scan/sim_window, and annotates
#' overlap regions.
#'
#' The instrument acquires data in a series of (possibly overlapping) m/z
#' windows. The user specifies the acquisition geometry via two vectors:
#' \code{mz_starts} (the start m/z of each acquired window, in acquisition
#' order) and \code{scan_widths} (the width in Da of each window). These
#' vectors encode both the window layout and the number of full scans. The
#' number of full scans is inferred from the repeating pattern: if there are 15
#' unique windows and the vectors have 30 elements, there are 2 full scans.
#'
#' Chunk boundaries are detected from large m/z gaps between consecutive rows.
#' Each chunk is classified as SIM (m/z range <= 1.5 * max window width) or
#' survey (wider range, e.g. full-range MS full scans). Survey chunks are excluded
#' from the output. For files without survey full scans (e.g. SubTap), all chunks
#' are retained and the output row count equals the input.
#'
#' @param dat A data.frame or data.table with at least an \code{mz} column
#'   (in acquisition order) plus any additional columns (intensity, snr, ...).
#' @param mz_starts Numeric vector: starting m/z of each acquired window, in
#'   acquisition order. For a QExactive Plus with 15 overlapping windows and
#'   2 full scans: \code{rep(seq(70, 1050, by = 70), 2)} (length 30).
#'   For cb_data with 16 windows and 1 full_scan: a length-16 vector.
#' @param scan_widths Numeric vector: width in Da of each window, same length
#'   as \code{mz_starts}. For uniform 100 Da windows: \code{rep(100, 30)}.
#' @return A data.table copy of \code{dat} (excluding any survey full_scan rows)
#'   with added columns:
#'   \describe{
#'     \item{name}{Integer row index in the original data.}
#'     \item{full_scan}{Integer (1 .. n_scans): which full scan the row belongs to.}
#'     \item{sim_window}{Character label, e.g. \code{"m/z: 0070 to 0170"}.}
#'     \item{replicate_scan}{Integer representing the identifier of replicate_scan within a SIM window}
#'   }
#' @export
#' @param gap_divisor Numeric: the inter-window gap is sought at
#'   \code{min(scan_widths) / gap_divisor}. Default 8.
#' @param gap_floor Numeric: absolute floor in Da for that gap. Default 10.
#' @param survey_width_factor Numeric: a chunk spanning more than this multiple of the
#'   widest scan window is treated as a full-range survey scan. Default 1.5.
spectrum_to_windows <- function(dat, mz_starts, scan_widths,
                                gap_divisor = 8,
                                gap_floor = 10,
                                survey_width_factor = 1.5) {
  dat <- data.table::as.data.table(dat)
  if (!"mz" %in% names(dat)) 
    stop("dat must contain an 'mz' column")
  
  # Validate inputs
  if (length(mz_starts) != length(scan_widths)) {
    stop("mz_starts and scan_widths must have the same length")
  }
  if (length(mz_starts) == 0L) 
    stop("mz_starts must not be empty")
  if (any(scan_widths <= 0)) 
    stop("all scan_widths must be positive")
  
  # Handle empty data
  if (nrow(dat) == 0L) {
    dat[, `:=`(c("name", "full_scan", "sim_window", "replicate_scan"),
               list(integer(0), integer(0), character(0), integer(0)))]
    return(dat)
  }
  
  # Derive instrument geometry from vectors
  n_total <- length(mz_starts)
  mz_ends <- mz_starts + scan_widths
  
  # Build unique window signatures to determine windows-per-scan
  win_sigs <- paste(mz_starts, scan_widths, sep = "_")
  unique_sigs <- unique(win_sigs)
  n_windows <- length(unique_sigs)
  
  # Determine n_scans from the repeating pattern
  if (n_total %% n_windows != 0L) {
    stop("mz_starts length (", n_total,
         ") is not a multiple of the number of ", 
         "unique windows (", n_windows, ")")
  }
  n_scans <- n_total %/% n_windows
  
  # Extract the single-scan window layout (first n_windows entries)
  ws_one <- mz_starts[seq_len(n_windows)]
  we_one <- mz_ends[seq_len(n_windows)]
  
  # Interval labels from the single-scan layout
  pad4 <- function(x) formatC(as.integer(x), width = 4, flag = "0")
  sim_window_names <- paste0("m/z: ", pad4(ws_one), " to ", pad4(we_one))
  
  # Detect chunk boundaries from gaps in the data
  mz_vals <- dat$mz
  n_rows <- nrow(dat)
  diffs <- abs(diff(mz_vals))
  
  # Heuristic: find the smallest "gap-like" diff to separate chunks.
  # Use min_width/8 (~12 Da for 100 Da windows) to catch narrow inter-window
  # gaps in non-uniform geometries (e.g. cb_data 20 Da gaps).
  
  min_width <- min(scan_widths)
  gap_min <- max(min_width / gap_divisor, gap_floor)
  tbl <- as.integer(names(table(round(diffs))))
  thresh <- tbl[tbl >= gap_min]
  thresh <- if (length(thresh) > 0) thresh[1L] - 1L else gap_min
  window_breaks <- which(diffs >= thresh)
  chunk_starts <- c(1L, window_breaks + 1L)
  chunk_ends <- c(window_breaks, n_rows)
  n_chunks <- length(chunk_starts)
  
  # Classify chunks as SIM or full MS survey "full scans"
  # Survey full scans span the full mass range (>> any single SIM window).
  # SIM chunks have m/z range <= window width
  max_width <- max(scan_widths)
  survey_thresh <- survey_width_factor * max_width
  is_sim <- logical(n_chunks)
  for (i in seq_len(n_chunks)) {
    chunk_range <- mz_vals[chunk_ends[i]] - mz_vals[chunk_starts[i]]
    is_sim[i] <- chunk_range <= survey_thresh
  }
  sim_idx <- which(is_sim)
  if (length(sim_idx) == 0L) {
    dat[, `:=`(c("name", "full_scan", "sim_window", "replicate_scan"),
               list(integer(0), integer(0), character(0), integer(0)))]
    return(dat[0L])
  }
  
  # Detect scan boundaries among SIM chunks
  if (n_scans > 1L && length(sim_idx) > 1L) {
    ###### m/z change between consecutive SIM chunks.
    ###### At a scan boundary the next chunk starts far below the previous
    ###### chunk's endpoint (instrument hops back to start of window list).
    sim_mz_steps <- numeric(length(sim_idx) - 1L)
    for (g in seq_along(sim_mz_steps)) {
      end_mz_g     <- mz_vals[chunk_ends[sim_idx[g]]]
      start_mz_nxt <- mz_vals[chunk_starts[sim_idx[g + 1L]]]
      sim_mz_steps[g] <- start_mz_nxt - end_mz_g
    }
    ###### scan boundaries are the n_scans - 1 most-negative steps
    n_boundaries <- min(n_scans - 1L, length(sim_mz_steps))
    boundary_pos <- sort(order(sim_mz_steps,
                               decreasing = FALSE)[seq_len(n_boundaries)])
    scan_of_sim <- rep(1L, length(sim_idx))
    for (b in seq_along(boundary_pos)) {
      scan_of_sim[(boundary_pos[b] + 1L):length(sim_idx)] <- b + 1L
    }
  } else {
    scan_of_sim <- rep(1L, length(sim_idx))
  }
  
  # Counter matrix [full_scan x sim_window] for replicate_scan assignment 
  replicate_scan_counter <- matrix(0L, nrow = n_scans, ncol = n_windows)
  
  # Assign each SIM chunk to replicate_scan, sim_window and full_scan
  dat_by_windows <- vector("list", length(sim_idx))
  for (i in seq_along(sim_idx)) {
    ci <- sim_idx[i]
    si <- chunk_starts[ci]
    ei <- chunk_ends[ci]
    chunk <- dat[si:ei, ]
    chunk[, name := si:ei]
    chunk_scan <- scan_of_sim[i]
    chunk[, full_scan := chunk_scan]
    first_mz <- mz_vals[si]
    best_win <- which.min(abs(first_mz - ws_one))
    chunk[, sim_window := sim_window_names[best_win]]
    
    # Increment counter for this (full_scan, sim_window), assign next ID
    replicate_scan_counter[chunk_scan, best_win] <-
      replicate_scan_counter[chunk_scan, best_win] + 1L
    chunk[, replicate_scan := replicate_scan_counter[chunk_scan, best_win]]
    
    dat_by_windows[[i]] <- chunk
  }
  data.table::rbindlist(dat_by_windows, fill = TRUE)
}

#' Compute overlap region boundaries
#'
#' Returns a data.table of m/z start/end pairs defining the overlap zones
#' between adjacent instrument windows. Supports non-uniform full_scan widths.
#'
#' @param mz_starts Numeric vector: starting m/z of each acquired window
#'   (same as passed to \code{\link{spectrum_to_windows}}).
#' @param scan_widths Numeric vector: width in Da of each window, same length
#'   as \code{mz_starts}.
#' @return A data.table with columns \code{start} and \code{end}.
#' @export
compute_overlap_boundaries <- function(mz_starts, scan_widths) {
  if (length(mz_starts) != length(scan_widths)) {
    stop("mz_starts and scan_widths must have the same length")
  }
  if (length(mz_starts) == 0L) {
    return(data.table::data.table(start = numeric(0), end = numeric(0)))
  }

  mz_ends <- mz_starts + scan_widths

  # Extract unique windows for one full scan
  win_sigs <- paste(mz_starts, scan_widths, sep = "_")
  unique_sigs <- unique(win_sigs)
  n_windows <- length(unique_sigs)

  # Use the first scan's layout
  ws_one <- mz_starts[seq_len(n_windows)]
  we_one <- mz_ends[seq_len(n_windows)]

  if (n_windows < 2L) {
    return(data.table::data.table(start = numeric(0), end = numeric(0)))
  }

  # Sort by start m/z to handle any ordering

  ord <- order(ws_one)
  ws_sorted <- ws_one[ord]
  we_sorted <- we_one[ord]

  # Overlap between consecutive windows i and i+1:
  # starts where window i+1 begins, ends where window i ends
  overlap_starts <- ws_sorted[-1]
  overlap_ends <- we_sorted[-length(we_sorted)]

  # Only valid if start < end (i.e., there IS an overlap)
  valid <- overlap_starts < overlap_ends
  data.table::data.table(
    start = overlap_starts[valid],
    end = overlap_ends[valid]
  )
}
