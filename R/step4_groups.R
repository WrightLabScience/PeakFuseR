##############################
# Feature groups: isotopes, adducts and polymers
##############################
# One compound reaches the matrix as several features. Its carbons come in two masses, so
# it appears as an envelope; it picks up different ions, so it appears at several adducts;
# and a polymer appears once per repeat unit. Each of those is a run of features a fixed
# mass apart, so all three are found with the same search and differ only in the step taken
# and in what counts as proof.
#
# Nothing here removes a feature. The finders return groups, collapse_groups() turns them
# into a keep mask, and filter_feature_matrix() applies it once.

C13_STEP <- 1.0033548           # 13C minus 12C
PROTON <- 1.00727646


##############################
# The search for every group
##############################
# the feature sitting one step higher in mass, or NA where nothing is close enough.
# weaker_only enforces the intensity drop an isotope must show.
nearest_within <- function(mz, step, ppm, lnsnr = NULL, weaker_only = FALSE) {
  target <- mz + step
  j <- findInterval(target, mz)
  below <- pmax(j, 1L)
  above <- pmin(j + 1L, length(mz))
  ppm_below <- abs(target - mz[below]) / target * 1e6
  ppm_above <- abs(target - mz[above]) / target * 1e6
  hit <- ifelse(ppm_below <= ppm_above, below, above)
  ok <- pmin(ppm_below, ppm_above) <= ppm & hit != seq_along(mz)
  if (weaker_only) ok <- ok & lnsnr[hit] < lnsnr
  ifelse(ok, hit, NA_integer_)
}

# every maximal run of linked features reaching min_length, lowest m/z first.
# mz is sorted, so a link always points at a higher index and one reverse pass suffices.
chain_groups <- function(link, min_length) {
  n <- length(link)
  len <- integer(n)
  for (i in rev(seq_len(n))) len[i] <- if (is.na(link[i])) 1L else 1L + len[link[i]]
  starts <- which(is.na(match(seq_len(n), link)) & len >= min_length)
  lapply(starts, function(s) {
    run <- s
    while (!is.na(link[run[length(run)]])) run <- c(run, link[run[length(run)]])
    run
  })
}

##############################
# The three group types
##############################

#' Isotope envelopes, with the charge each implies
#'
#' A compound appears as M, M+1, M+2 and so on, each step one 13C heavier and weaker than
#' the last. In m/z the step is \code{1.0033548 / z}, so searching one charge at a time and
#' keeping whichever gives the longer envelope is also what assigns the charge.
#'
#' \code{min_abundance_rank} caps how far down in intensity a parent may be, and
#' defaults to no cap.
#'
#' @param mz Numeric vector: feature m/z, ascending.
#' @param lnsnr Numeric vector: a per-feature intensity, used for the weaker-than-parent
#'   rule and for ranking parents.
#' @param ppm Numeric: matching tolerance. Default 1.
#' @param min_length Integer: shortest envelope kept. Default 3.
#' @param max_charge Integer: highest charge searched. Default 1.
#' @param min_abundance_rank Numeric: a parent must rank this high by \code{lnsnr}.
#'   Default \code{Inf}, letting any feature start an envelope.
#' @return List of integer vectors, monoisotopic peak first, each carrying a
#'   \code{"charge"} attribute holding the z its spacing implies. Each feature appears once.
#' @export
find_isotope_envelopes <- function(mz, lnsnr, ppm = 1, min_length = 3, max_charge = 1,
                                   min_abundance_rank = Inf) {
  stopifnot(!is.unsorted(mz), length(mz) == length(lnsnr))
  abundant <- if (is.infinite(min_abundance_rank)) rep(TRUE, length(mz))
              else rank(-lnsnr, ties.method = "first") <= min_abundance_rank
  claimed <- rep(FALSE, length(mz))
  out <- list()
  # lower charges first: a doubly charged reading of a singly charged envelope is the
  # weaker explanation, so the first claim on a feature wins
  for (z in seq_len(max_charge)) {
    link <- nearest_within(mz, C13_STEP / z, ppm, lnsnr, weaker_only = TRUE)
    for (g in chain_groups(link, min_length)) {
      if (abundant[g[1]] && !any(claimed[g])) {
        claimed[g] <- TRUE
        attr(g, "charge") <- z
        out[[length(out) + 1L]] <- g
      }
    }
  }
  out
}

#' Polymer series
#'
#' A polymer differs from its neighbour by one repeat unit, so it forms a long run at a
#' fixed step. A series is found twice, once for the monoisotopic peaks and again for their 13C copies,
#' so a chain starting one 13C step above another is dropped as a duplicate.
#'
#' @param mz Numeric vector: feature m/z, ascending.
#' @param repeat_mass Numeric: the repeating unit, e.g. 44.026215 for C2H4O.
#' @param ppm Numeric: matching tolerance. Default 1.
#' @param min_length Integer: shortest chain kept. Default 8.
#' @return List of integer vectors, lowest m/z first.
#' @export
find_polymer_chains <- function(mz, repeat_mass, ppm = 1, min_length = 8) {
  stopifnot(!is.unsorted(mz))
  chains <- chain_groups(nearest_within(mz, repeat_mass, ppm), min_length)
  if (length(chains) < 2) return(chains)
  starts <- mz[vapply(chains, `[`, integer(1), 1L)]
  is_copy <- vapply(starts, function(s)
    any(abs(starts - (s - C13_STEP)) / s * 1e6 <= ppm), logical(1))
  chains[!is_copy]
}

#' Adduct groups, from the neutral mass each envelope implies
#'
#' The same molecule carrying a different ion sits at a different m/z, so subtracting the
#' ion mass should bring every form back to one neutral mass. Doing that needs the charge,
#' because the instrument reports m/z: swapping H for Na moves a singly charged ion by
#' 21.98194 but a doubly charged one by half that. The charge comes from the isotope
#' envelope, whose spacing is \code{1.0033548 / z}, which is why this must run after
#' \code{\link{find_isotope_envelopes}} rather than beside it.
#'
#' @param mz Numeric vector: feature m/z, ascending.
#' @param envelopes List: output of \code{\link{find_isotope_envelopes}}, carrying the
#'   \code{"charge"} attribute that function records.
#' @param adduct_masses Named numeric: ion masses, e.g. \code{c("[M+Na]" = 22.989218)}.
#'   The parent is taken to be the protonated form.
#' @param ppm Numeric: matching tolerance. Default 1.
#' @return List of integer vectors, the protonated form first, each carrying the
#'   \code{"charge"} attribute of the envelopes it was built from.
#' @export
find_adduct_groups <- function(mz, envelopes, adduct_masses, ppm = 1) {
  if (!length(envelopes)) return(list())
  head_of <- vapply(envelopes, `[`, integer(1), 1L)   # monoisotopic peak of each envelope
  charge <- vapply(envelopes, function(g) as.integer(attr(g, "charge") %||% 1L), integer(1))
  head_charge <- rep(NA_integer_, length(mz))
  head_charge[head_of] <- charge
  out <- list()
  for (nm in names(adduct_masses)) {
    for (z in sort(unique(charge))) {
      partner <- nearest_within(mz, (adduct_masses[[nm]] - PROTON) / z, ppm)
      for (i in head_of[charge == z]) {
        j <- partner[i]
        # the partner must head an envelope of its own, read at the same charge
        if (!is.na(j) && !is.na(head_charge[j]) && head_charge[j] == z) {
          g <- c(i, j)
          attr(g, "charge") <- z
          out[[length(out) + 1L]] <- g
        }
      }
    }
  }
  out
}

##############################
# Turning groups into a keep mask
##############################

#' Keep one feature per group
#'
#' Every group loses all but its first surviving member: the monoisotopic peak of an
#' envelope, the protonated form of an adduct group, the smallest unit of a polymer series.
#' Members already dropped are passed over, so a feature belonging to two groups is removed
#' once rather than counted twice.
#'
#' @param groups List of integer vectors, representative first.
#' @param keep Logical vector: which features are still in the matrix.
#' @return \code{keep}, with the collapsed members set FALSE.
#' @export
collapse_groups <- function(groups, keep) {
  for (g in groups) {
    alive <- g[keep[g]]
    if (length(alive) > 1L) keep[alive[-1]] <- FALSE
  }
  keep
}

#' Remove a whole group when the background claims any of its members
#'
#' A group is one compound read several times over, so if the background filter finds any
#' member indistinguishable from the medium, the argument is that every member is medium
#' too and the whole group should go. This pools the blank evidence across the group rather
#' than judging each feature alone.
#'
#' @param groups List of integer vectors.
#' @param keep Logical vector: which features the background filter kept.
#' @return \code{keep}, with every member of an affected group set FALSE.
#' @export
drop_incomplete_groups <- function(groups, keep) {
  for (g in groups) if (any(!keep[g])) keep[g] <- FALSE
  keep
}
