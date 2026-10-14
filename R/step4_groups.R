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

`%||%` <- function(x, y) if (is.null(x)) y else x

##############################
# The search every group kind is built on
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
# The three group kinds
##############################

#' Isotope envelopes, with the charge each implies
#'
#' A compound appears as M, M+1, M+2 and so on, each step one 13C heavier and weaker than
#' the last. In m/z the step is \code{1.0033548 / z}, so searching one charge at a time and
#' keeping whichever gives the longer envelope is also what assigns the charge.
#'
#' \code{min_abundance_rank} caps how far down the intensity list a parent may sit, and
#' defaults to no cap. A chance model makes shallow parents look far safer than deep ones,
#' but it assumes the two links in a run are independent and they are not, so it overstates
#' the case. The model-free check disagrees with it: mass errors inside accepted envelopes
#' are flat across the window at every depth, which is what coincidence looks like, whereas
#' the polymer chains under the same test are clearly peaked. Neither result is trustworthy
#' here, because master m/z is a centroid over every well and the difference between two
#' centroids is nearly as wide as the tolerance itself. Until that is settled by a tighter
#' tolerance or by searching single spectra, no depth is demonstrably better than another.
#'
#' @param mz Numeric vector: feature m/z, ascending.
#' @param lnsnr Numeric vector: a per-feature intensity, used for the weaker-than-parent
#'   rule and for ranking parents.
#' @param ppm Numeric: matching tolerance. Default 1; at 3 the errors inside long runs are
#'   flat across the window, which is what coincidence looks like.
#' @param min_length Integer: shortest envelope kept. Default 3.
#' @param max_charge Integer: highest charge searched. Default 1. Direct infusion of small
#'   molecules gives singly charged ions almost exclusively, and the charge mix is a useful
#'   check on whether the search is working: on AED at 1 ppm, searching to z = 3 returns
#'   4,675, 3,682 and 3,361 envelopes at z = 1, 2 and 3, which is not what real ionisation
#'   looks like and says the extra charges are mostly finding coincidences.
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
#' fixed step. Length is the proof: with a per-step match rate of 0.2 at 1 ppm, a run of
#' eight arises by chance about three times in this matrix against the 56 observed.
#'
#' A series is found twice, once for the monoisotopic peaks and again for their 13C copies,
#' so a chain starting one 13C step above another is dropped as the duplicate it is.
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
#' Requiring each form to carry its own envelope is what separates a group from a bare mass
#' coincidence, which on this matrix runs at 1.9x against 7.7x with the envelope demanded.
#' Both forms must share a charge, since they are the same molecule read at the same z.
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
#' than judging each feature alone, which is the point: a weak member on its own may clear
#' the bar that its stronger sibling failed.
#'
#' It is deliberately aggressive. A group only has to lose one member to be removed
#' entirely, so the chance of removal climbs with group size: on AED, 42.8 percent of
#' envelope members fail the filter, and only 2,485 of 11,718 envelopes come through
#' untouched. Use it where a group is more trustworthy than a feature.
#'
#' @param groups List of integer vectors.
#' @param keep Logical vector: which features the background filter kept.
#' @return \code{keep}, with every member of an affected group set FALSE.
#' @export
drop_incomplete_groups <- function(groups, keep) {
  for (g in groups) if (any(!keep[g])) keep[g] <- FALSE
  keep
}
