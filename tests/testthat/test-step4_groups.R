# The group finders are given spectra built to contain exactly one of each group, with the
# other features placed far enough away that nothing can be linked by accident.

C13 <- 1.0033548

# one isotope envelope, one polymer series, and filler that joins neither
synthetic <- function() {
  envelope <- 300.1 + C13 * 0:3
  chain <- 500.2 + 44.026215 * 0:9
  filler <- c(120.37, 175.61, 233.08, 411.93, 733.44, 921.77)
  mz <- sort(c(envelope, chain, filler))
  lnsnr <- rep(1, length(mz))
  lnsnr[match(envelope, mz)] <- c(6, 3, 1.5, 0.7)   # isotopes fall away from the parent
  lnsnr[match(chain, mz)] <- 4
  list(mz = mz, lnsnr = lnsnr, envelope = match(envelope, mz), chain = match(chain, mz))
}

test_that("an isotope envelope is found, monoisotopic peak first", {
  s <- synthetic()
  env <- find_isotope_envelopes(s$mz, s$lnsnr, min_length = 3)
  expect_length(env, 1L)
  expect_equal(as.integer(env[[1]]), s$envelope)   # the vector also carries its charge
  expect_equal(attr(env[[1]], "charge"), 1L)
  expect_equal(s$mz[env[[1]][1]], min(s$mz[s$envelope]))
})

test_that("the envelope stops where the intensity stops falling", {
  s <- synthetic()
  s$lnsnr[s$envelope[2]] <- 9          # M+1 brighter than M, so M cannot be its parent
  env <- find_isotope_envelopes(s$mz, s$lnsnr, min_length = 3)
  expect_length(env, 1L)
  expect_false(s$envelope[1] %in% env[[1]])   # M is left out
  expect_equal(env[[1]][1], s$envelope[2])    # and the run starts at the peak that is now brightest
})

test_that("a parent too far down the abundance list starts no envelope", {
  s <- synthetic()
  s$lnsnr[s$chain] <- 8                # the series now outranks the envelope parent
  expect_length(find_isotope_envelopes(s$mz, s$lnsnr, min_length = 3), 1L)
  expect_length(find_isotope_envelopes(s$mz, s$lnsnr, min_length = 3,
                                       min_abundance_rank = 1L), 0L)
})

test_that("a polymer series is found and its 13C copy is not counted twice", {
  s <- synthetic()
  expect_equal(find_polymer_chains(s$mz, 44.026215, min_length = 8)[[1]], s$chain)

  # the same series one 13C step up, as the isotopes of the first would appear
  copy <- s$mz[s$chain] + C13
  both <- sort(c(s$mz, copy))
  chains <- find_polymer_chains(both, 44.026215, min_length = 8)
  expect_length(chains, 1L)
  expect_equal(min(both[chains[[1]]]), min(s$mz[s$chain]))
})

test_that("a chain shorter than min_length is not a series", {
  s <- synthetic()
  expect_length(find_polymer_chains(s$mz, 44.026215, min_length = 12), 0L)
})

test_that("an adduct group needs both forms to carry an envelope", {
  s <- synthetic()
  na_gap <- 22.989218 - 1.00727646
  sodiated <- s$mz[s$envelope] + na_gap          # the same compound, sodium instead of H
  mz <- sort(c(s$mz, sodiated))
  lnsnr <- rep(1, length(mz))
  lnsnr[match(s$mz[s$envelope], mz)] <- c(6, 3, 1.5, 0.7)
  lnsnr[match(sodiated, mz)] <- c(5, 2.5, 1.2, 0.6)
  lnsnr[match(s$mz[s$chain], mz)] <- 4
  env <- find_isotope_envelopes(mz, lnsnr, min_length = 3)
  grp <- find_adduct_groups(mz, env, c("[M+Na]" = 22.989218))
  expect_length(grp, 1L)
  expect_equal(mz[grp[[1]]], c(min(s$mz[s$envelope]), min(sodiated)))

  # strip the sodiated envelope and the pair is only a mass coincidence
  expect_length(find_adduct_groups(mz, env[1], c("[M+Na]" = 22.989218)), 0L)
})

test_that("collapse keeps the representative and counts a shared feature once", {
  keep <- rep(TRUE, 10)
  expect_equal(which(!collapse_groups(list(1:4), keep)), 2:4)

  # the two groups share feature 4. It is collapsed once, by the first group; what is left
  # of the second group then keeps its own representative rather than folding into the first
  out <- collapse_groups(list(1:4, 4:6), keep)
  expect_equal(which(!out), c(2L, 3L, 4L, 6L))

  # a representative already gone leaves the next survivor in charge
  gone <- keep
  gone[1] <- FALSE
  expect_equal(which(!collapse_groups(list(1:4), gone)), c(1L, 3L, 4L))
})

# Charge is what links the two: the instrument reports m/z, so both the isotope spacing and
# the gap between two adducts are divided by z. The envelope measures it; the adduct search
# has to use it.

test_that("an envelope records the charge its spacing implies", {
  singly <- 300.1 + C13 * 0:3
  doubly <- 700.2 + (C13 / 2) * 0:3
  mz <- sort(c(singly, doubly, c(150.33, 420.77, 905.12)))
  lnsnr <- rep(1, length(mz))
  lnsnr[match(singly, mz)] <- c(6, 3, 1.5, 0.7)
  lnsnr[match(doubly, mz)] <- c(5, 2.5, 1.2, 0.6)
  env <- find_isotope_envelopes(mz, lnsnr, min_length = 3, max_charge = 2)
  charges <- vapply(env, function(g) attr(g, "charge"), integer(1))
  starts <- vapply(env, function(g) mz[g[1]], numeric(1))
  expect_setequal(charges, c(1L, 2L))
  expect_equal(starts[charges == 1L], min(singly))
  expect_equal(starts[charges == 2L], min(doubly))
})

test_that("a doubly charged adduct pair is found at half the singly charged gap", {
  na_gap <- 22.989218 - 1.00727646
  parent <- 700.2 + (C13 / 2) * 0:3          # doubly charged, so 13C steps are halved
  sodiated <- parent + na_gap / 2            # and so is the sodium gap
  mz <- sort(c(parent, sodiated, c(180.41, 511.06)))
  lnsnr <- rep(1, length(mz))
  lnsnr[match(parent, mz)] <- c(6, 3, 1.5, 0.7)
  lnsnr[match(sodiated, mz)] <- c(5, 2.5, 1.2, 0.6)
  env <- find_isotope_envelopes(mz, lnsnr, min_length = 3, max_charge = 2)
  grp <- find_adduct_groups(mz, env, c("[M+Na]" = 22.989218))

  expect_length(grp, 1L)
  expect_equal(mz[grp[[1]]], c(min(parent), min(sodiated)))
  expect_equal(attr(grp[[1]], "charge"), 2L)

  # and the default is singly charged, so this envelope is not found at all
  expect_length(find_isotope_envelopes(mz, lnsnr, min_length = 3), 0L)

  # the singly charged gap is the wrong distance at this charge, so nothing is found there
  wrong <- find_adduct_groups(mz, lapply(env, function(g) { attr(g, "charge") <- 1L; g }),
                              c("[M+Na]" = 22.989218))
  expect_length(wrong, 0L)
})

test_that("a group goes entirely when the background claims any member", {
  keep <- rep(TRUE, 10)
  keep[3] <- FALSE                      # one member rejected by the filter
  expect_equal(which(drop_incomplete_groups(list(1:4), keep)), 5:10)

  # a group the filter left alone is untouched
  expect_equal(drop_incomplete_groups(list(6:8), keep), keep)

  # and it cascades: two groups sharing a rejected member both go
  expect_equal(which(drop_incomplete_groups(list(1:4, 3:6), keep)), 7:10)
})
