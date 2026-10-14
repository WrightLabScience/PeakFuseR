#' Maximum likelihood estimate of the mean of a left-censored normal sample
#'
#' A feature is measured in \code{n} injections but detected in only \code{k} of
#' them, because the peak caller reports nothing below its SNR threshold.
#' Averaging the \code{k} detected values overestimates the true mean, since
#' every draw that fell short was discarded before it could be averaged. This
#' returns the mean that maximizes the censored normal log-likelihood instead,
#' together with a confidence interval.
#'
#'
#' @section The likelihood:
#' For a candidate mean \code{mu}, ask how probable the observed data is. Each
#' detected value contributes a normal density; each non-detection contributes 
#' the probability of landing below the
#' censoring point \code{c}. Multiplying and taking logs,
#' \deqn{\log L(\mu) = \sum_{detected} \log \phi(x_i; \mu, \sigma) +
#'       (n - k) \log \Phi((c - \mu) / \sigma).}
#' Two forces act on \code{mu}. The first term pulls it toward the mean of the
#' detected values -- fit what was actually seen. The second pulls it down: the
#' more injections came back empty, the lower \code{mu} must be for that many
#' misses to be plausible. The estimate is where the two balance, so identical
#' detected values imply very different means depending on how many injections
#' missed them.
#'
#' @section Relation to fit_truncated_normal:
#' This is the censored counterpart of \code{\link{fit_truncated_normal}}, which
#' Step 1 uses for the same reason -- both undo the bias a detection threshold
#' introduces. Censoring is the easier of the two: here the number of missed
#' injections is known to be \code{n - k}, whereas under truncation it is not, so
#' no normalizing constant is needed and the likelihood is shorter.
#'
#' @section Choosing sigma:
#' \code{sigma} is a declared parameter, not something the pipeline estimates.
#' Nothing in Step 2 or Step 3 fits a log SNR SD -- the only variance parameter
#' there is \code{model_coef_mz}, which describes m/z, not log SNR.
#' Measuring the within-feature SD across replicates
#' requires features detected in every replicate, and that is exactly the
#' subpopulation in which no censoring occurred.
#'
#' @section Cases needing no optimizer:
#' When \code{k == n} nothing was censored and the ordinary sample mean is the
#' MLE, with standard error \code{sigma / sqrt(n)}. When \code{k == 0} the
#' likelihood has no interior maximum -- lowering \code{mu} always improves the
#' fit -- so the estimate is \code{-Inf} and only the upper confidence bound
#' carries information: the largest mean that could still plausibly produce
#' \code{n} straight non-detections.
#'
#' @param k Integer vector: injections the feature was detected in.
#' @param xbar Numeric vector: mean of the detected values (ignored where
#'   \code{k == 0}).
#' @param n Integer: injections attempted (scalar, or a vector matching \code{k}).
#' @param sigma Numeric scalar: declared within-feature SD. See "Choosing sigma".
#' @param censor Numeric scalar: the value below which a peak is not reported.
#'   Default 0, i.e. log SNR of a signal-to-noise ratio of 1.
#' @param conf Numeric scalar: confidence level for the interval. Default 0.95.
#' @return A list of numeric vectors \code{mu}, \code{se}, \code{lower},
#'   \code{upper}, each the length of \code{k}.
#' @seealso \code{\link{fit_truncated_normal}}
#' @export
fit_censored_normal <- function(k, xbar, n, sigma, censor = 0, conf = 0.95) {
  stopifnot(length(sigma) == 1L, sigma > 0, conf > 0, conf < 1)
  k <- as.integer(k)
  n <- as.integer(rep_len(n, length(k)))
  xbar <- rep_len(as.numeric(xbar), length(k))
  if (any(k > n)) stop("k cannot exceed n")
  z <- stats::qnorm(1 - (1 - conf) / 2)

  # How likely the data is, for a candidate mean. A detected value contributes its
  # normal density. A replicate that reported nothing contributes the probability of
  # having fallen below the cut.
  log_likelihood <- function(mu, k, xbar, n) {
    from_detected <- -k * (xbar - mu)^2 / (2 * sigma^2)
    from_missing <- (n - k) * stats::pnorm(censor, mu, sigma, log.p = TRUE)
    from_detected + from_missing
  }

  fit_one <- function(k, xbar, n) {
    # Nothing detected anywhere. Lowering mu always fits better, so there is no best
    # estimate, only an upper bound, i.e the largest mean that could still plausibly
    # have produced n straight non-detections.
    if (k == 0L) {
      largest_plausible <- censor - sigma * stats::qnorm((1 - conf)^(1 / n))
      return(c(mu = -Inf, se = NA_real_, lower = -Inf, upper = largest_plausible))
    }
    # Every replicate detected it, so nothing was censored and this is an ordinary mean.
    if (k == n) {
      se <- sigma / sqrt(n)
      return(c(mu = xbar, se = se, lower = xbar - z * se, upper = xbar + z * se))
    }
    # Partly censored: search for the mean that makes the data most likely. The range
    # is deliberately wide - below it, k detections above the cut are near impossible.
    # Above it, the detected values would be implausibly low.
    search_range <- c(censor - 12 * sigma, xbar + 6 * sigma)
    best <- stats::optimize(log_likelihood, search_range, maximum = TRUE,
                            k = k, xbar = xbar, n = n)
    mu <- best$maximum

    # How sharply the likelihood peaks says how well mu is pinned down: a sharp peak
    # means a small standard error. Curvature is the second derivative and is 
    # negated because the peak curves downward.
    step <- 1e-4
    curvature <- -(log_likelihood(mu + step, k, xbar, n) - 2 * best$objective +
                     log_likelihood(mu - step, k, xbar, n)) / step^2
    se <- if (curvature > 0) 1 / sqrt(curvature) else NA_real_

    c(mu = mu, se = se, lower = mu - z * se, upper = mu + z * se)
  }

  # 4 rows (mu, se, lower, upper) x one column per feature; unname so callers get
  # plain numeric vectors rather than ones carrying the row labels.
  each <- mapply(fit_one, k, xbar, n)
  list(mu = unname(each["mu", ]), se = unname(each["se", ]),
       lower = unname(each["lower", ]), upper = unname(each["upper", ]))
}

#' Estimate the shared within-feature SD from censored replicate data
#'
#' Fits one \code{sigma} across many features by maximum likelihood, with each feature's
#' own mean profiled out as a nuisance parameter. Unlike the SD of features detected in
#' every replicate, this uses the partially detected features as well, so the estimate is
#' not conditioned on the absence of the censoring it describes.
#'
#' For a candidate \code{sigma}, each feature's mean is set to its censored MLE
#' (\code{\link{fit_censored_normal}}) and the log-likelihoods are summed. The
#' \code{sigma} maximising that total is returned. Three numbers per feature are enough,
#' since \code{sum((x_i - mu)^2) = ss + k * (xbar - mu)^2} separates the within-feature
#' spread from the part that moves with the mean. Features detected in no replicate are
#' dropped, their mean being unbounded below.
#'
#' Fitting a mean per feature alongside one shared \code{sigma} biases the estimate
#' downward, for the same reason the sample variance divides by \code{n - 1}. Without
#' censoring the shortfall is exactly \code{sqrt(sum(k) / sum(k - 1))} and that factor is
#' applied. Under censoring it is only a first-order correction, so assume some downward
#' bias remains.
#'
#' The estimate describes whatever was fed in. Given the per-replicate values
#' \code{join_replicates} stores, that is a sum of log SNR over every peak the cluster
#' caught in that replicate, which is inflated where the peak count varies between
#' replicates. It is the same scale the feature matrix is built on.
#'
#' @param k Integer vector: replicates each feature was detected in.
#' @param xbar Numeric vector: mean of each feature's detected values.
#' @param ss Numeric vector: within-feature sum of squared deviations from
#'   \code{xbar}, i.e. \code{sum((x_i - xbar)^2)}. Zero where \code{k < 2}.
#' @param n Integer: replicates attempted (scalar, or a vector matching \code{k}).
#' @param censor Numeric scalar: the value below which a peak is not reported.
#' @param interval Numeric length-2: range of \code{sigma} to search.
#' @param max_features Integer: cap on features used; a random subsample is taken
#'   above it, since the estimate stabilizes long before the full set.
#' @return Numeric scalar, or \code{NA_real_} if fewer than 20 usable features.
#' @seealso \code{\link{fit_censored_normal}}
#' @export
estimate_censored_sigma <- function(k, xbar, ss, n, censor = 0,
                                    interval = c(0.02, 5), max_features = 5000L) {
  k <- as.integer(k)
  n <- as.integer(rep_len(n, length(k)))
  xbar <- rep_len(as.numeric(xbar), length(k))
  ss <- rep_len(as.numeric(ss), length(k))

  use <- which(k > 0L & is.finite(xbar))
  if (length(use) < 20L) return(NA_real_)
  if (length(use) > max_features) use <- sample(use, max_features)
  k <- k[use]; n <- n[use]; xbar <- xbar[use]; ss <- ss[use]

  # Total negative log-likelihood at this sigma, each feature's mean profiled out.
  total_nll <- function(sigma) {
    mu <- fit_censored_normal(k, xbar, n, sigma = sigma, censor = censor)$mu
    full <- k == n
    # k == n leaves nothing censored, so only the density term applies
    ll <- -k * log(sigma) - (ss + k * (xbar - mu)^2) / (2 * sigma^2)
    tail_term <- ifelse(full, 0,
                        (n - k) * stats::pnorm(censor, mu, sigma, log.p = TRUE))
    -sum(ll + tail_term)
  }

  sigma_hat <- stats::optimize(total_nll, interval)$minimum
  # Undo the downward bias from fitting one mean per feature (see Details).
  df <- sum(k)
  if (sum(k - 1L) <= 0L) return(sigma_hat)
  sigma_hat * sqrt(df / sum(k - 1L))
}
