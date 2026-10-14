#' Calculate log-likelihood for diagonal Gaussian mixture
#'
#' Computes the per-point and total log-likelihood of the current GMM state
#' assuming diagonal covariance matrices. Supports both 1D (m/z only) and
#' 2D (m/z + log SNR) modes, detected automatically from \code{ncol(input$spec)}.
#'
#' @param input List from \code{\link{initialize_pars_fast}} or after merges.
#' @param multiplier Numeric vector: scaling factors for variances.
#'   Length 1 for 1D mode, length 2 for 2D mode.
#' @return A list with:
#'   \describe{
#'     \item{total_LL}{Sum of all per-point log-likelihoods.}
#'     \item{LL}{Numeric vector of per-point log-likelihoods.}
#'     \item{distinct_clusters}{Number of unique clusters.}
#'     \item{clusters}{Integer vector of cluster assignments.}
#'   }
#' @export
calculate_likelihood_fast <- function(input, multiplier) {
  spec <- input$spec
  mu <- input$mu
  ndim <- ncol(spec)
  l2p <- log(2 * pi)
  var_x_scaled <- input$sigma_var_x * multiplier[1]
  if (ndim == 1L) {
    ldet <- log(var_x_scaled)
    mdsq <- ((spec[, 1] - mu[, 1])^2) / var_x_scaled
    LL <- -0.5 * (l2p + ldet + mdsq)
  } else {
    var_y_scaled <- input$sigma_var_y * multiplier[2]
    ldet <- log(var_x_scaled * var_y_scaled)
    mdsq <- ((spec[, 1] - mu[, 1])^2) / var_x_scaled +
      ((spec[, 2] - mu[, 2])^2) / var_y_scaled
    LL <- -0.5 * (2 * l2p + ldet + mdsq)
  }
  list(
    total_LL = sum(LL),
    LL = LL,
    distinct_clusters = length(unique(input$clusters)),
    clusters = input$clusters
  )
}


#' Compute AIC, BIC, or AICc
#'
#' Computes the requested information criterion for one or more
#' (loglik, nParams) pairs at a fixed sample size.
#'
#' @param loglik Numeric: log-likelihood value(s).
#' @param nParams Integer: number of free parameters. For the GMM in this
#'   package, this should be \code{2 * k} (two parameters per cluster:
#'   the m/z mean and the SNR mean), not just \code{k}. Mixing weights are
#'   not estimated; variances are fixed by the model coefficients.
#' @param nObs Integer: number of observations.
#' @param metric Character: \code{"AIC"}, \code{"BIC"}, or \code{"AICc"}.
#'   AICc adds the small-sample correction
#'   \code{(2 * nParams * (nParams + 1)) / (nObs - nParams - 1)} on top of
#'   AIC. When \code{nObs - nParams - 1 <= 0}, the correction returns
#'   \code{1e6} as a safe-large penalty so that argmin selection still works.
#'
#'   May instead be a function supplying a custom criterion, which is called as
#'   \code{metric(loglik = , nObs = , nParams = )} and must accept those three
#'   argument names. They are passed by name rather than position so that
#'   transposing \code{nObs} and \code{nParams} cannot silently change which
#'   model is selected. It must return one value per element of \code{loglik},
#'   and smaller must mean better, since callers select by \code{which.min}.
#'   Every function taking \code{metric} accepts one, as the value is passed
#'   through untouched.
#' @return Numeric value(s) of the requested IC.
#' @examples
#' # BIC with a heavier penalty, to select fewer clusters
#' strict <- function(loglik, nObs, nParams) -2 * loglik + 2 * log(nObs) * nParams
#' AIC_BIC(loglik = -100, nParams = 4, nObs = 500, metric = strict)
#' @export
AIC_BIC <- function(loglik, nParams, nObs, metric = "BIC") {
  if (is.function(metric))
    return(metric(loglik = loglik, nObs = nObs, nParams = nParams))
  if (metric == "BIC")  return(-2 * loglik + log(nObs) * nParams)
  if (metric == "AIC")  return(-2 * loglik + 2 * nParams)
  if (metric == "AICc") {
    aic <- -2 * loglik + 2 * nParams
    correction <- ifelse(
      nObs - nParams - 1 > 0,
      (2 * nParams * (nParams + 1)) / (nObs - nParams - 1),
      1e6
    )
    return(aic + correction)
  }
  stop("metric must be \"AIC\", \"BIC\", \"AICc\", or a function; got: ",
       paste(metric, collapse = ", "))
}
