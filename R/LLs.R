#' Negative log-likelihood for power model
#'
#' Computes the negative Bernoulli log-likelihood of the significance
#' decisions \code{y} under \code{\link{power_fun}}, given the optimization
#' parameters \code{phi}. Used internally by \code{\link{fit_model}}.
#'
#' @param phi Numeric vector of length 3 or 4 (optimization scale, see
#'   \code{\link{stabilityTransformation}}). Length 4 includes the
#'   finite-sample parameter \code{beta3}.
#' @param y Integer 0/1 vector of significance decisions.
#' @param m1 Numeric vector; number of subjects.
#' @param m2 Numeric vector; number of items.
#' @param alpha Significance level (default 0.05).
#' @param test Character; \code{"onesided"} (default) or \code{"twosided"}.
#' @param parameterization Character; \code{"natural"} (default) or
#'   \code{"ratio"}, see \code{\link{power_fun}}.
#' @param transform Logical; if \code{TRUE} (default), \code{phi[1:3]} are on
#'   the log scale.
#'
#' @return Scalar negative log-likelihood.
#' @export
negLL <- function(phi, y, m1, m2, alpha = 0.05, test = "onesided",
                  parameterization = "natural",
                  transform = TRUE) {
  pars <- stabilityTransformation(phi, transform = transform)
  P <- power_fun(m1 = m1, m2 = m2,
                 beta0 = pars$beta0, beta1 = pars$beta1, beta2 = pars$beta2,
                 alpha = alpha, test = test, parameterization = parameterization,
                 beta3 = pars$beta3)
  # numeric stability
  P <- pmin(pmax(P, 1e-12), 1 - 1e-12)
  -sum(dbinom(y, 1, P, log = TRUE))
}

#' Stability transformation for optimization parameters
#'
#' Maps the optimization parameters \code{phi} to the model parameters of
#' \code{\link{power_fun}}. \code{beta3} (if present) is always kept on its
#' original scale: it is estimated with the box constraint
#' \eqn{\beta_3 \ge 0}, because a log-transformation could never reach
#' \eqn{\beta_3 = 0}, the null hypothesis of the boundary test in
#' \code{\link{anova.power_model}} (Self & Liang, 1987, Case 5).
#'
#' @param phi Numeric vector of length 3 or 4.
#' @param transform Logical. If \code{TRUE}: \code{beta0 = -exp(phi1)},
#'   \code{beta1 = exp(phi2)}, \code{beta2 = exp(phi3)}. If \code{FALSE}:
#'   \code{beta0 = -phi1}, \code{beta1 = phi2}, \code{beta2 = phi3}.
#'   In both cases \code{beta3 = phi4} (and \code{0} if \code{length(phi) == 3}).
#' @return \code{list(beta0, beta1, beta2, beta3)}.
#' @references
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. \emph{Journal of the American Statistical Association, 82}(398),
#' 605-610. \url{https://www.jstor.org/stable/2289471}
#' @export
stabilityTransformation <- function(phi, transform = TRUE) {
  stopifnot(length(phi) >= 3)
  beta3 <- if (length(phi) >= 4) phi[4] else 0
  if (!transform) {
    return(list(beta0 = -phi[1], beta1 = phi[2], beta2 = phi[3], beta3 = beta3))
  } else {
    return(list(beta0 = -exp(phi[1]), beta1 = exp(phi[2]), beta2 = exp(phi[3]),
                beta3 = beta3))
  }
}
