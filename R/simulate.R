#' Simulate binary outcomes under power model
#'
#' Draws significance decisions \eqn{y \sim \mathrm{Bernoulli}(P)} with
#' \eqn{P} from \code{\link{power_fun}}. Useful to check the estimation in
#' \code{\link{fit_model}}.
#'
#' @param M1M2_grid Data frame with columns \code{m1} (number of subjects) and
#'   \code{m2} (number of items); one row per simulated decision.
#' @param beta0_true True intercept (threshold) parameter.
#' @param beta1_true True \code{beta1} of \code{\link{power_fun}}.
#' @param beta2_true True \code{beta2} of \code{\link{power_fun}}.
#' @param alpha Significance level (default 0.05).
#' @param seed Random seed for reproducibility.
#' @param test Character; \code{"onesided"} (default) or \code{"twosided"}.
#' @param parameterization Character; \code{"natural"} (default) or
#'   \code{"ratio"}.
#' @param beta3_true True finite-sample parameter \code{beta3} (default 0).
#' @return Data frame with simulated \code{y} and true power.
#' @export
sim_data <- function(M1M2_grid, beta0_true, beta1_true, beta2_true,
                     alpha = 0.05, seed = NULL, test = "onesided",
                     parameterization = "natural",
                     beta3_true = 0) {
  if (!is.null(seed)) set.seed(seed)
  m1 <- M1M2_grid$m1
  m2 <- M1M2_grid$m2
  N  <- nrow(M1M2_grid)
  P <- power_fun(m1, m2, beta0_true, beta1_true, beta2_true,
                 alpha = alpha, test = test,
                 parameterization = parameterization,
                 beta3 = beta3_true)
  y <- rbinom(N, size = 1, prob = P)
  data.frame(y = y, m1 = m1, m2 = m2, power_true = P)
}
