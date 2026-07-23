#' Simulate binary outcomes under power model
#'
#' @param M1M2_grid Data frame with columns \code{m1} and \code{m2}.
#' @param beta0_true True intercept (threshold) parameter.
#' @param beta1_true True slope parameter for first variance component.
#' @param beta2_true True slope parameter for second variance component.
#' @param alpha Significance level (default 0.05).
#' @param seed Random seed for reproducibility.
#' @param test Character; \code{"onesided"} (default) or \code{"twosided"}.
#' @param parameterization Character; \code{"natural"} (default).
#' @return Data frame with simulated \code{y} and true power.
#' @export
sim_data <- function(M1M2_grid, beta0_true, beta1_true, beta2_true,
                     alpha = 0.05, seed = NULL, test = "onesided",
                     parameterization = "natural") {
  if (!is.null(seed)) set.seed(seed)
  m1 <- M1M2_grid$m1
  m2 <- M1M2_grid$m2
  N  <- nrow(M1M2_grid)
  P <- power_fun(m1, m2, beta0_true, beta1_true, beta2_true,
                 alpha = alpha, test = test,
                 parameterization = parameterization)
  y <- rbinom(N, size = 1, prob = P)
  data.frame(y = y, m1 = m1, m2 = m2, power_true = P)
}
