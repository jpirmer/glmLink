#' Power function for fixed effects in crossed (subject x item) designs
#'
#' Computes the asymptotic power of a Wald \eqn{z}-test of a fixed effect in a
#' design with crossed random factors (e.g., subjects and items). Power is
#' modeled as a probit function of the noncentrality parameter
#' \eqn{|\vartheta|/\mathrm{SE}(\hat\vartheta)}, following the model-implied
#' simulation-based power estimation (MSPE) approach of Irmer et al. (2024,
#' Eqs. 5-6). In crossed designs the inverse squared noncentrality is a sum of
#' a subject term, an item term and, in finite samples, a residual term
#' (Westfall et al., 2014, p. 2026; Jiang et al., 2026, Sec. 4.1):
#'
#' \deqn{\mathrm{ncp}^{-2} \propto \frac{V_{sub}}{m_1} + \frac{V_{item}}{m_2} + \frac{V_{res}}{m_1 m_2}.}
#'
#' The last (finite-sample) term is of lower order and vanishes from the
#' leading-term asymptotics (Jiang et al., 2026, Result 3.1). It is switched
#' off by \code{beta3 = 0} (default), which gives the two-term model.
#'
#' Two equivalent parameterizations are available:
#' \describe{
#'   \item{\code{"natural"}}{\eqn{\mathrm{ncp} = (\beta_1/m_1 + \beta_2/m_2 + \beta_3/(m_1 m_2))^{-1/2}}.
#'     \eqn{\beta_1, \beta_2, \beta_3} are the subject, item, and residual
#'     variance contributions divided by the squared effect. For the fully
#'     crossed LMM of Westfall et al. (2014, p. 2026) with standardized effect
#'     \eqn{d}: \eqn{\beta_1 = 4V_{P\times C}/d^2},
#'     \eqn{\beta_2 = 4V_{S\times C}/d^2}, \eqn{\beta_3 = 2V_E/d^2}.}
#'   \item{\code{"ratio"}}{\eqn{\mathrm{ncp} = \beta_1 (\beta_2/m_1 + 1/m_2 + \beta_3/(m_1 m_2))^{-1/2}}.
#'     \eqn{\beta_1} is the effect relative to the item contribution,
#'     \eqn{\beta_2} the ratio of subject to item contribution, and
#'     \eqn{\beta_3} the ratio of residual to item contribution (in Westfall
#'     et al., 2014: \eqn{\beta_1 = d/(2\sqrt{V_{S\times C}})},
#'     \eqn{\beta_2 = V_{P\times C}/V_{S\times C}},
#'     \eqn{\beta_3 = V_E/(2V_{S\times C})}).}
#' }
#' The two forms are linked by \eqn{\beta_1^{nat} = \beta_2^{rat}/(\beta_1^{rat})^2},
#' \eqn{\beta_2^{nat} = 1/(\beta_1^{rat})^2} and
#' \eqn{\beta_3^{nat} = \beta_3^{rat}/(\beta_1^{rat})^2}.
#'
#' For fixed \eqn{m_2} and \eqn{m_1 \to \infty}, power converges to
#' \eqn{\Phi(\beta_0 + \beta_2^{-1/2}\sqrt{m_2})} (natural) resp.
#' \eqn{\Phi(\beta_0 + \beta_1\sqrt{m_2})} (ratio), i.e., the maximum
#' attainable power of Westfall et al. (2014, p. 2032). If both sample sizes grow
#' proportionally, the noncentrality grows like \eqn{\sqrt{m_1 + m_2}}, which is
#' the rate of Jiang (2025, Theorem 1).
#'
#' @param m1 Numeric vector. Number of subjects (participants).
#' @param m2 Numeric vector. Number of items (stimuli).
#' @param beta0 Intercept on the probit scale. Asymptotically the negative
#'   critical value, \eqn{-q(1-\alpha)} for a one-sided test (e.g., -1.645).
#' @param beta1 First slope parameter; subject contribution (\code{"natural"})
#'   or scaled effect (\code{"ratio"}).
#' @param beta2 Second slope parameter; item contribution (\code{"natural"})
#'   or subject-to-item ratio (\code{"ratio"}).
#' @param alpha Significance level. Not used in the computation (the critical
#'   value enters via \code{beta0}); kept for interface consistency.
#' @param test \code{"onesided"} (default) or \code{"twosided"}. The two-sided
#'   version is the Wald variant of Irmer et al. (2024, Eq. B2).
#' @param parameterization \code{"natural"} (default) or \code{"ratio"}, see
#'   Details.
#' @param beta3 Non-negative finite-sample (residual) parameter. Default
#'   \code{0} gives the two-term model.
#' @return Numeric vector of power values (probabilities of rejecting the null).
#' @references
#' Irmer, J. P., Klein, A. G., & Schermelleh-Engel, K. (2024). Model-implied
#' simulation-based power estimation for correctly specified and
#' distributionally misspecified models: Applications to nonlinear and linear
#' structural equation models. \emph{Behavior Research Methods, 56},
#' 8955-8991. \doi{10.3758/s13428-024-02507-z}
#'
#' Jiang, J. (2025). Asymptotic distribution of maximum likelihood estimator
#' in generalized linear mixed models with crossed random effects.
#' \emph{The Annals of Statistics, 53}(3), 1298-1318.
#' \doi{10.1214/25-AOS2504}
#'
#' Jiang, J., Wand, M. P., & Ghosh, S. (2026). Precise asymptotics for linear
#' mixed models with crossed random effects. \emph{Statistical Theory and
#' Related Fields}. \doi{10.1080/24754269.2026.2633805}
#'
#' Westfall, J., Kenny, D. A., & Judd, C. M. (2014). Statistical power and
#' optimal design in experiments in which samples of participants respond to
#' samples of stimuli. \emph{Journal of Experimental Psychology: General,
#' 143}(5), 2020-2045. \doi{10.1037/xge0000014}
#' @examples
#' # two-term model vs. model with finite-sample term
#' power_fun(m1 = 20, m2 = 20, beta0 = -1.645, beta1 = .3, beta2 = .7,
#'           parameterization = "ratio")
#' power_fun(m1 = 20, m2 = 20, beta0 = -1.645, beta1 = .3, beta2 = .7,
#'           parameterization = "ratio", beta3 = 5)
#' @export
power_fun <- function(m1, m2, beta0, beta1, beta2, alpha = 0.05,
                      test = "onesided",
                      parameterization = c("natural", "ratio"),
                      beta3 = 0) {

  parameterization <- match.arg(parameterization)

  # noncentrality parameter |theta| / SE; beta3 = 0 gives the two-term model
  if (parameterization == "ratio") {
    sqrtM1M2 <- beta1 / sqrt(beta2 / m1 + 1 / m2 + beta3 / (m1 * m2))
  } else {
    sqrtM1M2 <- 1 / sqrt(beta1 / m1 + beta2 / m2 + beta3 / (m1 * m2))
  }
  zcrit <- beta0
  if(test == "onesided")
  {
    pnorm(zcrit + sqrtM1M2)
  }else if(test == "twosided"){
    1 - pnorm(-zcrit - sqrtM1M2) + pnorm(zcrit - sqrtM1M2)
  }else{
    stop("Wrong argument to in 'test'!")
  }
}
