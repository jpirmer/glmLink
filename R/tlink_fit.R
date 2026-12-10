# ==============================================================================
# ---- t-LINK POWER MODELS (t-tests) -------------------------------------------
# ==============================================================================
# Power-curve models for tests whose statistic is t distributed with df(N)
# degrees of freedom, e.g., the t-test of a regression coefficient with
# df = N - k - 1 for k predictors.
#   - tlink_power_fit()     : ML fit of the probit, two shifted central t links
#                             and the noncentral t family
#   - S3 methods            : print, coef, vcov, logLik, nobs, predict, confint
#   - tlink_target_n()      : coarse-to-fine N inversion
#   - FitAndPredict_tlink() : one-step wrapper (same output as
#                             FitAndPredict_glm())
# ------------------------------------------------------------------------------

# parameter names on the estimation scale (gamma is estimated as log(gamma))
.tlink_par_names <- list(
  nct          = "beta1",
  nct_b0       = c("beta0", "beta1"),
  nct_gamma    = c("beta1", "log_gamma"),
  nct_full     = c("beta0", "beta1", "log_gamma"),
  tlink_naive  = c("beta0", "beta1"),
  tlink_offset = c("beta0", "beta1"),
  probit       = c("beta0", "beta1")
)

# accuracy limit of pt() with a noncentrality parameter (see ?TDist)
.tlink_ncp_max <- 37.62

# ---------- internal helpers --------------------------------------------------

#' Internal: degrees of freedom of the t-test at sample sizes N
#'
#' @param df Function of N or a single number (e.g., \code{Inf}).
#' @param N Numeric vector of sample sizes.
#' @return Numeric vector of degrees of freedom (same length as \code{N}).
#' @keywords internal
.tlink_df <- function(df, N) {
  out <- if (is.function(df)) df(N) else rep_len(as.numeric(df), length(N))
  if (length(out) != length(N)) stop("`df(N)` must return one value per N.")
  as.numeric(out)
}

#' Internal: quantile level of the critical value
#' @keywords internal
.tlink_q <- function(alpha, two_sided) if (two_sided) 1 - alpha / 2 else 1 - alpha

#' Internal: model-implied P(sig = 1) and P(sig = 0)
#'
#' Both probabilities are computed directly (not as 1 - p) for numerical
#' accuracy in the tails.
#'
#' @param phi Parameter vector on the estimation scale (order of
#'   \code{.tlink_par_names[[model]]}).
#' @param N Numeric vector of sample sizes.
#' @param df_N Degrees of freedom at \code{N}.
#' @param model Model name.
#' @param alpha Significance level of the t-test.
#' @param two_sided Logical; two-sided test?
#' @return List with \code{p1} and \code{p0}.
#' @keywords internal
.tlink_probs <- function(phi, N, df_N, model, alpha, two_sided) {
  names(phi) <- .tlink_par_names[[model]]
  q <- .tlink_q(alpha, two_sided)

  # probit and shifted central t links: upper rejection region only
  if (model %in% c("probit", "tlink_naive", "tlink_offset")) {
    eta <- phi[["beta0"]] + phi[["beta1"]] * sqrt(N)
    if (model == "probit") {
      return(list(p1 = stats::pnorm(eta),
                  p0 = stats::pnorm(eta, lower.tail = FALSE)))
    }
    # offset: the threshold -z_q is replaced by the df-dependent -t_{q,df}
    if (model == "tlink_offset") {
      eta <- eta - (stats::qt(q, df = df_N) - stats::qnorm(q))
    }
    return(list(p1 = stats::pt(eta, df = df_N),
                p0 = stats::pt(eta, df = df_N, lower.tail = FALSE)))
  }

  # noncentral t family: P(T > gamma * c) [+ P(T < -gamma * c)],
  # T ~ t(df, lambda), lambda = beta0 + beta1 * sqrt(N), c = t_{q,df}
  b0    <- if ("beta0" %in% names(phi)) phi[["beta0"]] else 0
  gamma <- if ("log_gamma" %in% names(phi)) exp(phi[["log_gamma"]]) else 1
  ncp   <- b0 + phi[["beta1"]] * sqrt(N)
  crit  <- gamma * stats::qt(q, df = df_N)
  up    <- stats::pt(crit, df = df_N, ncp = ncp, lower.tail = FALSE)
  if (two_sided) {
    low <- stats::pt(-crit, df = df_N, ncp = ncp)
    list(p1 = up + low, p0 = stats::pt(crit, df = df_N, ncp = ncp) - low)
  } else {
    list(p1 = up, p0 = stats::pt(crit, df = df_N, ncp = ncp))
  }
}

#' Internal: casewise Bernoulli log-likelihood of a t-link model
#' @inheritParams .tlink_probs
#' @param sig Binary 0/1 vector.
#' @keywords internal
.tlink_ll_vec <- function(phi, N, sig, df_N, model, alpha, two_sided) {
  # pt() with ncp warns about precision for extreme trial values inside the
  # optimizer; these warnings are harmless there (accuracy is checked at the
  # final estimates by .tlink_warn_ncp())
  pr <- suppressWarnings(.tlink_probs(phi, N, df_N, model, alpha, two_sided))
  sig * log(pmax(pr$p1, 1e-300)) + (1 - sig) * log(pmax(pr$p0, 1e-300))
}

#' Internal: negative log-likelihood of a t-link model
#' @keywords internal
.tlink_nll <- function(phi, N, sig, df_N, model, alpha, two_sided) {
  -sum(.tlink_ll_vec(phi, N, sig, df_N, model, alpha, two_sided))
}

#' Internal: warn if |ncp| exceeds the accuracy limit of pt()
#' @keywords internal
.tlink_warn_ncp <- function(phi, N, model) {
  if (!startsWith(model, "nct") || anyNA(phi)) return(invisible(NULL))
  names(phi) <- .tlink_par_names[[model]]
  b0  <- if ("beta0" %in% names(phi)) phi[["beta0"]] else 0
  ncp <- b0 + phi[["beta1"]] * sqrt(N)
  if (any(abs(ncp) > .tlink_ncp_max)) {
    warning("|ncp| > 37.62 for some N: pt() with ncp may be inaccurate ",
            "there (see ?TDist).", call. = FALSE)
  }
  invisible(NULL)
}

#' Internal: starting values from the probit fit
#'
#' Uses the df -> Inf limit of the noncentral t family: the probit intercept
#' a corresponds to beta0 - gamma * z_q, so beta0 = a + z_q for gamma = 1.
#' If beta0 is fixed at 0, the difference a + z_q is absorbed into beta1 at
#' the median N.
#' @keywords internal
.tlink_start <- function(sig, Ns, model, alpha, two_sided) {
  z  <- stats::qnorm(.tlink_q(alpha, two_sided))
  ab <- tryCatch(
    suppressWarnings(stats::coef(stats::glm(sig ~ sqrt(Ns),
                                            family = stats::binomial("probit")))),
    error = function(e) c(NA_real_, NA_real_))
  # fallback, e.g., if all decisions are equal
  if (any(!is.finite(ab))) ab <- c(-z, 0.1)
  a <- ab[[1L]]; b <- ab[[2L]]
  b_only <- b + (a + z) / sqrt(stats::median(Ns))
  unname(switch(model,
                probit = , tlink_naive = , tlink_offset = c(a, b),
                nct       = b_only,
                nct_b0    = c(a + z, b),
                nct_gamma = c(b_only, 0),
                nct_full  = c(a + z, b, 0)))
}

#' Internal: box constraints on the estimation scale
#'
#' log(gamma) is restricted to \code{log(gamma_bounds)}. For two-sided
#' noncentral t models the power is symmetric in the sign of lambda, so the
#' sign is fixed by beta1 >= 0.
#' @keywords internal
.tlink_bounds <- function(model, two_sided, gamma_bounds) {
  nm    <- .tlink_par_names[[model]]
  lower <- rep(-Inf, length(nm))
  upper <- rep( Inf, length(nm))
  is_g  <- nm == "log_gamma"
  lower[is_g] <- log(gamma_bounds[1L])
  upper[is_g] <- log(gamma_bounds[2L])
  if (two_sided && startsWith(model, "nct")) lower[nm == "beta1"] <- 0
  list(lower = lower, upper = upper)
}

#' Internal: observed and sandwich covariance on the estimation scale
#'
#' Observed: inverse of the numerical Hessian of the negative
#' log-likelihood. Sandwich: \eqn{H^{-1} (\sum_i s_i s_i^\top) H^{-1}} with
#' casewise scores \eqn{s_i} (White, 1982).
#' @keywords internal
.tlink_vcov <- function(phi, N, sig, df_N, model, alpha, two_sided) {
  nm <- names(phi)
  na <- matrix(NA_real_, length(phi), length(phi), dimnames = list(nm, nm))
  if (anyNA(phi)) return(list(observed = na, sandwich = na))
  H <- numDeriv::hessian(.tlink_nll, phi, N = N, sig = sig, df_N = df_N,
                         model = model, alpha = alpha, two_sided = two_sided)
  Hinv <- tryCatch(solve(H), error = function(e) NULL)
  if (is.null(Hinv)) {
    warning("Hessian is singular (e.g., a parameter at its bound or not ",
            "identified); vcov set to NA.", call. = FALSE)
    return(list(observed = na, sandwich = na))
  }
  S <- numDeriv::jacobian(.tlink_ll_vec, phi, N = N, sig = sig, df_N = df_N,
                          model = model, alpha = alpha, two_sided = two_sided)
  out <- list(observed = Hinv, sandwich = Hinv %*% crossprod(S) %*% Hinv)
  lapply(out, function(m) { dimnames(m) <- list(nm, nm); m })
}

#' Internal: map the estimation scale to the reported scale
#' (log_gamma -> gamma)
#' @keywords internal
.tlink_natural <- function(phi) {
  is_g <- names(phi) == "log_gamma"
  phi[is_g] <- exp(phi[is_g])
  names(phi)[is_g] <- "gamma"
  phi
}

#' Internal: smallest admissible N (df(N) >= 1, N >= 2)
#' @keywords internal
.tlink_N_min <- function(df) {
  if (!is.function(df)) return(2L)
  Ncand <- 2:1e5
  ok <- which(.tlink_df(df, Ncand) >= 1)
  if (!length(ok)) stop("df(N) < 1 for all N up to 1e5.")
  Ncand[ok[1L]]
}

# ---------- fit ---------------------------------------------------------------

#' Fit a t-link power model
#'
#' @description
#' Fits a power curve for a test whose statistic is \eqn{t} distributed with
#' \eqn{df(N)} degrees of freedom, e.g., the t-test of a regression
#' coefficient with \eqn{df = N - k - 1}. With \eqn{c = t_{q,df}}, \eqn{z =
#' z_q}, \eqn{q = 1 - \alpha/2} (two-sided) or \eqn{1 - \alpha} (one-sided),
#' and \eqn{T \sim t(df, \lambda)} (noncentral t), the models are:
#' \describe{
#'   \item{\code{"probit"}}{\eqn{\Phi(\beta_0 + \beta_1\sqrt N)}; the MSPE
#'     probit (Irmer et al., 2024a, Eqs. 5-6). Theory: \eqn{\beta_0 = -z}.
#'     Same model as \code{glm_power_fit(family = "probit", predictor =
#'     "sqrtN")}; included as a fallback and for likelihoods on a common
#'     footing.}
#'   \item{\code{"tlink_naive"}}{\eqn{F_{t,df}(\beta_0 + \beta_1\sqrt N)}:
#'     the normal cdf replaced by the t cdf, constant intercept.}
#'   \item{\code{"tlink_offset"}}{\eqn{F_{t,df}(\beta_0 - (c - z) +
#'     \beta_1\sqrt N)}: the threshold \eqn{-z} replaced by the df-dependent
#'     \eqn{-c} (shifted central t approximation of the noncentral t).
#'     Theory: \eqn{\beta_0 = -z}.}
#'   \item{\code{"nct"}}{\eqn{P(|T| > c)}, \eqn{\lambda = \beta_1\sqrt N}:
#'     exact power of the t-test for fixed predictors and normal,
#'     homoscedastic errors (one parameter).}
#'   \item{\code{"nct_b0"}}{as \code{"nct"} with \eqn{\lambda = \beta_0 +
#'     \beta_1\sqrt N} (shift of the test statistic). Theory: \eqn{\beta_0 =
#'     0}.}
#'   \item{\code{"nct_gamma"}}{\eqn{P(|T| > \gamma c)}, \eqn{\lambda =
#'     \beta_1\sqrt N} (rescaled critical value). If the standard error is
#'     biased by a factor \eqn{\kappa}, then \eqn{P(T/\kappa > c) = P(T >
#'     \kappa c)}, so \eqn{\gamma = \kappa}. Under \eqn{H_0} the implied
#'     rejection rate is \eqn{2\{1 - F_{t,df}(\gamma c)\}}. Theory:
#'     \eqn{\gamma = 1}.}
#'   \item{\code{"nct_full"}}{\eqn{\beta_0} and \eqn{\gamma} together. For
#'     large df only \eqn{\beta_0 - \gamma z} is identified, so this model
#'     is meant for exploration.}
#' }
#' For one-sided tests the lower region \eqn{P(T < -\gamma c)} is dropped.
#' Probit and the shifted central t links model the upper region only.
#'
#' For \eqn{df \to \infty}, \eqn{t_{q,df} \to z} and \eqn{T \to
#' N(\lambda, 1)}, so the one-sided noncentral t family becomes the probit
#' with intercept \eqn{\beta_0 - \gamma z}. The probit is therefore a limit
#' and not a nested submodel at finite df; compare it with AIC or via the
#' required N. Within the noncentral t family, \code{"nct"} is nested in
#' \code{"nct_b0"} (\eqn{\beta_0 = 0}) and \code{"nct_gamma"} (\eqn{\gamma =
#' 1}); both values are interior points, so the usual \eqn{\chi^2_1}
#' likelihood ratio test applies.
#'
#' @details
#' Parameters are estimated by maximum likelihood with \code{nlminb()}.
#' \eqn{\gamma} is estimated on the log scale within \code{gamma_bounds}.
#' For two-sided noncentral t models the power is symmetric in the sign of
#' \eqn{\lambda}, so \eqn{\beta_1 \ge 0} is imposed. If the optimizer does
#' not converge, up to \code{tries} deterministic perturbations of the start
#' are tried; the random number stream is not touched, so the fit does not
#' change subsequent simulations. Under misspecification the estimates
#' converge to the pseudo-true values that minimize the Kullback-Leibler
#' divergence (White, 1982).
#'
#' Noncentral t probabilities are computed with \code{pt()}, which is based
#' on Lenth (1989) and documented for \eqn{|\lambda| \le 37.62} only (see
#' \code{?TDist}); a warning is given if the final estimates exceed this
#' limit at the observed N.
#'
#' @param sig Integer 0/1 vector of significance decisions.
#' @param Ns Numeric vector of sample sizes (>= 1, same length as
#'   \code{sig}).
#' @param df Degrees of freedom of the t-test: a function of N (e.g.,
#'   \code{function(N) N - k - 1}) or a single number (e.g., \code{Inf}, or a
#'   fixed df that does not depend on N). A function is evaluated at every N
#'   used for fitting, prediction and inversion. Not needed for
#'   \code{model = "probit"}.
#' @param model One of \code{"nct_b0"} (default), \code{"nct"},
#'   \code{"nct_gamma"}, \code{"nct_full"}, \code{"tlink_naive"},
#'   \code{"tlink_offset"}, \code{"probit"}.
#' @param alpha Significance level of the t-test (defines \eqn{c}); also the
#'   default one-sided level of the confidence bounds (default 0.05).
#' @param two_sided Logical; two-sided t-test (default \code{TRUE})?
#' @param gamma_bounds Lower and upper bound for \eqn{\gamma} (default
#'   \code{c(0.5, 2)}).
#' @param start Optional start on the estimation scale (\eqn{\log\gamma}
#'   instead of \eqn{\gamma}), in the order of the model's parameters.
#' @param vcov_type \code{"observed"} (default, inverse observed information)
#'   or \code{"sandwich"}.
#' @param ci_method Confidence bounds for P(N): \code{"delta-link"} (default;
#'   delta method on the probit scale of P, bounds always in (0, 1)) or
#'   \code{"delta"} (on the probability scale, clipped to [0, 1]).
#' @param target_n_type \code{"decimal"} (default) or \code{"integer"}.
#' @param tol Numeric; \code{uniroot()} tolerance (default 1e-6).
#' @param tn_coarse_by Integer; coarse grid step size (default 100L).
#' @param tn_cap Integer; hard N search cap (default 1e6).
#' @param tn_cap_multiplier Numeric; grid expansion factor (default 2).
#' @param tries Integer; number of perturbed restarts if \code{nlminb()} does
#'   not converge (default 5L).
#'
#' @return An object of class \code{"tlink_power_fit"}.
#'
#' @references
#' Irmer, J. P., Klein, A. G., & Schermelleh-Engel, K. (2024a).
#' Model-implied simulation-based power estimation for correctly specified
#' and distributionally misspecified models: Applications to nonlinear and
#' linear structural equation models. \emph{Behavior Research Methods, 56},
#' 8955-8991. \doi{10.3758/s13428-024-02507-z}
#'
#' Lenth, R. V. (1989). Algorithm AS 243: Cumulative distribution function
#' of the non-central t distribution. \emph{Applied Statistics, 38},
#' 185-189.
#'
#' Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
#' standard errors in the linear regression model. \emph{The American
#' Statistician, 54}(3), 217-224.
#'
#' White, H. (1982). Maximum likelihood estimation of misspecified models.
#' \emph{Econometrica, 50}(1), 1-25. \doi{10.2307/1912526}
#'
#' @seealso \code{\link{FitAndPredict_tlink}}, \code{\link{tlink_target_n}},
#'   \code{\link{FitAndPredict_compare}}
#'
#' @examples
#' # exact power of the two-sided t-test of one coefficient among k = 2
#' # predictors (fixed X, lambda = sqrt(f2 * N), df = N - 3)
#' set.seed(1)
#' Ns  <- rep(seq(6, 130, by = 2), each = 10)
#' crit <- qt(.975, Ns - 3)
#' pow <- pt(crit, Ns - 3, ncp = sqrt(.15 * Ns), lower.tail = FALSE) +
#'   pt(-crit, Ns - 3, ncp = sqrt(.15 * Ns))
#' sig <- rbinom(length(Ns), 1, pow)
#'
#' fit <- tlink_power_fit(sig, Ns, df = function(N) N - 3, model = "nct_b0")
#' fit
#' predict(fit, N = c(30, 60))
#' tlink_target_n(fit, p_target = .8, mode = "point")$N
#' AIC(fit, tlink_power_fit(sig, Ns, df = function(N) N - 3, model = "nct"))
#' @export
tlink_power_fit <- function(sig, Ns, df,
                            model             = c("nct_b0", "nct", "nct_gamma",
                                                  "nct_full", "tlink_naive",
                                                  "tlink_offset", "probit"),
                            alpha             = 0.05,
                            two_sided         = TRUE,
                            gamma_bounds      = c(0.5, 2),
                            start             = NULL,
                            vcov_type         = c("observed", "sandwich"),
                            ci_method         = c("delta-link", "delta"),
                            target_n_type     = c("decimal", "integer"),
                            tol               = 1e-6,
                            tn_coarse_by      = 100L,
                            tn_cap            = 1e6L,
                            tn_cap_multiplier = 2,
                            tries             = 5L) {

  model         <- match.arg(model)
  vcov_type     <- match.arg(vcov_type)
  ci_method     <- match.arg(ci_method)
  target_n_type <- match.arg(target_n_type)

  stopifnot(length(sig) == length(Ns), all(sig %in% c(0, 1)),
            length(gamma_bounds) == 2L, gamma_bounds[1L] > 0,
            gamma_bounds[1L] < gamma_bounds[2L])
  if (any(!is.finite(Ns)) || any(Ns < 1)) stop("`Ns` must be finite and >= 1.")
  if (missing(df)) {
    if (model != "probit") stop("`df` is required for model '", model, "'.")
    df <- Inf
  }
  df_N <- .tlink_df(df, Ns)
  if (any(!(df_N > 0))) stop("df(N) must be > 0 for all observed N.")

  phi_names <- .tlink_par_names[[model]]
  bnd <- .tlink_bounds(model, two_sided, gamma_bounds)
  if (is.null(start)) start <- .tlink_start(sig, Ns, model, alpha, two_sided)
  if (length(start) != length(phi_names)) {
    stop("`start` must have length ", length(phi_names), " (",
         paste(phi_names, collapse = ", "), ").")
  }
  # keep starts strictly inside the box
  clamp <- function(x) pmin(pmax(x, bnd$lower + 1e-6), bnd$upper - 1e-6)

  obj <- function(phi) .tlink_nll(phi, N = Ns, sig = sig, df_N = df_N,
                                  model = model, alpha = alpha,
                                  two_sided = two_sided)

  # ML fit; deterministic perturbations of the start if nlminb fails
  best <- NULL
  for (trial in 0:tries) {
    shift <- 0.1 * trial * (-1)^(seq_along(start) + trial)
    est <- try(stats::nlminb(clamp(start + shift), obj,
                             lower = bnd$lower, upper = bnd$upper),
               silent = TRUE)
    if (inherits(est, "try-error") || !is.finite(est$objective)) next
    if (is.null(best) || est$objective < best$objective) best <- est
    if (est$convergence == 0L) break
  }
  converged <- !is.null(best) && best$convergence == 0L

  phi <- if (is.null(best)) rep(NA_real_, length(phi_names)) else best$par
  names(phi) <- phi_names
  V <- .tlink_vcov(phi, N = Ns, sig = sig, df_N = df_N, model = model,
                   alpha = alpha, two_sided = two_sided)
  if (converged) .tlink_warn_ncp(phi, Ns, model)

  structure(
    list(
      coefficients      = .tlink_natural(phi),
      phi               = phi,
      vcov_phi          = V,
      logLik            = if (is.null(best)) NA_real_ else -best$objective,
      converged         = converged,
      nlminb_fit        = best,
      model             = model,
      df                = df,
      alpha             = alpha,
      two_sided         = two_sided,
      gamma_bounds      = gamma_bounds,
      vcov_type         = vcov_type,
      ci_method         = ci_method,
      target_n_type     = target_n_type,
      tol               = tol,
      tn_coarse_by      = as.integer(tn_coarse_by),
      tn_cap            = as.integer(tn_cap),
      tn_cap_multiplier = tn_cap_multiplier,
      Ns                = Ns,
      sig               = sig
    ),
    class = "tlink_power_fit"
  )
}

# ---------- S3 methods --------------------------------------------------------

#' @export
print.tlink_power_fit <- function(x, digits = 4, ...) {
  cat("tlink_power_fit\n")
  cat("  model     :", x$model, "\n")
  cat("  test      :", if (x$two_sided) "two-sided" else "one-sided",
      "t-test, alpha =", x$alpha, "\n")
  cat("  vcov_type :", x$vcov_type, "\n")
  cat("  n obs     :", length(x$Ns), "  converged:", x$converged, "\n\n")
  se  <- sqrt(pmax(diag(stats::vcov(x)), 0))
  tab <- cbind(Estimate = stats::coef(x), `Std. Error` = se)
  print(round(tab, digits))
  cat(sprintf("\nlogLik: %.3f   AIC: %.3f\n", x$logLik,
              -2 * x$logLik + 2 * length(x$phi)))
  invisible(x)
}

#' Coefficients of a t-link power model
#'
#' @param object A \code{tlink_power_fit} object.
#' @param ... Ignored.
#' @return Named vector; \eqn{\gamma} is reported on its natural scale.
#' @export
coef.tlink_power_fit <- function(object, ...) {
  object$coefficients
}

#' Covariance matrix of a t-link power model
#'
#' @param object A \code{tlink_power_fit} object.
#' @param vcov_type \code{"observed"} or \code{"sandwich"}; default
#'   \code{object$vcov_type}.
#' @param scale \code{"natural"} (default; \eqn{\gamma}, delta method) or
#'   \code{"estimation"} (\eqn{\log\gamma}).
#' @param ... Ignored.
#' @return Covariance matrix of the estimates.
#' @export
vcov.tlink_power_fit <- function(object, vcov_type = object$vcov_type,
                                 scale = c("natural", "estimation"), ...) {
  vcov_type <- match.arg(vcov_type, c("observed", "sandwich"))
  scale     <- match.arg(scale)
  V <- object$vcov_phi[[vcov_type]]
  if (scale == "estimation") return(V)
  # delta method: d gamma / d log(gamma) = gamma
  J <- diag(ifelse(names(object$phi) == "log_gamma", exp(object$phi), 1),
            nrow = length(object$phi))
  out <- J %*% V %*% J
  dimnames(out) <- list(names(object$coefficients), names(object$coefficients))
  out
}

#' Log-likelihood of a t-link power model
#'
#' Bernoulli log-likelihood of the significance decisions. Together with the
#' \code{logLik()} methods for \code{glm_power_fit}, \code{wald_power_fit} and
#' \code{nchisq_fit}, \code{AIC()} and \code{BIC()} compare power models of
#' different families fitted to the same data.
#'
#' @param object A \code{tlink_power_fit} object.
#' @param ... Ignored.
#' @return Object of class \code{"logLik"}.
#' @export
logLik.tlink_power_fit <- function(object, ...) {
  structure(object$logLik, df = length(object$phi),
            nobs = length(object$sig), class = "logLik")
}

#' @export
nobs.tlink_power_fit <- function(object, ...) length(object$sig)

#' Predict P(N) from a tlink_power_fit
#'
#' @param object A \code{tlink_power_fit} object.
#' @param N Numeric vector of sample sizes.
#' @param newdata Alias for \code{N}.
#' @param warn_ncp Logical; warn if \eqn{|\lambda| > 37.62} (accuracy limit
#'   of \code{pt()})?
#' @param ... Ignored.
#' @return Numeric vector of predicted power (NA where \eqn{df(N) \le 0}).
#' @export
predict.tlink_power_fit <- function(object, newdata = NULL, N = NULL,
                                    warn_ncp = TRUE, ...) {
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")
  .tlink_P(object, N_interest, warn_ncp = warn_ncp)
}

#' Internal: P(N) at parameters phi (NA where df(N) <= 0)
#' @keywords internal
.tlink_P <- function(object, N, phi = object$phi, warn_ncp = FALSE) {
  df_N <- .tlink_df(object$df, N)
  ok   <- df_N > 0
  out  <- rep(NA_real_, length(N))
  if (anyNA(phi) || !any(ok)) return(out)
  if (warn_ncp) .tlink_warn_ncp(phi, N[ok], object$model)
  out[ok] <- suppressWarnings(
    .tlink_probs(phi, N[ok], df_N[ok], object$model, object$alpha,
                 object$two_sided)$p1)
  out
}

#' One-sided confidence bounds for P(N) from a tlink_power_fit
#'
#' Delta method with the gradient of P(N) with respect to the parameters on
#' the estimation scale (numerical, \code{numDeriv::jacobian()}; there is no
#' closed-form derivative of the noncentral t cdf with respect to
#' \eqn{\lambda}). \code{"delta-link"} applies the delta method to
#' \eqn{\Phi^{-1}(P)} and back-transforms; \code{"delta"} works on P
#' directly.
#'
#' @param object A \code{tlink_power_fit} object.
#' @param parm,level Ignored (S3 consistency with \code{stats::confint()});
#'   pass \code{N} by name.
#' @param N Numeric vector of sample sizes.
#' @param newdata Alias for \code{N}.
#' @param alpha Numeric vector of one-sided levels; default
#'   \code{object$alpha}.
#' @param vcov_type \code{"observed"} or \code{"sandwich"}; default
#'   \code{object$vcov_type}.
#' @param ci_method \code{"delta-link"} or \code{"delta"}; default
#'   \code{object$ci_method}.
#' @param ... Ignored.
#' @return A named list (one element per alpha) of data.frames with columns
#'   \code{N}, \code{alpha}, \code{P}, \code{P_lb}, \code{P_ub}.
#' @export
confint.tlink_power_fit <- function(object, parm = NULL, level = NULL,
                                    N = NULL, newdata = NULL,
                                    alpha     = object$alpha,
                                    vcov_type = object$vcov_type,
                                    ci_method = object$ci_method, ...) {
  vcov_type  <- match.arg(vcov_type, c("observed", "sandwich"))
  ci_method  <- match.arg(ci_method, c("delta-link", "delta"))
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")

  P_hat <- .tlink_P(object, N_interest)
  V     <- object$vcov_phi[[vcov_type]]
  if (anyNA(object$phi) || anyNA(V)) {
    SE_P <- rep(NA_real_, length(N_interest))
  } else {
    G <- numDeriv::jacobian(function(phi) .tlink_P(object, N_interest, phi),
                            object$phi)
    SE_P <- sqrt(pmax(rowSums((G %*% V) * G), 0))
  }

  out_list <- vector("list", length(alpha))
  names(out_list) <- paste0("alpha_", alpha)
  for (j in seq_along(alpha)) {
    a <- as.numeric(alpha[j])
    z <- stats::qnorm(1 - a)
    if (ci_method == "delta-link") {
      eps    <- 1e-12
      p_clip <- pmin(pmax(P_hat, eps), 1 - eps)
      eta    <- stats::qnorm(p_clip)
      SE_eta <- SE_P / stats::dnorm(eta)
      lb <- stats::pnorm(eta - z * SE_eta)
      ub <- stats::pnorm(eta + z * SE_eta)
    } else {
      lb <- pmax(P_hat - z * SE_P, 0)
      ub <- pmin(P_hat + z * SE_P, 1)
    }
    out_list[[j]] <- data.frame(N = N_interest, alpha = a, P = P_hat,
                                P_lb = lb, P_ub = ub)
  }
  out_list
}

# ---------- target N ----------------------------------------------------------

#' Minimal N achieving a target power from a tlink_power_fit
#'
#' Same coarse-to-fine search as \code{wald_target_n()}, but the search
#' starts at the smallest N with \eqn{df(N) \ge 1}. df is evaluated at every
#' candidate N.
#'
#' @param fit A \code{tlink_power_fit} object.
#' @param p_target Single numeric power target in (0, 1).
#' @param alpha One-sided level; used when \code{mode = "lower_bound"}.
#' @param vcov_type \code{"observed"} or \code{"sandwich"}; default
#'   \code{fit$vcov_type}.
#' @param mode \code{"lower_bound"} (default) or \code{"point"}.
#' @return A list with elements \code{N}, \code{converged}, \code{interval},
#'   \code{reason}.
#' @export
tlink_target_n <- function(fit, p_target,
                           alpha     = fit$alpha,
                           vcov_type = fit$vcov_type,
                           mode      = c("lower_bound", "point")) {
  mode <- match.arg(mode)
  stopifnot(length(p_target) == 1L, is.finite(p_target),
            p_target > 0, p_target < 1)
  if (anyNA(fit$phi)) {
    return(list(N = NA_real_, converged = FALSE, interval = c(NA, NA),
                reason = "no fit"))
  }

  decimal   <- (fit$target_n_type == "decimal")
  coarse_by <- fit$tn_coarse_by
  cap_hard  <- fit$tn_cap
  cap_mult  <- fit$tn_cap_multiplier
  N_min     <- .tlink_N_min(fit$df)

  curve_on <- function(N_grid) {
    if (mode == "point") {
      .tlink_P(fit, N_grid)
    } else {
      confint(fit, N = N_grid, alpha = alpha, vcov_type = vcov_type)[[1L]]$P_lb
    }
  }

  # ---- coarse scan to bracket ------------------------------------------------
  upper     <- max(10L * coarse_by, 10L * ceiling(max(fit$Ns)))
  upper     <- min(upper, cap_hard)
  first_hit <- NA_integer_
  repeat {
    coarse_N <- seq.int(N_min, upper, by = coarse_by)
    cv       <- curve_on(coarse_N)
    pos      <- which(cv >= p_target)
    if (length(pos)) { first_hit <- min(pos); break }
    if (upper >= cap_hard) {
      warning("tlink_target_n(): reached tn_cap; returning NA.")
      return(list(N = NA_real_, converged = FALSE,
                  interval = c(N_min, upper), reason = "cap hit"))
    }
    new_upper <- as.integer(ceiling(upper * cap_mult))
    if (new_upper <= upper) new_upper <- upper + coarse_by
    upper <- min(new_upper, cap_hard)
  }

  if (first_hit == 1L) {
    lo <- N_min; hi <- coarse_N[1L]
  } else {
    lo <- coarse_N[first_hit - 1L]; hi <- coarse_N[first_hit]
  }
  window <- max(2L, min(50L, as.integer(round(0.1 * coarse_by))))
  lo2    <- max(N_min, lo - window)
  hi2    <- min(cap_hard, hi + window)

  # ---- local refinement ------------------------------------------------------
  if (!decimal) {
    Nfine <- seq.int(lo2, hi2, by = 1L)
    pos   <- which(curve_on(Nfine) >= p_target)
    Nsol  <- if (length(pos)) Nfine[min(pos)] else NA_real_
    return(list(N = Nsol, converged = is.finite(Nsol),
                interval = c(lo2, hi2), reason = "integer"))
  }

  f  <- function(N) curve_on(N) - p_target
  fa <- f(lo2); fb <- f(hi2)
  # target already reached at the smallest admissible N
  if (is.finite(fa) && fa >= 0) {
    return(list(N = lo2, converged = TRUE, interval = c(lo2, hi2),
                reason = "reached at N_min"))
  }
  if (!is.finite(fa) || !is.finite(fb) || fa * fb > 0) {
    warning("tlink_target_n(): local decimal bracket failed; returning NA.")
    return(list(N = NA_real_, converged = FALSE,
                interval = c(lo2, hi2), reason = "no bracket"))
  }
  ur <- try(stats::uniroot(f, lower = lo2, upper = hi2, tol = fit$tol),
            silent = TRUE)
  if (inherits(ur, "try-error")) {
    return(list(N = NA_real_, converged = FALSE,
                interval = c(lo2, hi2), reason = "uniroot failure"))
  }
  list(N = unname(ur$root), converged = TRUE,
       interval = c(lo2, hi2), reason = "decimal")
}

# ---------- one-step wrapper --------------------------------------------------

#' Fit, predict, and invert a t-link power curve (one-step wrapper)
#'
#' @description
#' Fits \code{tlink_power_fit()} and returns point power, lower confidence
#' bound and required N for target power levels. The output has the same
#' columns as \code{FitAndPredict_glm()} and the other \code{FitAndPredict_*}
#' wrappers, so the models can be exchanged in simulation code. Warnings of
#' the fit (e.g., \code{pt()} accuracy) are suppressed, as in
#' \code{FitAndPredict_Wald()}.
#'
#' @param sig Binary 0/1 vector.
#' @param Ns Numeric vector of observed sample sizes.
#' @param df Degrees of freedom: function of N or a single number (see
#'   \code{tlink_power_fit()}).
#' @param N_interest Numeric vector of N values for prediction / CI output.
#' @param P_interest Numeric vector of target power levels for N inversion
#'   (same length as \code{N_interest}).
#' @param model Model name (see \code{tlink_power_fit()}).
#' @param alpha Significance level of the t-test and one-sided level of the
#'   bounds (default 0.05).
#' @param ... Further arguments passed to \code{tlink_power_fit()}, e.g.,
#'   \code{two_sided}, \code{gamma_bounds}, \code{vcov_type},
#'   \code{ci_method}, \code{target_n_type}, \code{tn_coarse_by}.
#'
#' @return A \code{data.frame} with columns \code{N_interest},
#'   \code{P_interest}, \code{P}, \code{P_LB}, \code{N_est}, \code{N_est_LB}.
#' @examples
#' set.seed(1)
#' Ns  <- rep(seq(6, 130, by = 2), each = 10)
#' crit <- qt(.975, Ns - 3)
#' pow <- pt(crit, Ns - 3, ncp = sqrt(.15 * Ns), lower.tail = FALSE) +
#'   pt(-crit, Ns - 3, ncp = sqrt(.15 * Ns))
#' sig <- rbinom(length(Ns), 1, pow)
#' FitAndPredict_tlink(sig, Ns, df = function(N) N - 3,
#'                     N_interest = c(40, 60), P_interest = c(.8, .9))
#' @export
FitAndPredict_tlink <- function(sig, Ns, df,
                                N_interest,
                                P_interest,
                                model = c("nct_b0", "nct", "nct_gamma",
                                          "nct_full", "tlink_naive",
                                          "tlink_offset", "probit"),
                                alpha = 0.05,
                                ...) {
  stopifnot(length(N_interest) == length(P_interest))
  model <- match.arg(model)
  fit <- if (missing(df)) {
    suppressWarnings(tlink_power_fit(sig, Ns, model = model, alpha = alpha, ...))
  } else {
    suppressWarnings(tlink_power_fit(sig, Ns, df = df, model = model,
                                     alpha = alpha, ...))
  }
  suppressWarnings(.fp_table(fit, tlink_target_n, N_interest, P_interest,
                             alpha))
}
