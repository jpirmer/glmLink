# --- R/glm_fit.R --------------------------------------------------------------
# GLM-based power curve fitting (probit / logit) with N or sqrt(N) predictor.
# Mirrors the nchisq_fit / FitAndPredict_nchisq architecture:
#   - glm_power_fit()          : fit
#   - predict.glm_power_fit()  : P(N)
#   - confint.glm_power_fit()  : delta / logit-delta CIs
#   - glm_target_n()           : coarse-to-fine N inversion (decimal or integer)
#   - FitAndPredict_glm()      : one-step wrapper
# ------------------------------------------------------------------------------

# ---------- helpers -----------------------------------------------------------

#' Internal: transform predictor
#' @keywords internal
.glm_xfun <- function(N, predictor) {
  if (predictor == "sqrtN") sqrt(N) else N
}

#' Internal: linear predictor eta = beta0 + beta1 * f(N)
#' @keywords internal
.glm_eta <- function(beta0, beta1, N, predictor) {
  beta0 + beta1 * .glm_xfun(N, predictor)
}

#' Internal: P(N) from linear predictor
#' @keywords internal
.glm_P_of_N <- function(beta0, beta1, N, predictor, family) {
  eta <- .glm_eta(beta0, beta1, N, predictor)
  P   <- if (family == "probit") stats::pnorm(eta) else stats::plogis(eta)
  pmin(pmax(P, .Machine$double.eps), 1 - .Machine$double.eps)
}

#' Internal: gradient of P wrt FREE params (beta0 and/or beta1)
#'
#' @param beta0,beta1 numeric scalars
#' @param N numeric vector
#' @param predictor "N" or "sqrtN"
#' @param family "probit" or "logit"
#' @param beta0_is_free logical
#' @return matrix nrow=length(N), ncol = 1 (slope only) or 2 (intercept + slope)
#' @keywords internal
.glm_gradP <- function(beta0, beta1, N, predictor, family, beta0_is_free) {
  eta <- .glm_eta(beta0, beta1, N, predictor)
  x   <- .glm_xfun(N, predictor)

  # derivative of inverse-link wrt eta
  dP_deta <- if (family == "probit") stats::dnorm(eta) else {
    p <- stats::plogis(eta); p * (1 - p)
  }

  dP_dbeta1 <- dP_deta * x

  if (isTRUE(beta0_is_free)) {
    cbind(dP_dbeta0 = dP_deta, dP_dbeta1 = dP_dbeta1)
  } else {
    matrix(dP_dbeta1, ncol = 1L,
           dimnames = list(NULL, "dP_dbeta1"))
  }
}

#' Internal: gradient of eta (linear predictor) wrt FREE params
#'
#' Used for link-scale delta CIs. Unlike \code{.glm_gradP}, this returns
#' the gradient before applying the inverse-link, i.e. d(eta)/d(beta).
#'
#' @inheritParams .glm_gradP
#' @return matrix nrow=length(N), ncol = 1 or 2
#' @keywords internal
.glm_gradEta <- function(N, predictor, beta0_is_free) {
  x <- .glm_xfun(N, predictor)
  if (isTRUE(beta0_is_free)) {
    cbind(dEta_dbeta0 = rep(1, length(N)), dEta_dbeta1 = x)
  } else {
    matrix(x, ncol = 1L, dimnames = list(NULL, "dEta_dbeta1"))
  }
}

#' Internal: compute vcov matrix from a fitted glm and vcov_type
#'
#' Uses the observed (model-based) information when \code{vcov_type =
#' "observed"}, and falls back to it automatically when the sandwich estimator
#' fails (e.g. when all responses are identical or the design is rank-deficient).
#'
#' @param fit_glm A fitted \code{glm} object.
#' @param beta0_is_free Logical; whether the intercept is free.
#' @param vcov_type \code{"observed"} or \code{"sandwich"}.
#' @return A named covariance matrix for the free parameters.
#' @keywords internal
.glm_vcov <- function(fit_glm, beta0_is_free, vcov_type) {
  if (vcov_type == "sandwich") {
    vc <- tryCatch(
      sandwich::vcovHC(fit_glm, type = "HC1"),
      error = function(e) {
        message("sandwich vcov failed, falling back to observed information: ",
                conditionMessage(e))
        stats::vcov(fit_glm)
      }
    )
  } else {
    vc <- stats::vcov(fit_glm)
  }

  if (beta0_is_free) {
    dimnames(vc) <- list(c("beta0", "beta1"), c("beta0", "beta1"))
  } else {
    vc <- matrix(as.numeric(vc), 1L, 1L,
                 dimnames = list("beta1", "beta1"))
  }
  vc
}

# ---------- fit ---------------------------------------------------------------

#' Fit a GLM power model (probit or logit) with N or sqrt(N) as predictor
#'
#' @description
#' Fits a binary GLM of the form
#' \deqn{P(\mathrm{sig}=1 \mid N) = g^{-1}(\beta_0 + \beta_1 f(N))}
#' where \eqn{g} is the probit or logit link and \eqn{f(N)} is either \eqn{N}
#' or \eqn{\sqrt{N}}. The intercept \eqn{\beta_0} can be freely estimated or
#' fixed to a user-supplied value.
#'
#' @param sig Integer 0/1 vector (same length as \code{Ns}).
#' @param Ns Numeric vector of sample sizes (must be >= 1).
#' @param beta0_fixed \code{NULL} (freely estimate intercept); \code{TRUE} to
#'   fix to \code{qnorm(alpha)} / \code{qlogis(alpha)}; or a single numeric.
#' @param family Character; \code{"probit"} (default) or \code{"logit"}.
#' @param predictor Character; \code{"N"} (default) or \code{"sqrtN"}.
#' @param ci_method Character; CI method: \code{"delta"} (default) or
#'   \code{"logit-delta"}.
#' @param target_n_type Character; \code{"decimal"} (default) or
#'   \code{"integer"}.
#' @param alpha Numeric in (0,1); one-sided alpha for CIs (default 0.05).
#' @param tol Numeric; tolerance for \code{uniroot()} (default 1e-6).
#' @param tn_coarse_by Integer; step size for coarse N grid (default 100L).
#' @param tn_cap Integer; hard cap on N search (default 1e6).
#' @param tn_cap_multiplier Numeric; expansion factor when cap not yet reached
#'   (default 2).
#' @param vcov_type Character; \code{"observed"} (default, model-based
#'   information) or \code{"sandwich"} (HC1 robust, falls back to observed on
#'   failure).
#'
#' @return An object of class \code{"glm_power_fit"}.
#' @export
glm_power_fit <- function(sig, Ns,
                          beta0_fixed       = NULL,
                          family            = c("probit", "logit"),
                          predictor         = c("N", "sqrtN"),
                          ci_method         = c("delta-link", "delta", "logit-delta"),
                          target_n_type     = c("decimal", "integer"),
                          vcov_type         = c("observed", "sandwich"),
                          alpha             = 0.05,
                          tol               = 1e-6,
                          tn_coarse_by      = 100L,
                          tn_cap            = 1e6L,
                          tn_cap_multiplier = 2) {

  family        <- match.arg(family)
  predictor     <- match.arg(predictor)
  ci_method     <- match.arg(ci_method)
  target_n_type <- match.arg(target_n_type)
  vcov_type     <- match.arg(vcov_type)

  # --- resolve beta0_fixed ----------------------------------------------------
  if (isTRUE(beta0_fixed)) {
    beta0_fixed <- if (family == "probit") stats::qnorm(alpha) else stats::qlogis(alpha)
  } else if (!is.null(beta0_fixed)) {
    beta0_fixed <- as.numeric(beta0_fixed)
  }
  # NULL falls through unchanged

  stopifnot(length(sig) == length(Ns))
  if (any(!is.finite(Ns))) stop("`Ns` contains non-finite values.")
  if (any(Ns < 1))         stop("`Ns` must be >= 1.")

  link_obj <- stats::binomial(link = family)  # "probit"/"logit" both accepted
  x        <- .glm_xfun(Ns, predictor)

  if (is.null(beta0_fixed)) {
    # --- free intercept: standard glm -----------------------------------------
    fit_glm       <- stats::glm(sig ~ x, family = link_obj)
    coefs         <- stats::coef(fit_glm)
    beta0         <- unname(coefs[1L])
    beta1         <- unname(coefs[2L])
    beta0_is_free <- TRUE
  } else {
    # --- fixed intercept: offset trick ----------------------------------------
    offset_vals   <- rep(as.numeric(beta0_fixed), length(sig))
    fit_glm       <- stats::glm(sig ~ 0 + x, offset = offset_vals,
                                family = link_obj)
    beta0         <- as.numeric(beta0_fixed)
    beta1         <- unname(stats::coef(fit_glm))
    beta0_is_free <- FALSE
  }

  vc_free <- .glm_vcov(fit_glm, beta0_is_free, vcov_type)

  structure(
    list(
      beta0             = beta0,
      beta1             = beta1,
      beta0_is_free     = beta0_is_free,
      beta0_fixed       = beta0_fixed,
      vcov_free         = vc_free,
      vcov_type         = vcov_type,
      glm_fit           = fit_glm,
      family            = family,
      predictor         = predictor,
      ci_method         = ci_method,
      target_n_type     = target_n_type,
      alpha             = alpha,
      tol               = tol,
      tn_coarse_by      = as.integer(tn_coarse_by),
      tn_cap            = as.integer(tn_cap),
      tn_cap_multiplier = tn_cap_multiplier,
      Ns                = Ns,
      sig               = sig
    ),
    class = "glm_power_fit"
  )
}

# ---------- S3 methods --------------------------------------------------------

#' @export
print.glm_power_fit <- function(x, digits = 4, ...) {
  cat("glm_power_fit\n")
  cat("  family    :", x$family, "\n")
  cat("  predictor :", x$predictor, "\n")
  cat("  beta0     :", if (x$beta0_is_free) "estimated" else "fixed", "\n")
  cat("  vcov_type :", x$vcov_type, "\n")
  cat("  n obs     :", length(x$Ns), "\n\n")
  cat("Coefficients:\n")
  print(round(c(beta0 = x$beta0, beta1 = x$beta1), digits))
  invisible(x)
}

#' @export
coef.glm_power_fit <- function(object, ...) {
  c(beta0 = object$beta0, beta1 = object$beta1)
}

#' @export
vcov.glm_power_fit <- function(object, ...) {
  object$vcov_free
}

#' Log-likelihood of a GLM power model
#'
#' Bernoulli log-likelihood of the underlying \code{glm} fit; \code{df}
#' counts the estimated coefficients only (a fixed intercept is not counted).
#' Allows \code{AIC()} and \code{BIC()} across power-model families.
#'
#' @param object A \code{glm_power_fit} object.
#' @param ... Ignored.
#' @return Object of class \code{"logLik"}.
#' @export
logLik.glm_power_fit <- function(object, ...) {
  stats::logLik(object$glm_fit)
}

#' Predict P(N) from a fitted glm_power_fit
#'
#' @param object A \code{glm_power_fit} object.
#' @param N Numeric vector of sample sizes.
#' @param newdata Alias for \code{N} (for S3 consistency).
#' @param ... Ignored.
#' @export
predict.glm_power_fit <- function(object, newdata = NULL, N = NULL, ...) {
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")
  .glm_P_of_N(object$beta0, object$beta1, N_interest,
               object$predictor, object$family)
}

#' Confidence intervals for P(N) from a glm_power_fit
#'
#' @description
#' One-sided lower-bound CIs for the fitted power curve using one of three
#' delta methods:
#'
#' \describe{
#'   \item{\code{"delta-link"}}{Delta method on the link (probit/logit) scale,
#'     then back-transformed. Equivalent to \code{predict(glm, type = "link",
#'     se.fit = TRUE)} followed by \code{pnorm(eta - z * se_eta)} (probit) or
#'     \code{plogis(eta - z * se_eta)} (logit). Preferred: SE is computed on
#'     the unconstrained scale so bounds are always in (0, 1).}
#'   \item{\code{"delta"}}{Delta method on the response (probability) scale.
#'     \code{SE(P) ≈ f(eta) * SE(eta)} where \code{f} is the link density.
#'     Bounds are clipped to [0, 1].}
#'   \item{\code{"logit-delta"}}{Delta method on the logit of \code{P}, then
#'     back-transformed via \code{plogis}. Bounded by construction.}
#' }
#'
#' @param object A \code{glm_power_fit} object.
#' @param N Numeric vector of sample sizes.
#' @param newdata Alias for \code{N}.
#' @param alpha Numeric vector of one-sided Type I error levels.
#' @param ... Ignored.
#'
#' @return A named list of data.frames (one per alpha) with columns
#'   \code{N}, \code{alpha}, \code{P}, \code{P_lb}, \code{P_ub}.
#' @export
confint.glm_power_fit <- function(object,
                                  N = NULL, newdata = NULL,
                                  alpha = object$alpha, ...) {
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")

  P_hat <- predict(object, N = N_interest)
  eta   <- .glm_eta(object$beta0, object$beta1, N_interest, object$predictor)
  V     <- object$vcov_free
  method <- object$ci_method

  # SE on link scale (always needed for delta-link; also used to derive SE_P)
  Geta <- .glm_gradEta(N_interest, object$predictor, object$beta0_is_free)
  SE_eta <- vapply(seq_along(N_interest), function(i) {
    gi <- matrix(Geta[i, ], nrow = 1L)
    sqrt(pmax(gi %*% V %*% t(gi), 0))
  }, numeric(1L))

  # SE on response scale (for "delta" and "logit-delta")
  dP_deta <- if (object$family == "probit") stats::dnorm(eta) else {
    p <- stats::plogis(eta); p * (1 - p)
  }
  SE_P <- dP_deta * SE_eta

  out_list <- vector("list", length(alpha))
  names(out_list) <- paste0("alpha_", alpha)

  for (j in seq_along(alpha)) {
    a <- as.numeric(alpha[j])
    z <- stats::qnorm(1 - a)   # one-sided z

    if (method == "delta-link") {
      # SE on link scale → back-transform: matches predict(glm, se.fit=TRUE)
      inv_link <- if (object$family == "probit") stats::pnorm else stats::plogis
      lb <- inv_link(eta - z * SE_eta)
      ub <- inv_link(eta + z * SE_eta)
    } else if (method == "delta") {
      lb <- pmax(P_hat - z * SE_P, 0)
      ub <- pmin(P_hat + z * SE_P, 1)
    } else {  # "logit-delta"
      eps <- .Machine$double.eps
      p_clip  <- pmin(pmax(P_hat, eps), 1 - eps)
      se_logit <- SE_P / (p_clip * (1 - p_clip))
      lb <- stats::plogis(stats::qlogis(p_clip) - z * se_logit)
      ub <- stats::plogis(stats::qlogis(p_clip) + z * se_logit)
    }

    out_list[[j]] <- data.frame(
      N     = N_interest,
      alpha = a,
      P     = P_hat,
      P_lb  = lb,
      P_ub  = ub
    )
  }

  out_list
}

# ---------- target N ----------------------------------------------------------

#' Minimal N achieving a target power from a glm_power_fit
#'
#' @description
#' Coarse-to-fine inversion of the fitted power curve. Because the GLM power
#' curve is monotone in N (positive slope), \code{uniroot()} converges
#' reliably after the coarse bracket scan.
#'
#' @param fit A \code{glm_power_fit} object.
#' @param p_target Single numeric power target in (0, 1).
#' @param alpha One-sided Type I error; used when \code{mode = "lower_bound"}.
#' @param mode \code{"lower_bound"} (default) or \code{"point"}.
#'
#' @return A list with elements \code{N}, \code{converged}, \code{interval},
#'   \code{reason}.
#' @export
glm_target_n <- function(fit, p_target,
                         alpha = fit$alpha,
                         mode  = c("lower_bound", "point")) {
  mode <- match.arg(mode)
  stopifnot(length(p_target) == 1L, is.finite(p_target),
            p_target > 0, p_target < 1)

  decimal   <- (fit$target_n_type == "decimal")
  coarse_by <- fit$tn_coarse_by
  cap_hard  <- fit$tn_cap
  cap_mult  <- fit$tn_cap_multiplier

  curve_on <- function(N_grid) {
    if (mode == "point") {
      as.numeric(predict(fit, N = N_grid))
    } else {
      as.numeric(confint(fit, N = N_grid, alpha = alpha)[[1L]]$P_lb)
    }
  }

  # ---- coarse scan to bracket ------------------------------------------------
  upper     <- max(10L * coarse_by, 10L * ceiling(max(fit$Ns)))
  upper     <- min(upper, cap_hard)
  first_hit <- NA_integer_

  repeat {
    coarse_N <- seq.int(2L, upper, by = coarse_by)
    cv       <- curve_on(coarse_N)
    pos      <- which(cv >= p_target)
    if (length(pos)) { first_hit <- min(pos); break }
    if (upper >= cap_hard) {
      warning("glm_target_n(): reached tn_cap without bracketing target; returning NA.")
      return(list(N = NA_real_, converged = FALSE,
                  interval = c(1, upper), reason = "cap hit"))
    }
    new_upper <- as.integer(ceiling(upper * cap_mult))
    if (new_upper <= upper) new_upper <- upper + coarse_by
    upper <- min(new_upper, cap_hard)
  }

  if (first_hit == 1L) {
    lo <- 2L; hi <- coarse_N[1L]
  } else {
    lo <- coarse_N[first_hit - 1L]; hi <- coarse_N[first_hit]
  }

  window <- max(2L, min(50L, as.integer(round(0.1 * coarse_by))))
  lo2    <- max(2L, lo - window)
  hi2    <- min(cap_hard, hi + window)

  # ---- local refinement ------------------------------------------------------
  if (!decimal) {
    Nfine <- seq.int(lo2, hi2, by = 1L)
    cv    <- curve_on(Nfine)
    pos   <- which(cv >= p_target)
    Nsol  <- if (length(pos)) Nfine[min(pos)] else NA_real_
    return(list(N = Nsol, converged = is.finite(Nsol),
                interval = c(lo2, hi2), reason = "integer"))
  }

  # decimal uniroot (monotone curve → always brackets if coarse scan succeeded)
  f <- function(N) {
    if (mode == "point") predict(fit, N) - p_target
    else confint(fit, N, alpha = alpha)[[1L]]$P_lb - p_target
  }

  fa <- f(lo2); fb <- f(hi2)
  if (!is.finite(fa) || !is.finite(fb) || fa * fb > 0) {
    warning("glm_target_n(): local decimal bracket failed; returning NA.")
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

#' Fit, predict, and invert GLM power curve (one-step wrapper)
#'
#' @description
#' Fits a probit or logit power curve with \eqn{N} or \eqn{\sqrt{N}} as
#' predictor and returns point power, lower CI bound, and required N for
#' target power levels.
#'
#' @param sig Binary 0/1 vector.
#' @param Ns Numeric vector of observed sample sizes.
#' @param N_interest Numeric vector of N values for prediction / CI output.
#' @param P_interest Numeric vector of target power levels for N inversion.
#'   Must have the same length as \code{N_interest}.
#' @param alpha Numeric; one-sided CI level (default 0.05).
#' @param beta0_fixed \code{NULL} (freely estimate intercept) or a fixed
#'   numeric intercept.
#' @param family \code{"probit"} (default) or \code{"logit"}.
#' @param predictor \code{"sqrtN"} (default) or \code{"N"}.
#' @param ci_method \code{"delta"} (default) or \code{"logit-delta"}.
#' @param target_n_type \code{"decimal"} (default) or \code{"integer"}.
#' @param vcov_type \code{"observed"} (default, model-based information) or
#'   \code{"sandwich"} (HC1 robust, falls back to observed on failure).
#'   Use \code{"sandwich"} when the observations cannot be assumed i.i.d. or
#'   the GLM variance assumption is suspect; \code{"observed"} is preferable
#'   when the model is well-specified.
#' @param tol Numeric; \code{uniroot()} tolerance (default 1e-6).
#' @param tn_coarse_by Integer; coarse grid step size (default 100L).
#' @param tn_cap Integer; hard N cap for search (default 1e6).
#' @param tn_cap_multiplier Numeric; grid expansion factor (default 2).
#'
#' @return A \code{data.frame} with columns \code{P}, \code{P_LB},
#'   \code{N_est}, \code{N_est_LB}.
#' @export
FitAndPredict_glm <- function(sig,
                              Ns,
                              N_interest,
                              P_interest,
                              alpha             = 0.05,
                              beta0_fixed       = NULL,
                              family            = c("probit", "logit"),
                              predictor         = c("sqrtN", "N"),
                              ci_method         = c("delta-link", "delta", "logit-delta"),
                              target_n_type     = c("decimal", "integer"),
                              vcov_type         = c("observed", "sandwich"),
                              tol               = 1e-6,
                              tn_coarse_by      = 100L,
                              tn_cap            = 1e6L,
                              tn_cap_multiplier = 2) {

  stopifnot(length(N_interest) == length(P_interest))

  family        <- match.arg(family)
  predictor     <- match.arg(predictor)
  ci_method     <- match.arg(ci_method)
  target_n_type <- match.arg(target_n_type)
  vcov_type     <- match.arg(vcov_type)

  # resolve beta0_fixed before passing down so glm_power_fit sees a numeric/NULL
  if (isTRUE(beta0_fixed)) {
    beta0_fixed <- if (family == "probit") stats::qnorm(alpha) else stats::qlogis(alpha)
  } else if (!is.null(beta0_fixed)) {
    beta0_fixed <- as.numeric(beta0_fixed)
  }

  # 1) Fit
  fit <- glm_power_fit(
    sig               = sig,
    Ns                = Ns,
    beta0_fixed       = beta0_fixed,
    family            = family,
    predictor         = predictor,
    ci_method         = ci_method,
    target_n_type     = target_n_type,
    vcov_type         = vcov_type,
    alpha             = alpha,
    tol               = tol,
    tn_coarse_by      = tn_coarse_by,
    tn_cap            = tn_cap,
    tn_cap_multiplier = tn_cap_multiplier
  )

  # 2) Power + CI at N_interest
  ci_out <- confint(fit, N = N_interest, alpha = alpha)
  ci_df  <- ci_out[[1L]]
  P_est  <- ci_df$P
  P_LB   <- ci_df$P_lb

  # 3) Invert for target N — deduplicate P_interest for efficiency
  find_target <- function(p) {
    res_pt <- glm_target_n(fit, p_target = p, alpha = alpha, mode = "point")
    res_lb <- glm_target_n(fit, p_target = p, alpha = alpha, mode = "lower_bound")
    c(N_point = res_pt$N, N_LB = res_lb$N)
  }

  unique_P  <- unique(P_interest)
  NN_unique <- vapply(unique_P, find_target, numeric(2L))
  NN        <- NN_unique[, match(P_interest, unique_P), drop = FALSE]

  # 4) Return
  data.frame(
    N_interest = N_interest,
    P_interest = P_interest,
    P          = P_est,
    P_LB       = P_LB,
    N_est      = NN[1L, ],
    N_est_LB   = NN[2L, ]
  )
}
