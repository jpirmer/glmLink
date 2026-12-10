#  b0.wald_power_fit()      : sandwich / observed-info delta CI
#   - wald_target_n()               : coarse-to-fine N inversion
#   - FitAndPredict_Wald()          : one-step wrapper
#   - FitAndPredict_LinearInterp()  : one-step wrapper
#   - FitAndPredict_MISplines()     : one-step wrapper
# ------------------------------------------------------------------------------

# ==============================================================================
# ---- WALD / TWO-SIDED Z-TEST  ------------------------------------------------
# ==============================================================================

# ---------- log-likelihood helpers --------------------------------------------

#' Internal: Wald power probability P(N | beta)
#' @keywords internal
.wald_P <- function(beta0_val, beta1, Ns) {
  eta_lo <- -beta0_val + beta1 * sqrt(Ns)
  eta_hi <-  beta0_val + beta1 * sqrt(Ns)
  stats::pnorm(eta_lo) + stats::pnorm(eta_hi, lower.tail = FALSE)
}

#' Internal: negative log-likelihood for Wald GLM
#'
#' @param par  Free parameter vector: c(beta0, beta1) or c(beta1) when fixed.
#' @param Ns   Numeric vector of sample sizes.
#' @param sig  Binary 0/1 vector.
#' @param beta0_fixed_val Numeric or NULL; when numeric beta0 is not free.
#' @param vec  Logical; return per-observation vector (for jacobian)?
#' @keywords internal
.wald_nll <- function(par, Ns, sig, beta0_fixed_val = NULL, vec = FALSE) {
  if (is.null(beta0_fixed_val)) {
    beta0_val <- par[1L]; beta1 <- par[2L]
  } else {
    beta0_val <- beta0_fixed_val; beta1 <- par[1L]
  }
  P  <- .wald_P(beta0_val, beta1, Ns)
  P  <- pmin(pmax(P, .Machine$double.eps), 1 - .Machine$double.eps)
  ll <- log(P) * sig + log(1 - P) * (1 - sig)
  if (vec) return(ll)
  -sum(ll)
}

# ---------- fit ---------------------------------------------------------------

#' Fit a Wald (two-sided Z-test) power model
#'
#' @description
#' Fits the symmetric Wald power curve
#' \deqn{P(N) = \Phi(-\beta_0 + \beta_1\sqrt{N}) + \Phi(-\beta_1\sqrt{N} - \beta_0)}
#' by maximum likelihood (via \code{nlminb}).  \code{beta0} can be freely
#' estimated, fixed to \code{abs(qnorm(alpha))} (\code{beta0_fixed = TRUE}),
#' or fixed to any numeric value.
#'
#' @param sig Integer 0/1 vector (same length as \code{Ns}).
#' @param Ns  Numeric vector of sample sizes (>= 1).
#' @param beta0_fixed \code{NULL} (estimate freely); \code{TRUE} to fix to
#'   \code{abs(qnorm(alpha))}; or a single numeric value.
#' @param alpha Numeric in (0,1); one-sided alpha for CIs and, when
#'   \code{beta0_fixed = TRUE}, for the fixed threshold (default 0.05).
#' @param vcov_type \code{"observed"} (default)  uses the observed Fisher
#'   information \eqn{H^{-1} / n}. \code{"sandwich"} uses the sandwich estimator
#'   \eqn{H^{-1} I H^{-1} / n}.
#' @param target_n_type \code{"decimal"} (default) or \code{"integer"}.
#' @param tol Numeric; \code{uniroot()} tolerance (default 1e-6).
#' @param tn_coarse_by Integer; coarse grid step size (default 100L).
#' @param tn_cap Integer; hard N search cap (default 1e6).
#' @param tn_cap_multiplier Numeric; grid expansion factor (default 2).
#'
#' @return An object of class \code{"wald_power_fit"}.
#' @export
wald_power_fit <- function(sig, Ns,
                           beta0_fixed       = NULL,
                           alpha             = 0.05,
                           vcov_type         = c("observed", "sandwich"),
                           target_n_type     = c("decimal", "integer"),
                           tol               = 1e-6,
                           tn_coarse_by      = 100L,
                           tn_cap            = 1e6L,
                           tn_cap_multiplier = 2) {

  target_n_type <- match.arg(target_n_type)
  vcov_type     <- match.arg(vcov_type)
  stopifnot(length(sig) == length(Ns))

  # resolve beta0_fixed
  if (isTRUE(beta0_fixed)) {
    beta0_fixed_val <- abs(stats::qnorm(alpha))
    beta0_is_free   <- FALSE
  } else if (!is.null(beta0_fixed)) {
    beta0_fixed_val <- as.numeric(beta0_fixed)
    beta0_is_free   <- FALSE
  } else {
    beta0_fixed_val <- NULL
    beta0_is_free   <- TRUE
  }

  # starting values via standard probit GLM on sqrt(N)
  betas_start <- abs(stats::coef(
    stats::glm(sig ~ sqrt(Ns), family = stats::binomial("probit"))
  ))

  if (!beta0_is_free) {
    par_start <- betas_start[2L]
    lower_par <- 0
  } else {
    par_start <- betas_start
    lower_par <- c(0, 0)
  }

  trial <- 0L
  est   <- NULL
  repeat {
    noise <- runif(length(par_start), min = -.1, max = .1) *
      c(1/5, 1/10)[seq_along(par_start)] * trial
    start <- abs(par_start + noise)
    est <- try(
      nlminb(start     = start,
             lower     = lower_par,
             objective = .wald_nll,
             Ns        = Ns,
             sig       = sig,
             beta0_fixed_val = beta0_fixed_val,
             vec       = FALSE,
             control   = list(rel.tol  = 1e-12,
                              abs.tol  = 1e-30,
                              eval.max = 1e3)),
      silent = TRUE
    )
    if (!inherits(est, "try-error") && est$convergence != 1L) break
    if (trial > 20L) break
    trial <- trial + 1L
  }

  converged <- !inherits(est, "try-error") && (est$convergence == 0L)

  if (converged) {
    if (beta0_is_free) {
      beta0 <- est$par[1L]; beta1 <- est$par[2L]
    } else {
      beta0 <- beta0_fixed_val; beta1 <- est$par[1L]
    }
  } else {
    beta0 <- NA_real_; beta1 <- NA_real_
  }

  structure(
    list(
      beta0             = beta0,
      beta1             = beta1,
      beta0_is_free     = beta0_is_free,
      beta0_fixed_val   = beta0_fixed_val,
      converged         = converged,
      nlminb_fit        = est,
      alpha             = alpha,
      vcov_type         = vcov_type,
      target_n_type     = target_n_type,
      tol               = tol,
      tn_coarse_by      = as.integer(tn_coarse_by),
      tn_cap            = as.integer(tn_cap),
      tn_cap_multiplier = tn_cap_multiplier,
      Ns                = Ns,
      sig               = sig
    ),
    class = "wald_power_fit"
  )
}

# ---------- S3 methods --------------------------------------------------------

#' @export
print.wald_power_fit <- function(x, digits = 4, ...) {
  cat("wald_power_fit\n")
  cat("  beta0     :", if (x$beta0_is_free) "estimated" else "fixed", "\n")
  cat("  vcov_type :", x$vcov_type, "\n")
  cat("  converged :", x$converged, "\n")
  cat("  n obs     :", length(x$Ns), "\n\n")
  cat("Coefficients:\n")
  print(round(c(beta0 = x$beta0, beta1 = x$beta1), digits))
  invisible(x)
}

#' @export
coef.wald_power_fit <- function(object, ...) {
  c(beta0 = object$beta0, beta1 = object$beta1)
}

#' Log-likelihood of a Wald power model
#'
#' Bernoulli log-likelihood at the estimates (\code{NA} if the fit did not
#' converge); \code{df} is 2 with a free \code{beta0} and 1 otherwise.
#' Allows \code{AIC()} and \code{BIC()} across power-model families.
#'
#' @param object A \code{wald_power_fit} object.
#' @param ... Ignored.
#' @return Object of class \code{"logLik"}.
#' @export
logLik.wald_power_fit <- function(object, ...) {
  val <- if (object$converged) {
    -.wald_nll(if (object$beta0_is_free) c(object$beta0, object$beta1) else object$beta1,
               Ns = object$Ns, sig = object$sig,
               beta0_fixed_val = object$beta0_fixed_val)
  } else {
    NA_real_
  }
  structure(val, df = 1L + object$beta0_is_free, nobs = length(object$sig),
            class = "logLik")
}

#' Predict P(N) from a wald_power_fit
#'
#' @param object A \code{wald_power_fit} object.
#' @param N Numeric vector of sample sizes.
#' @param newdata Alias for \code{N}.
#' @param ... Ignored.
#' @export
predict.wald_power_fit <- function(object, newdata = NULL, N = NULL, ...) {
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")
  .wald_P(object$beta0, object$beta1, N_interest)
}

#' One-sided lower-bound CI for P(N) from a wald_power_fit
#'
#' Computes the delta-method SE using either the sandwich estimator
#' \eqn{\hat{V} = H^{-1} I H^{-1} / n} (\code{vcov_type = "sandwich"}) or the
#' observed Fisher information \eqn{\hat{V} = H^{-1} / n}
#' (\code{vcov_type = "observed"}).  One-sided lower bound uses
#' \code{qnorm(1 - alpha)}.
#'
#' @param object A \code{wald_power_fit} object.
#' @param N Numeric vector of sample sizes.
#' @param newdata Alias for \code{N}.
#' @param alpha One-sided alpha; default \code{object$alpha}.
#' @param vcov_type \code{"sandwich"} or \code{"observed"};
#'   default \code{object$vcov_type}.
#' @param ... Ignored.
#'
#' @return A named list (one element per alpha) of data.frames with columns
#'   \code{N}, \code{alpha}, \code{P}, \code{P_lb}, \code{P_ub}.
#' @export
confint.wald_power_fit <- function(object,
                                   N = NULL, newdata = NULL,
                                   alpha     = object$alpha,
                                   vcov_type = object$vcov_type,
                                   ...) {
  vcov_type  <- match.arg(vcov_type, c("sandwich", "observed"))
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")
  if (any(is.na(c(object$beta0, object$beta1)))) {
    na_df <- data.frame(N = N_interest, alpha = alpha[1L],
                        P = NA_real_, P_lb = NA_real_, P_ub = NA_real_)
    return(stats::setNames(list(na_df), paste0("alpha_", alpha[1L])))
  }

  n        <- length(object$Ns)
  par_free <- if (object$beta0_is_free) {
    c(object$beta0, object$beta1)
  } else {
    object$beta1
  }

  # sandwich vcov: (H^{-1} I H^{-1}) / n
  H <- numDeriv::hessian(
    func = .wald_nll, x = par_free,
    Ns = object$Ns, sig = object$sig,
    beta0_fixed_val = object$beta0_fixed_val, vec = FALSE
  ) / n

  J <- numDeriv::jacobian(
    func = .wald_nll, x = par_free,
    Ns = object$Ns, sig = object$sig,
    beta0_fixed_val = object$beta0_fixed_val, vec = TRUE
  )
  I_outer <- cov(J)

  Hinv <- solve(H)

  if (vcov_type == "sandwich") {
    J       <- numDeriv::jacobian(
      func = .wald_nll, x = par_free,
      Ns = object$Ns, sig = object$sig,
      beta0_fixed_val = object$beta0_fixed_val, vec = TRUE
    )
    I_outer <- cov(J)
    V       <- (Hinv %*% I_outer %*% Hinv) / n
  } else {
    # observed Fisher information: V = H^{-1} / n
    V <- Hinv / n
  }

  # gradient of P wrt free params via delta method
  b0  <- object$beta0
  b1  <- object$beta1
  sqN <- sqrt(N_interest)
  phi_lo <- stats::dnorm(-b0 + b1 * sqN)
  phi_hi <- stats::dnorm( b0 + b1 * sqN)

  if (object$beta0_is_free) {
    # dP/db0 = -phi_lo - phi_hi
    # dP/db1 = (phi_lo - phi_hi) * sqN
    G <- cbind(
      dP_db0 = -phi_lo - phi_hi,
      dP_db1 =  (phi_lo - phi_hi) * sqN
    )
  } else {
    G <- matrix((phi_lo - phi_hi) * sqN, ncol = 1L,
                dimnames = list(NULL, "dP_db1"))
  }

  SE_P <- vapply(seq_along(N_interest), function(i) {
    g <- matrix(G[i, ], nrow = 1L)
    sqrt(pmax(as.numeric(g %*% V %*% t(g)), 0))
  }, numeric(1L))

  P_hat <- .wald_P(b0, b1, N_interest)

  out_list <- vector("list", length(alpha))
  names(out_list) <- paste0("alpha_", alpha)

  for (j in seq_along(alpha)) {
    a <- as.numeric(alpha[j])
    z <- stats::qnorm(1 - a)
    out_list[[j]] <- data.frame(
      N     = N_interest,
      alpha = a,
      P     = P_hat,
      P_lb  = pmax(P_hat - z * SE_P, 0),
      P_ub  = pmin(P_hat + z * SE_P, 1)
    )
  }
  out_list
}

# ---------- target N ----------------------------------------------------------

#' Minimal N achieving a target power from a wald_power_fit
#'
#' Identical coarse-to-fine + \code{uniroot} logic as \code{glm_target_n()}.
#'
#' @param fit A \code{wald_power_fit} object.
#' @param p_target Single numeric power target in (0, 1).
#' @param alpha One-sided alpha; used when \code{mode = "lower_bound"}.
#' @param vcov_type \code{"sandwich"} or \code{"observed"};
#'   default \code{fit$vcov_type}.
#' @param mode \code{"lower_bound"} (default) or \code{"point"}.
#'
#' @return A list with elements \code{N}, \code{converged}, \code{interval},
#'   \code{reason}.
#' @export
wald_target_n <- function(fit, p_target,
                          alpha     = fit$alpha,
                          vcov_type = fit$vcov_type,
                          mode      = c("lower_bound", "point")) {
  mode      <- match.arg(mode)
  vcov_type <- match.arg(vcov_type, c("sandwich", "observed"))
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
      as.numeric(confint(fit, N = N_grid,
                         alpha = alpha,
                         vcov_type = vcov_type)[[1L]]$P_lb)
    }
  }

  upper     <- max(10L * coarse_by, 10L * ceiling(max(fit$Ns)))
  upper     <- min(upper, cap_hard)
  first_hit <- NA_integer_

  repeat {
    coarse_N <- seq.int(2L, upper, by = coarse_by)
    cv       <- curve_on(coarse_N)
    pos      <- which(cv >= p_target)
    if (length(pos)) { first_hit <- min(pos); break }
    if (upper >= cap_hard) {
      warning("wald_target_n(): reached tn_cap; returning NA.")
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

  if (!decimal) {
    Nfine <- seq.int(lo2, hi2, by = 1L)
    cv    <- curve_on(Nfine)
    pos   <- which(cv >= p_target)
    Nsol  <- if (length(pos)) Nfine[min(pos)] else NA_real_
    return(list(N = Nsol, converged = is.finite(Nsol),
                interval = c(lo2, hi2), reason = "integer"))
  }

  f <- function(N) {
    if (mode == "point") predict(fit, N) - p_target
    else confint(fit, N, alpha = alpha,
                 vcov_type = vcov_type)[[1L]]$P_lb - p_target
  }

  fa <- f(lo2); fb <- f(hi2)
  if (!is.finite(fa) || !is.finite(fb) || fa * fb > 0) {
    warning("wald_target_n(): local decimal bracket failed; returning NA.")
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

#' Fit, predict, and invert Wald power curve (one-step wrapper)
#'
#' @param sig Binary 0/1 vector.
#' @param Ns Numeric vector of observed sample sizes.
#' @param N_interest Numeric vector of N values for P / CI output.
#' @param P_interest Numeric vector of target power levels for N inversion
#'   (same length as \code{N_interest}).
#' @param alpha One-sided CI level (default 0.05).
#' @param beta0_fixed \code{NULL} (estimate freely); \code{TRUE} to fix to
#'   \code{abs(qnorm(alpha))}; or a numeric value.
#' @param vcov_type \code{"sandwich"} (default) or \code{"observed"}.
#' @param target_n_type \code{"decimal"} (default) or \code{"integer"}.
#' @param tol \code{uniroot()} tolerance (default 1e-6).
#' @param tn_coarse_by Integer; coarse grid step size (default 100L).
#' @param tn_cap Integer; hard N search cap (default 1e6).
#' @param tn_cap_multiplier Numeric; grid expansion factor (default 2).
#'
#' @return A \code{data.frame} with columns \code{P}, \code{P_LB},
#'   \code{N_est}, \code{N_est_LB}.
#' @export
FitAndPredict_Wald <- function(sig,
                               Ns,
                               N_interest,
                               P_interest,
                               alpha             = 0.05,
                               beta0_fixed       = NULL,
                               vcov_type         = c("observed", "sandwich"),
                               target_n_type     = c("decimal", "integer"),
                               tol               = 1e-6,
                               tn_coarse_by      = 100L,
                               tn_cap            = 1e6L,
                               tn_cap_multiplier = 2) {

  stopifnot(length(N_interest) == length(P_interest))
  target_n_type <- match.arg(target_n_type)
  vcov_type     <- match.arg(vcov_type)

  fit <- suppressWarnings(
    wald_power_fit(
      sig               = sig,
      Ns                = Ns,
      beta0_fixed       = beta0_fixed,
      alpha             = alpha,
      vcov_type         = vcov_type,
      target_n_type     = target_n_type,
      tol               = tol,
      tn_coarse_by      = tn_coarse_by,
      tn_cap            = tn_cap,
      tn_cap_multiplier = tn_cap_multiplier
    )
  )

  ci_out <- confint(fit, N = N_interest, alpha = alpha, vcov_type = vcov_type)
  ci_df  <- ci_out[[1L]]
  P_est  <- ci_df$P
  P_LB   <- ci_df$P_lb

  find_target <- function(p) {
    res_pt <- wald_target_n(fit, p_target = p, alpha = alpha,
                            vcov_type = vcov_type, mode = "point")
    res_lb <- wald_target_n(fit, p_target = p, alpha = alpha,
                            vcov_type = vcov_type, mode = "lower_bound")
    c(N_point = res_pt$N, N_LB = res_lb$N)
  }

  unique_P  <- unique(P_interest)
  NN_unique <- vapply(unique_P, find_target, numeric(2L))
  NN        <- NN_unique[, match(P_interest, unique_P), drop = FALSE]

  data.frame(
    N_interest = N_interest,
    P_interest = P_interest,
    P          = P_est,
    P_LB       = P_LB,
    N_est      = NN[1L, ],
    N_est_LB   = NN[2L, ]
  )
}
