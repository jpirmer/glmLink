#' Fit (noncentral) chi-square GLM-like model with candidate-scanned starts
#'
#' @import stats
#' @param sig Integer 0/1 vector (same length as \code{Ns}).
#' @param Ns Numeric vector of sample sizes.
#' @param df Degrees of freedom of the chi-square test.
#' @param beta0_fixed NULL to estimate \eqn{\beta_0}; numeric to fix it;
#'   or **TRUE** to auto-fix at \code{qchisq(.95, df)} (convenience).
#' @param control Control list from \code{nchisq_control()}.
#'   The \code{probit_fallback} flag toggles whether probit-derived candidates are added
#'   to the slope scan. No separate probit “retry” phase is needed anymore.
#' @param start Optional start: if \code{beta0_fixed=NULL}, length-2
#'   \code{c(beta0, beta1_param)}; else length-1 slope start. If provided,
#'   the candidate scan is skipped (we trust the user input).
#' @return An \code{"nchisq_fit"} object (see \code{coef()}, \code{vcov()} methods).
#' @export
nchisq_fit <- function(sig, Ns, df,
                       beta0_fixed = NULL,
                       control = nchisq_control(),
                       start = NULL) {

  # --- early check ------------------------------------------------------------
  stopifnot(length(sig) == length(Ns))
  if (any(!is.finite(Ns))) stop("`Ns` contains non-finite values.")
  if (any(Ns < 1)) stop("`Ns` must be >= 1. Found values below 1.")
  if (isTRUE(beta0_fixed)) beta0_fixed <- stats::qchisq(.95, df = df)

  # Objectives on FREE parameter spaces
  obj_free2 <- function(par2) .nchisq_nll(par2, Ns = Ns, df = df, sig = sig,
                                          param_link = control$param_link)
  obj_free1 <- function(p1)   .nchisq_nll(c(beta0_fixed, p1), Ns = Ns, df = df,
                                          sig = sig,
                                          param_link = control$param_link)

  # Simple base start (kept small-but-not-flat)
  base_start <- .nchisq_make_base_start(beta0_fixed, df, control$param_link)

  # If user supplied a start, use it. Otherwise: always do a tiny slope-scan first.
  if (is.null(start)) {
    if (is.null(beta0_fixed)) {
      # Two-parameter case: scan ONLY the slope while holding beta0 at qchisq(.95, df),
      # then start 2D optimization at (beta0_base, best_slope).
      b0_for_scan <- stats::qchisq(.95, df = df)
      best_slope  <- .nchisq_pick_best_slope_start(
        slope_start = base_start[2],
        beta0_val   = b0_for_scan,
        Ns = Ns, df = df, sig = sig, control = control
      )
      start <- c(b0_for_scan, best_slope)
    } else {
      # Slope-only case: scan slope with fixed beta0
      best_slope <- .nchisq_pick_best_slope_start(
        slope_start = base_start[1],
        beta0_val   = beta0_fixed,
        Ns = Ns, df = df, sig = sig, control = control
      )
      start <- best_slope
    }
  }

  # Single optimizer run from the best candidate
  fit1 <- .nchisq_try_fit_once(start, beta0_fixed, obj_free2, obj_free1, Ns,
                               df, sig, control)
  if (fit1$ok) return(.nchisq_finalize_fit(fit1$par, beta0_fixed, Ns, df,
                                           sig, control))

  warning("Optimization failed even after candidate-scanned start.")
  .nchisq_fail_fit(beta0_fixed)
}

# --- internals used by fit() --------------------------------------------------

#' Internal: simple, readable base starts
#' - identity-link: slope = 1e-4 to avoid flatness
#' - log-link:      slope_param = log(1e-4) to avoid -Inf region
#' - if beta0 is free, start beta0 at qchisq(.95, df)
#' @keywords internal
.nchisq_make_base_start <- function(beta0_fixed, df, param_link) {
  b0 <- if (is.null(beta0_fixed)) stats::qchisq(.95, df = df) else beta0_fixed
  b1 <- if (param_link == "identity") 1e-4 else log(1e-4)
  if (is.null(beta0_fixed)) c(b0, b1) else b1
}

#' Internal: run one nlminb() and perform basic acceptance checks
#' @keywords internal
.nchisq_try_fit_once <- function(start, beta0_fixed, obj_free2, obj_free1, Ns,
                                 df, sig, control) {
  opt <- try(
    if (is.null(beta0_fixed)) {
      stats::nlminb(start = start, objective = obj_free2,
                    control = list(rel.tol = 1e-8, maxit = control$maxit))
    } else {
      stats::nlminb(start = start[1], objective = obj_free1,
                    control = list(rel.tol = 1e-8, maxit = control$maxit))
    },
    silent = TRUE
  )
  if (inherits(opt, "try-error")) return(list(ok = FALSE))
  if (opt$convergence != 0 || !is.finite(opt$objective)) return(list(ok = FALSE))

  conv <- .nchisq_convergence_ok(opt$par, beta0_fixed, Ns, df, sig, control)
  if (!conv$ok) return(list(ok = FALSE, diag = conv))

  list(ok = TRUE, par = opt$par, diag = conv)
}

#' Internal: probit-based slope suggestions (just for candidate generation)
#' @keywords internal
.nchisq_probit_slope <- function(sig, Ns) {
  fit <- try(stats::glm(sig ~ Ns, family = stats::binomial("probit")),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(NA_real_)
  co <- suppressWarnings(stats::coef(fit))
  if (!all(is.finite(co))) return(NA_real_)
  abs(unname(co[2]))
}

#' Internal: tiny candidate set for slope; include base + (optional) probit-based
#' @keywords internal
.nchisq_slope_candidates <- function(param_link, slope_start,
                                     probit_slope = NA_real_,
                                     use_probit = TRUE) {
  if (param_link == "log") {
    cand <- c(seq(-25, -15, 3), seq(-12.5, -5, 1.5), seq(-4, -1.5, .75))
    if (use_probit && is.finite(probit_slope) && probit_slope > 0) {
      cand <- c(cand, log(5 * probit_slope), log(10 * probit_slope))
    }
  } else {
    cand <- exp(c(seq(-25, -15, 3), seq(-12.5, -5, 1.5), seq(-4, -1.5, .75)))
    if (use_probit && is.finite(probit_slope) && probit_slope > 0) {
      cand <- c(cand, 5 * probit_slope, 10 * probit_slope)
    }
  }
  unique(c(cand, slope_start))
}

#' Internal: pick best slope by cheap NLL scan (no optimizer here)
#' @keywords internal
.nchisq_pick_best_slope_start <- function(slope_start, beta0_val, Ns, df,
                                          sig, control) {
  ps <- if (isTRUE(control$probit_fallback)) .nchisq_probit_slope(sig, Ns) else NA_real_
  cand <- .nchisq_slope_candidates(control$param_link, slope_start,
                                   probit_slope = ps,
                                   use_probit = isTRUE(control$probit_fallback))
  nlls <- vapply(cand, function(p1)
    .nchisq_nll(c(beta0_val, p1), Ns = Ns, df = df, sig = sig,
                param_link = control$param_link),
    numeric(1))
  cand[which.min(nlls)]
}

#' Internal: finalize fit object (store native params; vcov computed on demand)
#'
#' @description
#' Stores **native** coefficients (estimation space). The variance-covariance
#' is **not** computed here to keep fitting fast; it is computed lazily when
#' \code{vcov()} is called the first time.
#'
#' @keywords internal
.nchisq_finalize_fit <- function(par_free, beta0_fixed, Ns, df, sig, control) {
  # estimates on native scale
  if (is.null(beta0_fixed)) {
    est_native <- c(beta0 = par_free[1], beta1_param = par_free[2])
    beta0_is_free <- TRUE
  } else {
    est_native <- c(beta0 = beta0_fixed, beta1_param = par_free[1])
    beta0_is_free <- FALSE
  }

  # compute vcov in FREE native parameter space using selected type
  vcov_native <- .nchisq_vcov_native_compute(
    est_native = est_native,
    beta0_is_free = beta0_is_free,
    Ns = Ns, df = df, sig = sig,
    control = control
  )

  out <- list(
    est_full_native = est_native,
    vcov_native     = vcov_native,
    beta0_is_free   = beta0_is_free,
    control  = control,
    param_link = control$param_link,
    Ns = Ns, sig = sig, df = df
  )
  class(out) <- "nchisq_fit"
  out
}

#' Internal: compute native vcov via numeric Hessian (called on-demand)
#' @keywords internal
.nchisq_vcov_native_compute <- function(est_native, beta0_is_free, Ns, df, sig, control) {
  n <- length(Ns)
  par_free <- if (beta0_is_free) c(est_native["beta0"], est_native["beta1_param"])
  else               est_native["beta1_param"]

  # (1/n) * Hessian of (sum loglik) w.r.t FREE params
  H <- -(1/n) * numDeriv::hessian(
    func = function(p) .nchisq_loglik_sum_free(p, Ns, df, sig,
                                               beta0_fixed = if (beta0_is_free) NULL else est_native["beta0"],
                                               param_link = control$param_link),
    x = par_free
  )

  if (control$vcov_type == "observed") {
    # naive observed information: Var ≈ H^{-1}
    vc <- 1/n * tryCatch(solve(H), error = function(e) {
      diag(NA_real_, ifelse(beta0_is_free, yes = 2L, no = 1L))
    })
    return(vc)
  }

  # robust ("sandwich") like implementation:
  # I = cov(scores), where scores = jacobian of ll_vec wrt FREE params (n x p)
  J <- numDeriv::jacobian(
    func = function(p) .nchisq_ll_vec_free(p, Ns, df, sig,
                                           beta0_fixed = if (beta0_is_free) NULL else est_native["beta0"],
                                           param_link = control$param_link),
    x = par_free
  ) # returns n x p
  I_emp <- stats::cov(J)  # p x p

  Hinv <- tryCatch(solve(H), error = function(e) {
    return(matrix(NA_real_, nrow = ncol(H), ncol = ncol(H)))
  })
  vc <- tryCatch(Hinv %*% I_emp %*% Hinv / n, error = function(e) {
    diag(NA_real_, nrow = ncol(Hinv))
  })
  vc
}


#' Internal: transform native -> interpretable coefficients (no caching)
#'
#' @param est_native named numeric, c(beta0, beta1_param).
#' @param vcov_native vcov of FREE native params (2x2 or 1x1).
#' @param param_link "identity" or "log".
#' @param beta0_is_free logical; TRUE if beta0 was estimated.
#' @return list with \code{coef} and \code{vcov} on interpretable scale.
#' @keywords internal
.nchisq_transform_now <- function(est_native, vcov_native, param_link, beta0_is_free) {
  beta0 <- est_native["beta0"]
  bpar  <- est_native["beta1_param"]
  beta1 <- if (param_link == "identity") bpar else exp(bpar)

  coef_tr <- c(beta0 = beta0, beta1 = beta1)

  # Jacobian J w.r.t. FREE native params (matches vcov_native order)
  if (beta0_is_free) {
    if (param_link == "identity") {
      J <- matrix(c(1,0, 0,1), nrow = 2, byrow = TRUE,
                  dimnames = list(c("beta0","beta1"), c("beta0","beta1_param")))
    } else {
      J <- matrix(c(1,0, 0,exp(bpar)), nrow = 2, byrow = TRUE,
                  dimnames = list(c("beta0","beta1"), c("beta0","beta1_param")))
    }
  } else {
    if (param_link == "identity") {
      J <- matrix(1, nrow = 1, ncol = 1, dimnames = list("beta1","beta1_param"))
    } else {
      J <- matrix(exp(bpar), nrow = 1, ncol = 1, dimnames = list("beta1","beta1_param"))
    }
  }

  vcov_tr <- tryCatch(J %*% vcov_native %*% t(J),
                      error = function(e) {
                        m <- matrix(NA_real_, nrow = nrow(J), ncol = nrow(J))
                        dimnames(m) <- list(rownames(J), rownames(J)); m
                      })
  list(coef = coef_tr, vcov = vcov_tr)
}

#' Internal: failure-return with NA parameter(s)
#' @keywords internal
.nchisq_fail_fit <- function(beta0_fixed) {
  if (is.null(beta0_fixed)) {
    est_native <- c(beta0 = NA_real_, beta1_param = NA_real_)
    vc <- matrix(NA_real_, 2, 2, dimnames = list(c("beta0","beta1_param"),
                                                 c("beta0","beta1_param")))
    beta0_is_free <- TRUE
  } else {
    est_native <- c(beta0 = beta0_fixed, beta1_param = NA_real_)
    vc <- matrix(NA_real_, 1, 1, dimnames = list("beta1_param","beta1_param"))
    beta0_is_free <- FALSE
  }
  out <- list(est_full_native = est_native, vcov_native = vc,
              beta0_is_free = beta0_is_free,
              control = NULL, Ns = NULL, sig = NULL, df = NULL,
              param_link = NA_character_)
  class(out) <- "nchisq_fit"
  out
}
