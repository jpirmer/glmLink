# --- R/nchisq_predict_confint_targetN.R --------------------------------------
# Updates made:
# - "numeric" mode now uses numDeriv::jacobian for the FULL gradient wrt FREE params.
# - "analytical" mode keeps fast semi-analytical gradients (analytic in beta0, chain rule for bpar).
# - Works for param_link = "identity" and "log".
# - confint() returns a LIST of data.frames (one per alpha), each with N and alpha columns.
# - S3 methods: predict.nchisq_fit() and confint.nchisq_fit().
# - Target-N supports integer grid and decimal (uniroot).

# ---------- helpers (internal) ------------------------------------------------

#' Internal: P(N) on native scale (vectorized over N)
#' @keywords internal
.nchisq_P_of_N <- function(beta0, bpar, N, df, param_link) {
  lam <- .nchisq_lambda(bpar, N, param_link)
  P   <- stats::pchisq(q = beta0, df = df, ncp = lam, lower.tail = FALSE)
  pmin(pmax(P, .Machine$double.eps), 1 - .Machine$double.eps)
}

#' Internal: gradient of P wrt FREE native params
#'
#' If deriv_method = "numeric": use numDeriv::jacobian on the FREE parameter space.
#'   - If beta0 is free: jacobian w.r.t. c(beta0, bpar)  → matrix (len(N) x 2)
#'   - If beta0 fixed:  jacobian w.r.t. bpar only        → matrix (len(N) x 1)
#'
#' If deriv_method = "analytical": analytic dP/dbeta0 and chain-rule for dP/dbpar
#' via a tiny central difference in lambda (semi-analytic; fast & stable).
#'
#' Columns order matches FREE params; this must match the order of vcov(fit, transformed=FALSE).
#'
#' @param beta0,bpar native params
#' @param N numeric vector
#' @param df integer df
#' @param param_link "identity"|"log"
#' @param beta0_is_free logical
#' @param deriv_method "numeric"|"analytical"
#' @return matrix nrow=length(N), ncol=1 or 2
#' @keywords internal
.nchisq_gradP <- function(beta0, bpar, N, df, param_link, beta0_is_free,
                          deriv_method = c("numeric","analytical")) {
  deriv_method <- match.arg(deriv_method)

  if (deriv_method == "numeric") {
    # --- PURE numDeriv route on FREE params ----------------------------------
    if (isTRUE(beta0_is_free)) {
      P_fun_par <- function(par) .nchisq_P_of_N(par[1], par[2], N, df, param_link)
      numDeriv::jacobian(func = P_fun_par, x = c(beta0, bpar))
    } else {
      P_fun_bpar <- function(b) .nchisq_P_of_N(beta0, b, N, df, param_link)
      numDeriv::jacobian(func = P_fun_bpar, x = bpar)  # len(N) x 1
    }
  } else {
    # --- SEMI-ANALYTICAL route (fast) ----------------------------------------
    lam  <- .nchisq_lambda(bpar, N, param_link)
    # analytic derivative wrt beta0:
    dP_db0 <- -stats::dchisq(x = beta0, df = df, ncp = lam)

    # dP/dlambda via small central difference in lambda
    hL   <- 1e-6 * pmax(1, abs(lam))
    PmL  <- stats::pchisq(q = beta0, df = df, ncp = lam - hL, lower.tail = FALSE)
    PpL  <- stats::pchisq(q = beta0, df = df, ncp = lam + hL, lower.tail = FALSE)
    dP_dlam <- (PpL - PmL) / (2*hL)

    # dlambda/dbpar:
    dlam_dbpar <- if (param_link == "identity") (N - 1) else exp(bpar) * (N - 1)

    dP_dbpar <- dP_dlam * dlam_dbpar

    if (isTRUE(beta0_is_free)) cbind(dP_db0, dP_dbpar) else matrix(dP_dbpar, ncol = 1L)
  }
}

# ---------- PREDICT -----------------------------------------------------------

#' Predict P(N) from a fitted nchisq model
#' @param fit object from \code{nchisq_fit()}
#' @param N_interest numeric vector of N values (integer or decimal)
#' @return numeric vector of power values
#' @export
nchisq_predict <- function(fit, N_interest) {
  beta0 <- fit$est_full_native["beta0"]
  bpar  <- fit$est_full_native["beta1_param"]
  .nchisq_P_of_N(beta0, bpar, N_interest, df = fit$df, param_link = fit$param_link)
}

#' @export
predict.nchisq_fit <- function(object, newdata = NULL, N = NULL, ...) {
  # Allow both predict(fit, N=) and predict(fit, newdata=)
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")
  nchisq_predict(object, N_interest)
}

# ---------- CONFINT -----------------------------------------------------------

#' Confidence intervals for P(N)
#'
#' @param fit object from \code{nchisq_fit()}
#' @param N_interest numeric vector of N values
#' @param alpha numeric vector of Type I error levels (default: \code{fit$control$default_alpha})
#' @return list of data.frames, one per alpha, each with columns: N, alpha, P, P_lb, P_ub
#' @export
nchisq_confint <- function(fit, N_interest, alpha = fit$control$default_alpha) {
  method <- fit$control$ci_method
  if (method %in% c("bootstrap","profile")) {
    stop("CI method '", method, "' not implemented yet. Use 'delta' or 'logit-delta' for now.")
  }

  # 1) Point predictions
  P_hat <- nchisq_predict(fit, N_interest)

  # 2) Gradient wrt FREE native params (numeric = numDeriv; analytical = semi-analytic)
  beta0 <- fit$est_full_native["beta0"]
  bpar  <- fit$est_full_native["beta1_param"]
  Vnat <- vcov(fit, transformed = FALSE)
  beta0_is_free <- (ncol(Vnat) == 2L)

  G <- .nchisq_gradP(beta0, bpar, N_interest, df = fit$df,
                     param_link = fit$param_link,
                     beta0_is_free = beta0_is_free,
                     deriv_method  = fit$control$deriv_method)

  # 3) Delta-method SEs: SE_i = sqrt(g_i^T V g_i)
  SE <- vapply(seq_along(N_interest), function(i) {
    gi <- matrix(G[i, ], nrow = 1L)
    sqrt(gi %*% Vnat %*% t(gi))
  }, numeric(1L))

  # 4) Build one data.frame per alpha → return LIST (easy to melt)
  out_list <- vector("list", length(alpha))
  names(out_list) <- paste0("alpha_", alpha)

  for (j in seq_along(alpha)) {
    a <- as.numeric(alpha[j])

    if (fit$control$sides == "two.sided") {
      z <- stats::qnorm(1 - a/2)
      if (method == "delta") {
        lb <- pmax(P_hat - z * SE, 0)
        ub <- pmin(P_hat + z * SE, 1)
      } else { # "logit-delta"
        g   <- stats::qlogis(P_hat)
        dg  <- 1 / (P_hat * (1 - P_hat))
        SEg <- SE * dg
        lb  <- stats::plogis(g - z * SEg)
        ub  <- stats::plogis(g + z * SEg)
      }
    } else { # one.sided → lower-bound only, upper = 1
      z <- stats::qnorm(1 - a)
      if (method == "delta") {
        lb <- pmax(P_hat - z * SE, 0)
        ub <- rep(1, length(P_hat))
      } else {
        g   <- stats::qlogis(P_hat)
        dg  <- 1 / (P_hat * (1 - P_hat))
        SEg <- SE * dg
        lb  <- stats::plogis(g - z * SEg)
        ub  <- rep(1, length(P_hat))
      }
    }

    out_list[[j]] <- data.frame(
      N     = N_interest,
      alpha = rep(a, length(N_interest)),
      P     = P_hat,
      P_lb  = lb,
      P_ub  = ub
    )
  }

  out_list
}

#' @export
confint.nchisq_fit <- function(object, parm = NULL, level = NULL,
                               N = NULL, newdata = NULL,
                               alpha = object$control$default_alpha, ...) {
  N_interest <- if (!is.null(N)) N else newdata
  if (is.null(N_interest)) stop("Provide N via `N=` or `newdata=`.")
  nchisq_confint(fit = object, N_interest = N_interest, alpha = alpha)
}


# --- TARGET N (coarse-to-fine; unified for decimal/integer) -------------------

#' Minimal N achieving a target power (coarse-to-fine; decimal or integer)
#'
#' @description
#' Finds the minimal sample size \eqn{N} such that the **point estimate** \eqn{P(N)}
#' or the **lower CI bound** \eqn{P_{LB}(N)} crosses a target power \code{p_target}.
#' The method first performs a **coarse global scan** (step = \code{tn_coarse_by})
#' to obtain a bracket and then refines **locally**:
#' \itemize{
#'   \item If \code{control$target_n_type == "decimal"}: a local \code{uniroot()} inside an
#'         automatically widened bracket is used.
#'   \item If \code{control$target_n_type == "integer"}: a local integer grid with step 1.
#' }
#'
#' @param fit object from \code{nchisq_fit()} (must carry its \code{control}).
#' @param p_target single target power in (0,1).
#' @param alpha Type I level used when \code{mode="lower_bound"} (ignored for \code{mode="point"}).
#' @param mode \code{"lower_bound"} (conservative) or \code{"point"}.
#'
#' @return list with elements:
#'   \itemize{
#'     \item \code{N}: minimal N (decimal or integer); \code{NA} on failure
#'     \item \code{converged}: logical
#'     \item \code{interval}: numeric length-2 with the final bracket used
#'     \item \code{reason}: character summary ("decimal", "integer", "no bracket", "cap hit")
#'   }
#' @export
nchisq_target_n <- function(fit, p_target,
                            alpha = fit$control$default_alpha,
                            mode = c("lower_bound","point")) {
  mode <- match.arg(mode)
  stopifnot(length(p_target) == 1L, is.finite(p_target), p_target > 0, p_target < 1)

  ctrl <- fit$control
  decimal <- (ctrl$target_n_type == "decimal")
  coarse_by <- ctrl$tn_coarse_by
  cap_mult  <- ctrl$tn_cap_multiplier
  cap_hard  <- ctrl$tn_cap

  # helper to evaluate the curve on a vector of N
  curve_on <- function(N_grid) {
    if (mode == "point") {
      as.numeric(predict(fit, N = N_grid))
    } else {
      as.numeric(confint(fit, N = N_grid, alpha = alpha)[[1L]]$P_lb)
    }
  }

  # ---- coarse scan to find first index where curve >= p_target ----------------
  # start upper bound proportional to data range, but at least 10*coarse_by
  upper <- max(10L * coarse_by, 10L * ceiling(max(fit$Ns)))
  upper <- min(upper, cap_hard)
  first_hit <- NA_integer_

  repeat {
    # needs to start with 2
    coarse_N <- seq.int(2L, upper, by = coarse_by)
    cv <- curve_on(coarse_N)
    # first index with crossing
    pos <- which(cv >= p_target)
    if (length(pos)) {
      first_hit <- min(pos)
      break
    }
    # need to expand? stop if cap reached
    if (upper >= cap_hard) {
      warning("nchisq_target_n(): reached tn_cap without bracketing the target; returning NA.")
      return(list(N = NA_real_, converged = FALSE, interval = c(1, upper), reason = "cap hit"))
    }
    new_upper <- as.integer(ceiling(upper * cap_mult))
    if (new_upper <= upper) new_upper <- upper + coarse_by
    upper <- min(new_upper, cap_hard)
  }

  # bracket from coarse grid: [lo, hi] around the first_hit
  if (first_hit == 1L) {
    lo <- 2L
    hi <- coarse_N[1L]
  } else {
    lo <- coarse_N[first_hit - 1L]
    hi <- coarse_N[first_hit]
  }

  # compute a small local safety window around [lo, hi]
  # window := max(2, min(50, round(0.1 * tn_coarse_by)))
  # rationale: avoid boundary numeric issues; scales with coarse step but bounded
  window <- max(2L, min(50L, as.integer(round(0.1 * coarse_by))))
  lo2 <- max(2L, lo - window)
  hi2 <- min(cap_hard, hi + window)

  # ---- local refinement -------------------------------------------------------
  if (!decimal) {
    # integer: local fine grid with step=1 (hard-coded)
    Nfine <- seq.int(lo2, hi2, by = 1L)
    cv <- curve_on(Nfine)
    pos <- which(cv >= p_target)
    Nsol <- if (length(pos)) Nfine[min(pos)] else NA_real_
    return(list(N = Nsol, converged = is.finite(Nsol), interval = c(lo2, hi2), reason = "integer"))
  }

  # decimal: local uniroot in [lo2, hi2]
  f <- function(N) {
    if (mode == "point") {
      predict(fit, N = N) - p_target
    } else {
      confint(fit, N = N, alpha = alpha)[[1L]]$P_lb - p_target
    }
  }
  fa <- f(lo2); fb <- f(hi2)
  if (!is.finite(fa) || !is.finite(fb) || fa * fb > 0) {
    # Should be rare due to coarse bracketing + window; fail gracefully
    warning("nchisq_target_n(): local decimal bracket failed; returning NA.")
    return(list(N = NA_real_, converged = FALSE, interval = c(lo2, hi2), reason = "no bracket"))
  }
  ur <- try(stats::uniroot(f, lower = lo2, upper = hi2, tol = ctrl$tol), silent = TRUE)
  if (inherits(ur, "try-error")) {
    return(list(N = NA_real_, converged = FALSE, interval = c(lo2, hi2), reason = "uniroot failure"))
  }
  list(N = unname(ur$root), converged = TRUE, interval = c(lo2, hi2), reason = "decimal")
}


# --- FIT + PREDICT + TARGET-N (one-step wrapper) ------------------------------

#' Fit, predict, and invert power curve (one-step wrapper)
#'
#' @description
#' Fits the noncentral chi-square GLM-like model and returns:
#' \itemize{
#'   \item \strong{P, P_LB} — point and lower bound power at \code{N_interest}
#'   \item \strong{N_est, N_est_LB} — minimal N solving \code{P(N) >= P_interest}
#'     (point) and \code{P_LB(N) >= P_interest} (lower bound), using the
#'     coarse-to-fine target-N engine controlled via \code{nchisq_control(...)}.
#' }
#'
#' @param sig Binary vector (0/1).
#' @param Ns Numeric vector of sample sizes.
#' @param df Integer degrees of freedom.
#' @param N_interest Integer vector of sample sizes for prediction/CI.
#' @param P_interest Numeric vector of target powers in (0,1) for inversion.
#' @param beta0_fixed Optional fixed cutoff; set \code{TRUE} to use \code{qchisq(.95, df)}. If \code{FALSE} then estimated freely, alternatively use \code{NULL} to fit freely.
#' @param ... Passed to \code{nchisq_control(...)} to set model/CI and target-N behavior,
#'   e.g. \code{param_link="log"}, \code{ci_method="logit-delta"},
#'   \code{deriv_method="analytical"}, \code{target_n_type="decimal"},
#'   \code{tn_coarse_by=100L}, \code{tn_cap_multiplier=2}, \code{tn_cap=1e6}, etc.
#'
#' @return A data.frame with columns: \code{P, P_LB, N_est, N_est_LB}.
#' @export
FitAndPredict_nchisq <- function(sig, Ns, df,
                                 N_interest,
                                 P_interest,
                                 beta0_fixed = NULL,
                                 ...) {
  # 0) check beta0_fixed
  if(!is.null(beta0_fixed))
  {
    if(isFALSE(beta0_fixed)){
      beta0_fixed <- NULL
    }
  }

  # 1) Control from ...
  ctrl <- do.call(nchisq_control, list(...))

  # 2) Fit (beta0_fixed = TRUE ⇒ qchisq(.95, df); numeric ⇒ fixed; NULL ⇒ free)
  fit <- suppressWarnings(nchisq_fit(sig = sig, Ns = Ns, df = df,
                                     beta0_fixed = beta0_fixed,
                                     control = ctrl))

  # 3) Power + CI for the provided N_interest (use default_alpha from control)
  ci_out <- confint(fit, N = N_interest, alpha = ctrl$default_alpha)
  ci_df  <- ci_out[[1L]]  # single alpha assumed at wrapper level
  P_est  <- ci_df$P
  P_LB   <- ci_df$P_lb

  # 4) Solve minimal N for target powers (point and lower-bound),
  #    using the coarse-to-fine target-N with the control's target_n_type.
  find_target <- function(p) {
    res_pt <- nchisq_target_n(fit, p_target = p, alpha = ctrl$default_alpha, mode = "point")
    res_lb <- nchisq_target_n(fit, p_target = p, alpha = ctrl$default_alpha, mode = "lower_bound")
    c(N_point = res_pt$N, N_LB = res_lb$N)
  }
  unique_P  <- unique(P_interest)
  NN_unique <- vapply(unique_P, find_target, numeric(2L))
  NN        <- NN_unique[, match(P_interest, unique_P), drop = FALSE]

  # 5) Match original output shape
  data.frame(
    N_interest = N_interest,
    P_interest = P_interest,
    P          = P_est,
    P_LB       = P_LB,
    N_est      = NN[1L, ],
    N_est_LB   = NN[2L, ]
  )
}
