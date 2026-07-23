#' Internal: ultra-fast acceptance check (adaptive thresholds; no derivatives)
#'
#' @description
#' For simulation sweeps or large grids where speed matters:
#' - \strong{Effective information, adaptive:}
#'   require model \eqn{\sum P_i(1-P_i)} to exceed a fraction of the empirical
#'   information \eqn{n \bar{p}(1-\bar{p})}.
#' - \strong{Spread, adaptive:}
#'   require \eqn{\max(P)-\min(P)} to exceed a fraction of the maximal feasible
#'   spread given prevalence, i.e. \eqn{2\min(\bar{p}, 1-\bar{p})}.
#' - \strong{(optional) Monotonicity:} enforce non-decreasing \eqn{P(N)} up to a small tolerance.
#'
#' This avoids gradients/Hessians entirely and scales in O(n).
#'
#' @param par_free FREE parameter(s) at the optimizer (length 1 if beta0 fixed, else 2).
#' @param beta0_fixed NULL if beta0 is free, numeric if fixed.
#' @param Ns numeric vector of sample sizes.
#' @param df degrees of freedom.
#' @param sig 0/1 vector.
#' @param control list from \code{nchisq_control()}:
#'   \itemize{
#'     \item \code{conv_adaptive = TRUE} to use adaptive thresholds,
#'     \item \code{conv_eff_frac} fraction of empirical info to require (default 0.10),
#'     \item \code{conv_range_frac} fraction of feasible spread to require (default 0.10),
#'     \item \code{conv_min_effinfo} absolute floor for effective info (default 0),
#'     \item \code{conv_min_rangeP} absolute floor for spread (default 1e-4),
#'     \item \code{conv_check_monotone} logical; check P(N) non-decreasing,
#'     \item \code{conv_monotone_tol} numeric tolerance for small violations.
#'     \item \code{conv_fast_improve_check}, \code{conv_rel_improve_tol}, \code{conv_fd_step}
#'           optional: cheap 1-step finite-difference guard on the slope (see below).
#'   }
#' @param obj_free1,obj_free2 objective functions on the FREE parameter spaces; only
#'   needed when \code{control$conv_fast_improve_check = TRUE}.
#' @return list with \code{ok} (logical) and diagnostics.
#' @keywords internal
.nchisq_convergence_ok <- function(par_free, beta0_fixed, Ns, df, sig, control,
                                   obj_free1 = NULL, obj_free2 = NULL) {
  # Unpack params on the native scale
  if (is.null(beta0_fixed)) {
    beta0 <- par_free[1]; bpar <- par_free[2]
  } else {
    beta0 <- beta0_fixed; bpar <- par_free[1]
  }

  # Model-implied probabilities
  lam <- .nchisq_lambda(bpar, Ns, control$param_link)
  P   <- stats::pchisq(q = beta0, df = df, ncp = lam, lower.tail = FALSE)
  P   <- pmin(pmax(P, .Machine$double.eps), 1 - .Machine$double.eps)

  # Effective information & spread
  effinfo_model <- sum(P * (1 - P))
  rangeP_model  <- max(P) - min(P)

  # Empirical stats
  es <- .nchisq_empirical_stats(sig)

  # Adaptive thresholds (relative to empirical prevalence & sample size)
  if (isTRUE(control$conv_adaptive)) {
    effinfo_req <- max(control$conv_min_effinfo, control$conv_eff_frac * es$info_emp)
    spread_feasible <- 2 * min(es$pbar, 1 - es$pbar)
    rangeP_req <- max(control$conv_min_rangeP, control$conv_range_frac * spread_feasible)
  } else {
    effinfo_req <- control$conv_min_effinfo
    rangeP_req  <- control$conv_min_rangeP
  }

  ok_eff  <- (effinfo_model >= effinfo_req)
  ok_rng  <- (rangeP_model  >= rangeP_req)

  # Optional: monotonicity of P(N)
  ok_mono <- TRUE
  if (isTRUE(control$conv_check_monotone)) {
    ord <- order(Ns)
    dP  <- diff(P[ord])
    ok_mono <- (sum(dP < -control$conv_monotone_tol) == 0L)
  }

  ok_basic <- (ok_eff && ok_rng && ok_mono)

  # Optional: cheap finite-difference guard (accept near-stationary points)
  if (!ok_basic || !isTRUE(control$conv_fast_improve_check)) {
    return(list(
      ok = ok_basic,
      effinfo_model = effinfo_model, effinfo_req = effinfo_req,
      rangeP_model = rangeP_model, rangeP_req = rangeP_req,
      pbar = es$pbar, info_emp = es$info_emp,
      monotone = ok_mono, rel_improve = NA_real_
    ))
  }

  fd <- control$conv_fd_step
  if (is.null(beta0_fixed)) {
    nll0 <- obj_free2(par_free)
    bump <- par_free; bump[2] <- bump[2] + fd
    nll1 <- obj_free2(bump)
  } else {
    nll0 <- obj_free1(par_free[1])
    nll1 <- obj_free1(par_free[1] + fd)
  }
  rel_imp <- (nll0 - nll1) / max(1, abs(nll0))
  ok_imp  <- (rel_imp <= control$conv_rel_improve_tol)

  list(
    ok = ok_basic && ok_imp,
    effinfo_model = effinfo_model, effinfo_req = effinfo_req,
    rangeP_model = rangeP_model, rangeP_req = rangeP_req,
    pbar = es$pbar, info_emp = es$info_emp,
    monotone = ok_mono, rel_improve = rel_imp
  )
}

#' Internal: empirical Bernoulli stats from the observed outcomes
#' @keywords internal
.nchisq_empirical_stats <- function(sig) {
  n <- length(sig)
  pbar <- mean(sig)
  var_emp <- pbar * (1 - pbar)
  info_emp <- n * var_emp
  list(n = n, pbar = pbar, var_emp = var_emp, info_emp = info_emp)
}
