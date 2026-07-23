# --- CONTROL ------------------------------------------------------------------

#' Control object for noncentral-chi-square GLM-like tools
#'
#' This control list governs starting values, convergence gates, CI behavior,
#' variance type, and the coarse-to-fine search used to invert the power curve
#' for target sample sizes.
#'
#' @param param_link Character. Link for the slope parameter on the native
#'   estimation scale:
#'   \itemize{
#'     \item \code{"identity"} — slope lives on the original scale;
#'           noncentrality is \eqn{\lambda(N)=\beta_1 \cdot (N-1)}.
#'     \item \code{"log"} — slope is modeled on the log-scale;
#'           noncentrality is \eqn{\lambda(N)=\exp(\beta_{1,\mathrm{param}})\cdot (N-1)}.
#'   }
#'
#' @param deriv_method Character. Derivative strategy for CI standard errors:
#'   \itemize{
#'     \item \code{"numeric"} — always use \pkg{numDeriv} for gradients/Jacobians.
#'     \item \code{"analytical"} — use the semi-analytic/cheap route implemented
#'           in the package (analytic where available + tiny central differences
#'           in \eqn{\lambda} as needed).
#'   }
#'
#' @param sides Character. CI sidedness:
#'   \itemize{
#'     \item \code{"two.sided"} — symmetric normal-based bounds.
#'     \item \code{"one.sided"} — lower bound only; upper bound set to 1.
#'   }
#'
#' @param ci_method Character. CI scale:
#'   \itemize{
#'     \item \code{"delta"} — delta method on the probability scale.
#'     \item \code{"logit-delta"} — delta method on the logit scale with back-transform.
#'     \item \code{"bootstrap"}, \code{"profile"} — currently not implemented (error).
#'   }
#'
#' @param default_alpha Numeric in (0,1). Default Type I error for confidence
#'   intervals (used by \code{confint()} and wrappers unless overridden).
#'
#' @param tol Numeric. Tolerance for \code{nlminb()} and for \code{uniroot()}
#'   when solving for decimal \eqn{N}.
#'
#' @param maxit Integer. Maximum number of iterations for \code{nlminb()}.
#'
#' @param probit_fallback Logical. If \code{TRUE}, augment slope start candidates
#'   using a quick probit regression (\code{glm(..., family=binomial("probit"))})
#'   to reduce “flat start” failures.
#'
#' @param probit_factors Numeric vector. Multiplicative factors applied to the
#'   probit slope when generating additional slope start candidates (e.g., \code{c(5,10)}).
#'
#' @param conv_adaptive Logical. Enable adaptive, derivative-free acceptance
#'   checks based on empirical prevalence and sample size (O(n) cost).
#'
#' @param conv_eff_frac Numeric in (0,1). Fraction of empirical information
#'   \eqn{n\bar{p}(1-\bar{p})} that the fitted model’s effective information
#'   \eqn{\sum_i P_i(1-P_i)} must exceed (default 0.10).
#'
#' @param conv_range_frac Numeric in (0,1]. Fraction of the feasible spread
#'   \eqn{2\min(\bar{p},1-\bar{p})} that the model-predicted spread
#'   \eqn{\max(P)-\min(P)} must exceed (default 0.10).
#'
#' @param conv_check_monotone Logical. If \code{TRUE}, require the predicted
#'   power curve \eqn{P(N)} to be non-decreasing up to a small tolerance.
#'
#' @param conv_monotone_tol Numeric. Tolerance for minor monotonicity violations.
#'
#' @param conv_min_effinfo Numeric. Absolute floor for effective information
#'   (default 5). Combined with \code{conv_eff_frac} when \code{conv_adaptive=TRUE}.
#'
#' @param conv_min_rangeP Numeric. Absolute floor for predicted spread
#'   \eqn{\max(P)-\min(P)} (default \code{1e-4}). Combined with
#'   \code{conv_range_frac} when \code{conv_adaptive=TRUE}.
#'
#' @param conv_fast_improve_check Logical. Optional cheap one-step finite
#'   difference guard on the slope parameter to discourage “improvable”
#'   solutions (default \code{FALSE}).
#'
#' @param conv_rel_improve_tol Numeric. Relative improvement tolerance used by
#'   the optional \code{conv_fast_improve_check}.
#'
#' @param conv_fd_step Numeric. Finite-difference step size on the slope
#'   parameter for \code{conv_fast_improve_check}.
#'
#' @param vcov_type Character. Variance estimator for the native parameters:
#'   \itemize{
#'     \item \code{"sandwich"} — robust “sandwich” (observed Hessian + score cov),
#'           compatible with your older implementation’s SE/CI behavior.
#'     \item \code{"observed"} — inverse observed Hessian only.
#'   }
#'
#' @param target_n_type Character. How to invert the power curve for target \eqn{N}:
#'   \itemize{
#'     \item \code{"decimal"} — local \code{uniroot()} inside a bracket (fast & precise).
#'     \item \code{"integer"} — local fine integer grid with step = 1.
#'   }
#'
#' @param tn_coarse_by Integer (\eqn{\ge}1). Step size for the global coarse scan
#'   that brackets target powers before local refinement (default \code{100}).
#'   Larger \code{tn_coarse_by} = fewer global evaluations but a (slightly) wider
#'   local bracket; smaller values = tighter brackets but more global work.
#'
#' @param tn_cap_multiplier Numeric (>1). Geometric expansion factor used if the
#'   coarse scan has not yet reached the requested target powers. The coarse upper
#'   bound grows as \code{upper <- min(tn_cap, ceiling(upper * tn_cap_multiplier))}.
#'
#' @param tn_cap Numeric (large). Hard upper cap for \eqn{N} during target-N
#'   search (default \code{1e6}). If the cap is reached before a bracket is found,
#'   a warning is emitted and the corresponding target-N result is \code{NA}.
#'
#' @return A named list used internally by all fitting/prediction/inversion tools.
#' @export
nchisq_control <- function(param_link   = c("identity","log"),
                           deriv_method = c("numeric","analytical"),
                           sides        = c("one.sided","two.sided"),
                           ci_method    = c("delta","logit-delta","bootstrap","profile"),
                           default_alpha = 0.05,
                           tol = 1e-9,
                           maxit = 400L,
                           probit_fallback = TRUE,
                           probit_factors  = c(5, 10),
                           # adaptive acceptance for optimizer solution
                           conv_adaptive = TRUE,
                           conv_eff_frac = 0.10,
                           conv_range_frac = 0.10,
                           conv_check_monotone = TRUE,
                           conv_monotone_tol = 1e-6,
                           conv_min_effinfo = 5,
                           conv_min_rangeP  = 1e-4,
                           conv_fast_improve_check = FALSE,
                           conv_rel_improve_tol = 1e-6,
                           conv_fd_step = 1e-3,
                           vcov_type = c("sandwich","observed"),
                           # ---- target-N coarse-to-fine knobs ----
                           target_n_type = c("decimal","integer"),
                           tn_coarse_by = 100L,
                           tn_cap_multiplier = 2,
                           tn_cap = 1e6) {
  list(
    param_link   = match.arg(param_link),
    deriv_method = match.arg(deriv_method),
    sides        = match.arg(sides),
    ci_method    = match.arg(ci_method),
    default_alpha = default_alpha,
    tol          = tol,
    maxit        = as.integer(maxit),
    probit_fallback = isTRUE(probit_fallback),
    probit_factors  = as.numeric(probit_factors),
    conv_adaptive = isTRUE(conv_adaptive),
    conv_eff_frac = conv_eff_frac,
    conv_range_frac = conv_range_frac,
    conv_check_monotone = isTRUE(conv_check_monotone),
    conv_monotone_tol = conv_monotone_tol,
    conv_min_effinfo = conv_min_effinfo,
    conv_min_rangeP  = conv_min_rangeP,
    conv_fast_improve_check = isTRUE(conv_fast_improve_check),
    conv_rel_improve_tol = conv_rel_improve_tol,
    conv_fd_step = conv_fd_step,
    vcov_type = match.arg(vcov_type),
    target_n_type = match.arg(target_n_type),
    tn_coarse_by = as.integer(tn_coarse_by),
    tn_cap_multiplier = tn_cap_multiplier,
    tn_cap = tn_cap
  )
}
