# ==============================================================================
# ---- SEVERAL POWER MODELS SIDE BY SIDE ---------------------------------------
# ==============================================================================
#   - .fp_table()              : standard FitAndPredict output from a fit
#   - FitAndPredict_compare()  : fit several models to the same decisions
# ------------------------------------------------------------------------------

#' Internal: standard FitAndPredict output from a fitted power model
#'
#' Point power and lower bound at \code{N_interest}; required N (point and
#' lower bound) for \code{P_interest}. Works for every class with a
#' \code{confint(fit, N =, alpha =)} method and a target-N function with
#' arguments \code{(fit, p_target, alpha, mode)}.
#'
#' @param fit Fitted power model.
#' @param target_fun Target-N function, e.g., \code{glm_target_n}.
#' @param N_interest,P_interest,alpha As in the \code{FitAndPredict_*}
#'   wrappers.
#' @return data.frame with columns \code{N_interest}, \code{P_interest},
#'   \code{P}, \code{P_LB}, \code{N_est}, \code{N_est_LB}.
#' @keywords internal
.fp_table <- function(fit, target_fun, N_interest, P_interest, alpha) {
  ci_df <- confint(fit, N = N_interest, alpha = alpha)[[1L]]

  # deduplicate P_interest, as in the other wrappers
  find_target <- function(p) {
    res_pt <- target_fun(fit, p_target = p, alpha = alpha, mode = "point")
    res_lb <- target_fun(fit, p_target = p, alpha = alpha, mode = "lower_bound")
    c(N_point = res_pt$N, N_LB = res_lb$N)
  }
  unique_P  <- unique(P_interest)
  NN_unique <- vapply(unique_P, find_target, numeric(2L))
  NN        <- NN_unique[, match(P_interest, unique_P), drop = FALSE]

  data.frame(
    N_interest = N_interest,
    P_interest = P_interest,
    P          = ci_df$P,
    P_LB       = ci_df$P_lb,
    N_est      = NN[1L, ],
    N_est_LB   = NN[2L, ]
  )
}

#' Internal: convergence flag of a fitted power model
#' @keywords internal
.fp_converged <- function(fit) {
  if (inherits(fit, "glm_power_fit"))   return(isTRUE(fit$glm_fit$converged))
  if (inherits(fit, "wald_power_fit"))  return(isTRUE(fit$converged))
  if (inherits(fit, "tlink_power_fit")) return(isTRUE(fit$converged))
  if (inherits(fit, "nchisq_fit"))      return(!anyNA(fit$est_full_native))
  NA
}

#' Fit several power models to the same significance decisions
#'
#' @description
#' Runs several power models side by side on one MSPE data set and returns
#' one long \code{data.frame}: the usual \code{FitAndPredict_*} output plus
#' log-likelihood, AIC, BIC, convergence, run time, warnings and errors per
#' model. Errors are caught per model (the row is \code{NA} and the message
#' is stored), so one failing model does not stop a replication of a
#' simulation study. Warnings are collected and not printed.
#'
#' @details
#' Each element of \code{models} is a list with an element \code{family} and
#' further arguments for the fitting function of that family:
#' \describe{
#'   \item{\code{"glm"}}{\code{glm_power_fit()}, e.g., \code{predictor =
#'     "sqrtN"} for the MSPE probit.}
#'   \item{\code{"wald"}}{\code{wald_power_fit()}.}
#'   \item{\code{"nchisq"}}{\code{nchisq_fit()}; \code{df} is required.
#'     Arguments of \code{nchisq_control()} may be given directly.}
#'   \item{\code{"tlink"}}{\code{tlink_power_fit()}; \code{model} and
#'     \code{df} as there.}
#'   \item{\code{"LinearInterp"}, \code{"MISplines"}}{the nonparametric
#'     wrappers; no likelihood (\code{logLik} is \code{NA}).}
#' }
#' \code{alpha} is the one-sided level of all confidence bounds (so the
#' lower-bound sample sizes are comparable across models). It is also passed
#' to the fitting functions that have an \code{alpha} argument unless the
#' model specification sets its own \code{alpha} (e.g., the level of the
#' t-test for \code{"tlink"}).
#'
#' All likelihoods are Bernoulli likelihoods of the same decisions, so AIC
#' and BIC are comparable across families. Models that are not nested (e.g.,
#' the probit as the df -> Inf limit of the noncentral t family) can be
#' compared via AIC or via the required N.
#'
#' @param sig Binary 0/1 vector.
#' @param Ns Numeric vector of observed sample sizes.
#' @param N_interest Numeric vector of N values for prediction / CI output.
#' @param P_interest Numeric vector of target power levels for N inversion
#'   (same length as \code{N_interest}).
#' @param models Named list of model specifications (see Details).
#' @param alpha One-sided level of the confidence bounds (default 0.05).
#'
#' @return A \code{data.frame} with one row per model and element of
#'   \code{N_interest} and columns \code{model}, \code{family},
#'   \code{N_interest}, \code{P_interest}, \code{P}, \code{P_LB},
#'   \code{N_est}, \code{N_est_LB}, \code{logLik}, \code{npar}, \code{AIC},
#'   \code{BIC}, \code{converged}, \code{time_sec}, \code{warning},
#'   \code{error}.
#'
#' @examples
#' set.seed(1)
#' Ns  <- rep(seq(6, 130, by = 2), each = 10)
#' crit <- qt(.975, Ns - 3)
#' pow <- pt(crit, Ns - 3, ncp = sqrt(.15 * Ns), lower.tail = FALSE) +
#'   pt(-crit, Ns - 3, ncp = sqrt(.15 * Ns))
#' sig <- rbinom(length(Ns), 1, pow)
#'
#' df_fun <- function(N) N - 3
#' res <- FitAndPredict_compare(
#'   sig, Ns, N_interest = c(40, 60), P_interest = c(.8, .9),
#'   models = list(
#'     probit    = list(family = "glm", predictor = "sqrtN"),
#'     wald      = list(family = "wald"),
#'     nct       = list(family = "tlink", model = "nct", df = df_fun),
#'     nct_b0    = list(family = "tlink", model = "nct_b0", df = df_fun),
#'     nct_gamma = list(family = "tlink", model = "nct_gamma", df = df_fun)))
#' res[, c("model", "P_interest", "N_est", "N_est_LB", "AIC", "converged")]
#' @export
FitAndPredict_compare <- function(sig, Ns, N_interest, P_interest,
                                  models = list(
                                    probit = list(family = "glm",
                                                  predictor = "sqrtN")),
                                  alpha = 0.05) {
  stopifnot(length(N_interest) == length(P_interest),
            is.list(models), length(models) > 0L)
  if (is.null(names(models)) || any(names(models) == "")) {
    stop("`models` must be a named list.")
  }
  rows <- lapply(names(models), function(nm)
    .fp_compare_one(nm, models[[nm]], sig, Ns, N_interest, P_interest, alpha))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Internal: one model of FitAndPredict_compare()
#' @keywords internal
.fp_compare_one <- function(name, spec, sig, Ns, N_interest, P_interest,
                            alpha) {
  family <- spec$family
  if (is.null(family)) stop("Model '", name, "': `family` is missing.")
  args <- spec[names(spec) != "family"]

  warn <- character(0)
  t0   <- proc.time()[["elapsed"]]
  res  <- withCallingHandlers(
    tryCatch(.fp_run_family(family, args, sig, Ns, N_interest, P_interest,
                            alpha),
             error = function(e) e),
    warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  time_sec <- proc.time()[["elapsed"]] - t0

  n <- length(sig)
  if (inherits(res, "error")) {
    tab <- data.frame(N_interest = N_interest, P_interest = P_interest,
                      P = NA_real_, P_LB = NA_real_, N_est = NA_real_,
                      N_est_LB = NA_real_)
    res <- list(tab = tab, ll = NA_real_, npar = NA_integer_, conv = FALSE,
                error = conditionMessage(res))
  } else {
    res$error <- NA_character_
  }

  data.frame(
    model     = name,
    family    = family,
    res$tab,
    logLik    = res$ll,
    npar      = res$npar,
    AIC       = -2 * res$ll + 2 * res$npar,
    BIC       = -2 * res$ll + log(n) * res$npar,
    converged = res$conv,
    time_sec  = time_sec,
    warning   = if (length(warn)) paste(unique(warn), collapse = " | ") else NA_character_,
    error     = res$error,
    stringsAsFactors = FALSE
  )
}

#' Internal: fit one model family and build its output table
#' @keywords internal
.fp_run_family <- function(family, args, sig, Ns, N_interest, P_interest,
                           alpha) {
  # nonparametric benchmarks: no fit object, no likelihood
  if (family %in% c("LinearInterp", "MISplines")) {
    f <- switch(family,
                LinearInterp = FitAndPredict_LinearInterp,
                MISplines    = FitAndPredict_MISplines)
    tab <- do.call(f, c(list(sig = sig, Ns = Ns, N_interest = N_interest,
                             P_interest = P_interest, alpha = alpha), args))
    return(list(tab = tab, ll = NA_real_, npar = NA_integer_, conv = NA))
  }

  fit_fun <- switch(family,
                    glm    = glm_power_fit,
                    wald   = wald_power_fit,
                    nchisq = nchisq_fit,
                    tlink  = tlink_power_fit,
                    stop("Unknown family '", family, "'. Use one of glm, ",
                         "wald, nchisq, tlink, LinearInterp, MISplines."))
  target_fun <- switch(family,
                       glm    = glm_target_n,
                       wald   = wald_target_n,
                       nchisq = nchisq_target_n,
                       tlink  = tlink_target_n)

  if (family == "nchisq") {
    # arguments of nchisq_control() may be given directly in the spec
    is_ctrl <- names(args) %in% names(formals(nchisq_control))
    if (any(is_ctrl) && is.null(args$control)) {
      args$control <- do.call(nchisq_control, args[is_ctrl])
    }
    args <- args[!is_ctrl]
  }
  if ("alpha" %in% names(formals(fit_fun)) && is.null(args$alpha)) {
    args$alpha <- alpha
  }

  fit <- do.call(fit_fun, c(list(sig = sig, Ns = Ns), args))
  tab <- .fp_table(fit, target_fun, N_interest, P_interest, alpha)
  ll  <- stats::logLik(fit)
  list(tab = tab, ll = as.numeric(ll), npar = as.integer(attr(ll, "df")),
       conv = .fp_converged(fit))
}
