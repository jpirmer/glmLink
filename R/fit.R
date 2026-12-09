#' Fit the crossed-design power model by maximum likelihood
#'
#' Fits \code{\link{power_fun}} to binary significance decisions \code{y}
#' observed at numbers of subjects \code{m1} and items \code{m2} (e.g., from a
#' simulation study, as in the MSPE approach of Irmer et al., 2024) by
#' maximum likelihood via \code{nlminb()}. Tries optimization from reasonable
#' starts, jitters on failure, and only accepts solutions that are converged,
#' finite, and non-degenerate.
#'
#' With \code{small_sample = TRUE}, the finite-sample term
#' \eqn{\beta_3/(m_1 m_2)} of \code{\link{power_fun}} is estimated in
#' addition (cf. Westfall et al., 2014, p. 2026). \eqn{\beta_3} is estimated
#' on its original scale subject to \eqn{\beta_3 \ge 0}. The nested two-term
#' model is fitted first; its estimates, extended by \eqn{\beta_3 = 1}, are
#' the default start (starting exactly at the boundary \eqn{\beta_3 = 0}
#' slows down \code{nlminb()} considerably). The nested fit is stored and used
#' by \code{\link{summary.power_model}} for the boundary likelihood ratio test
#' of \eqn{\beta_3 = 0} (see \code{\link{anova.power_model}}).
#'
#' @param dat Data frame with columns \code{y} (0/1 significance decision),
#'   \code{m1} (number of subjects) and \code{m2} (number of items).
#' @param alpha Significance level.
#' @param test \code{"onesided"} (default) or \code{"twosided"}.
#' @param parameterization \code{"natural"} (default) or \code{"ratio"};
#'   passed to \code{\link{power_fun}}.
#' @param start Optional numeric vector (optimization scale, see
#'   \code{\link{stabilityTransformation}}) of length 3, or length 4 if
#'   \code{small_sample = TRUE} (a length-3 start is then extended by
#'   \code{beta3 = 1}). If \code{NULL}, defaults depend on \code{transform}.
#' @param transform If \code{TRUE}, \code{beta0}, \code{beta1}, \code{beta2}
#'   are optimized on the log scale (mapped via \code{exp()}).
#' @param max_tries Maximum optimization attempts.
#' @param jitter_scale Jitter amplitude for new starts.
#' @param eps_flat_sd Threshold for sd(P) to flag flat power curves.
#' @param eps_edges Threshold near 0/1 to flag degenerate power.
#' @param small_sample Logical. If \code{TRUE}, the finite-sample parameter
#'   \code{beta3} is estimated; if \code{FALSE} (default), \code{beta3 = 0}.
#' @return An object of class \code{power_model}.
#' @references
#' Irmer, J. P., Klein, A. G., & Schermelleh-Engel, K. (2024). Model-implied
#' simulation-based power estimation for correctly specified and
#' distributionally misspecified models: Applications to nonlinear and linear
#' structural equation models. \emph{Behavior Research Methods, 56},
#' 8955-8991. \doi{10.3758/s13428-024-02507-z}
#'
#' Westfall, J., Kenny, D. A., & Judd, C. M. (2014). Statistical power and
#' optimal design in experiments in which samples of participants respond to
#' samples of stimuli. \emph{Journal of Experimental Psychology: General,
#' 143}(5), 2020-2045. \doi{10.1037/xge0000014}
#' @examples
#' \donttest{
#' grid <- expand.grid(m1 = c(20, 50, 100, 300), m2 = c(20, 50, 100, 300))
#' grid <- grid[rep(seq_len(nrow(grid)), each = 100), ]
#' dat  <- sim_data(grid, beta0_true = -1.645, beta1_true = .3,
#'                  beta2_true = .7, beta3_true = 5,
#'                  parameterization = "ratio", seed = 1)
#' fit2  <- fit_model(dat, parameterization = "ratio")
#' fit2s <- fit_model(dat, parameterization = "ratio", small_sample = TRUE)
#' anova(fit2, fit2s)
#' }
#' @export
fit_model <- function(dat, alpha = 0.05, test = "onesided",
                      parameterization = c("natural", "ratio"),
                      start = NULL,
                      transform = TRUE,
                      max_tries = 25,
                      jitter_scale = 0.5,
                      eps_flat_sd = 1e-6,
                      eps_edges = 1e-10,
                      small_sample = FALSE) {

  stopifnot(is.data.frame(dat), all(c("y","m1","m2") %in% names(dat)))
  parameterization <- match.arg(parameterization)
  small_sample <- isTRUE(small_sample)
  npar <- if (small_sample) 4L else 3L
  y  <- dat$y
  m1 <- dat$m1
  m2 <- dat$m2

  # nested two-term fit: warm start and reference for the LRT of beta3 = 0
  nested <- NULL
  if (small_sample) {
    fit0 <- fit_model(dat, alpha = alpha, test = test,
                      parameterization = parameterization,
                      start = if (!is.null(start)) as.numeric(start)[1:3],
                      transform = transform, max_tries = max_tries,
                      jitter_scale = jitter_scale, eps_flat_sd = eps_flat_sd,
                      eps_edges = eps_edges, small_sample = FALSE)
    nested <- list(opt_phi = fit0$opt_phi, ll = fit0$ll, conv = fit0$conv)
  }

  # box constraints; beta3 >= 0 on its original scale (boundary at H0)
  lower <- if (isTRUE(transform)) c(rep(-Inf, 3), 0) else c(-Inf, 1e-8, 1e-8, 0)
  lower <- lower[seq_len(npar)]

  # choose starting point
  if (is.null(start)) {
    # beta3 = 1: interior start (at beta3 = 0, nlminb often hits iter.max)
    cur_start <- if (small_sample) c(nested$opt_phi, 1) else .default_start(transform)
  } else {
    cur_start <- as.numeric(start)
    if (small_sample && length(cur_start) == 3L) cur_start <- c(cur_start, 1)
    if (length(cur_start) != npar) stop(sprintf("'start' must be length %d", npar))
  }

  tries <- 0L
  vcov_pinv <- FALSE
  success <- FALSE
  opt_phi <- NULL; V_mod <- NULL; V_rob <- NULL; conv <- NA_integer_; ll <- NA_real_
  start_used <- cur_start

  repeat {
    tries <- tries + 1L

    opt_try <- try(
      nlminb(
        start = cur_start,
        objective = negLL,
        y = y, m1 = m1, m2 = m2,
        alpha = alpha, test = test,
        parameterization = parameterization,
        transform = transform,
        lower = lower
      ),
      silent = TRUE
    )

    bad <- FALSE
    if (inherits(opt_try, "try-error")) {
      bad <- TRUE
    } else if (!is.finite(opt_try$objective)) {
      bad <- TRUE
    } else if (opt_try$convergence != 0) {
      bad <- TRUE
    }

    if (!bad) {
      opt_phi_tmp <- opt_try$par
      pars <- stabilityTransformation(opt_phi_tmp, transform = transform)
      P_hat <- power_fun(m1 = m1, m2 = m2,
                         beta0 = pars$beta0, beta1 = pars$beta1, beta2 = pars$beta2,
                         alpha = alpha, test = test,
                         parameterization = parameterization,
                         beta3 = pars$beta3)
      if (.is_flat_power(P_hat, eps_flat_sd = eps_flat_sd, eps_edges = eps_edges)) {
        bad <- TRUE
      }
    }

    if (!bad) {
      H <- hess_fun(opt_phi = opt_try$par, y = y, m1 = m1, m2 = m2,
                    alpha = alpha, test = test,
                    parameterization = parameterization, transform = transform)
      V_mod_try <- try(solve(H), silent = TRUE)
      # beta3 is often weakly identified (or at its boundary); accept a
      # pseudo-inverse instead of jittering towards the same solution again
      if (small_sample &&
          (inherits(V_mod_try, "try-error") || any(!is.finite(V_mod_try)))) {
        V_mod_try <- .pinv(H)
        vcov_pinv <- TRUE
      }
      if (inherits(V_mod_try, "try-error") || any(!is.finite(V_mod_try))) {
        bad <- TRUE
      } else {
        S <- score_mat(opt_phi = opt_try$par, y = y, m1 = m1, m2 = m2,
                       alpha = alpha, test = test,
                       parameterization = parameterization, transform = transform)
        B <- t(S) %*% S
        V_rob_try <- V_mod_try %*% B %*% V_mod_try

        opt_phi <- opt_try$par
        V_mod   <- V_mod_try
        V_rob   <- V_rob_try
        conv    <- opt_try$convergence
        ll      <- -opt_try$objective
        start_used <- cur_start
        success <- TRUE
      }
    }

    if (success) break
    if (tries >= max_tries) {
      stop(sprintf("fit_model: failed after %d attempts (non-converged or degenerate).", max_tries))
    }

    base <- if (!inherits(opt_try, "try-error")) as.numeric(opt_try$par) else cur_start
    cur_start <- pmax(.jitter(base, scale = jitter_scale), lower)
  }

  if (vcov_pinv) {
    warning("fit_model: Hessian (near) singular; a pseudo-inverse was used. ",
            "Standard errors of beta3 are unreliable, use anova() instead.",
            call. = FALSE)
  }
  if (small_sample && ll < nested$ll - 1e-6) {
    warning("fit_model: log-likelihood below that of the nested model ",
            "(beta3 = 0); check the fit or try another start.", call. = FALSE)
  }

  out <- list(
    opt_phi = opt_phi,
    V_mod   = V_mod,
    V_rob   = V_rob,
    conv    = conv,
    ll      = ll,
    alpha   = alpha,
    test    = test,
    parameterization = parameterization,
    transform = transform,
    tries   = tries,
    start_used = start_used,
    small_sample = small_sample,
    nested  = nested,
    # store data
    y  = y,
    m1 = m1,
    m2 = m2
  )
  class(out) <- "power_model"
  out
}

#' @importFrom stats AIC logLik nobs
NULL

#' AIC method for power_model objects
#'
#' For several models (e.g., \code{AIC(fit2, fit2s)}), the default method of
#' \pkg{stats} is used and a data frame with columns \code{df} and \code{AIC}
#' is returned. \code{BIC()} works via \code{\link{logLik.power_model}}, with
#' the number of significance decisions as \code{nobs}.
#'
#' @param object A 'power_model' object.
#' @param ... Optionally, further 'power_model' objects.
#' @param k Penalty per parameter (default 2).
#' @return For a single model, a numeric value with class "AIC"; for several
#'   models, a data frame.
#' @export
AIC.power_model <- function(object, ..., k = 2) {
  if (...length() > 0L) return(NextMethod())
  ll  <- logLik(object)
  df  <- attr(ll, "df")
  aic <- -2 * as.numeric(ll) + k * df
  attr(aic, "df")   <- df
  attr(aic, "nobs") <- nobs(object)
  class(aic) <- "AIC"
  aic
}

#' logLik method for power_model objects
#'
#' @param object A 'power_model' object.
#' @param ... Further arguments (ignored).
#' @return An object of class "logLik".
#' @export
logLik.power_model <- function(object, ...) {
  val <- object$ll
  attr(val, "df")   <- length(object$opt_phi)
  attr(val, "nobs") <- nobs(object)
  class(val) <- "logLik"
  val
}

#' nobs method for power_model objects
#'
#' @param object A 'power_model' object.
#' @param ... Unused.
#' @return Number of observations used in the fit.
#' @export
nobs.power_model <- function(object, ...) {
  length(object$y)
}

#' Extract model data from a power_model
#'
#' @param object A 'power_model' object.
#' @return A data.frame with columns y, m1, m2.
#' @export
model_data.power_model <- function(object) {
  data.frame(y = object$y, m1 = object$m1, m2 = object$m2)
}


# --- Helpers ---------------------------------------------------------------

# check if predicted power curve is flat/degenerate
.is_flat_power <- function(P, eps_flat_sd = 1e-6, eps_edges = 1e-10) {
  if (!all(is.finite(P))) return(TRUE)
  all(P > 1 - eps_edges) || all(P < eps_edges) || (stats::sd(P) < eps_flat_sd)
}

# default start depending on transform
.default_start <- function(transform) {
  if (isTRUE(transform)) {
    # log-phi = (0,0,0) → beta0 = -1, beta1 = 1, beta2 = 1
    c(0, 0, 0)
  } else {
    # natural phi = (1,1,1) → beta0 = -1, beta1 = 1, beta2 = 1
    c(1, 1, 1)
  }
}

# jitter helper
.jitter <- function(x, scale = 0.5) {
  x + stats::runif(length(x), min = -scale, max = scale)
}

# Moore-Penrose pseudo-inverse of a symmetric matrix
.pinv <- function(A, tol = sqrt(.Machine$double.eps)) {
  s <- svd(A)
  d <- ifelse(s$d > tol * max(s$d), 1 / s$d, 0)
  s$v %*% (d * t(s$u))
}


#' coef method for power_model objects
#'
#' @param object A 'power_model' object.
#' @param transform Logical, whether to back-transform from log-phi.
#'   Defaults to object$transform.
#' @param ... Unused.
#' @return Named numeric vector of coefficients (beta0, beta1, beta2, and
#'   beta3 if the model was fitted with \code{small_sample = TRUE}).
#' @export
coef.power_model <- function(object, transform = object$transform, ...) {
  pars <- stabilityTransformation(object$opt_phi, transform = transform)
  out <- c(beta0 = pars$beta0,
           beta1 = pars$beta1,
           beta2 = pars$beta2)
  if (isTRUE(object$small_sample)) out <- c(out, beta3 = pars$beta3)
  out
}


#' Print method for power_model objects
#'
#' @param x A 'power_model' object.
#' @param ... Unused.
#' @export
print.power_model <- function(x, ...) {
  cat("Power model fit\n")
  cat(paste0("  logLik:", round(x$ll, 3), "  (nobs =", nobs(x), ")\n"))
  cat("  Converged:", x$conv == 0, " after", x$tries, "tries\n\n")
  cat(paste0("Coefficients (",x$parameterization," parameterization):\n"))
  print(coef(x), digits = 4)
  if (isTRUE(x$small_sample)) {
    cat("\nFinite-sample term beta3 estimated",
        if (x$opt_phi[4] <= 0) "(at the boundary beta3 = 0)",
        "- see summary() for the LRT of beta3 = 0.\n")
  }
  invisible(x)  # return full object invisibly
}
