# --- R/compare.R ---------------------------------------------------------------
# Inference and model comparison for power_model objects:
#   - vcov.power_model()     : covariance of the estimates (delta method)
#   - summary.power_model()  : estimates, SEs, fit indices, LRT of beta3 = 0
#   - anova.power_model()    : LRTs of nested power models (boundary-aware)
# ------------------------------------------------------------------------------

#' Covariance matrix of power_model estimates
#'
#' Returns the model-based (inverse Hessian) or robust (sandwich) covariance
#' matrix of the estimates. On the \code{"beta"} scale it is obtained from the
#' optimization scale by the delta method.
#'
#' @param object A 'power_model' object.
#' @param use.robust Logical; if \code{TRUE}, the sandwich covariance is used.
#' @param scale \code{"beta"} (default; parameters of \code{\link{power_fun}})
#'   or \code{"phi"} (optimization scale).
#' @param ... Unused.
#' @return A covariance matrix.
#' @export
vcov.power_model <- function(object, use.robust = FALSE,
                             scale = c("beta", "phi"), ...) {
  scale <- match.arg(scale)
  V <- if (isTRUE(use.robust)) object$V_rob else object$V_mod
  if (scale == "phi") {
    nms <- paste0("phi", seq_along(object$opt_phi))
  } else {
    # diag(J) V diag(J) with J = d beta / d phi (diagonal)
    J <- .dbeta_dphi(object$opt_phi, transform = object$transform)
    V <- V * tcrossprod(J)
    nms <- names(coef(object))
  }
  dimnames(V) <- list(nms, nms)
  V
}

#' Summary of a power_model fit
#'
#' Reports estimates with delta-method standard errors, log-likelihood, AIC
#' and BIC. For models fitted with \code{small_sample = TRUE}, the likelihood
#' ratio test of \eqn{H_0: \beta_3 = 0} against the nested two-term model is
#' added. Because \eqn{\beta_3 = 0} lies on the boundary of the parameter space
#' while all other parameters are interior, the null distribution of the
#' statistic is the 50:50 mixture of \eqn{\chi^2_0} and \eqn{\chi^2_1}
#' (Self & Liang, 1987, Case 5), i.e., \eqn{p = P(\chi^2_1 \ge LR)/2}.
#' Wald standard errors of \eqn{\beta_3} are not valid near the boundary;
#' use the likelihood ratio test.
#'
#' @param object A 'power_model' object.
#' @param use.robust Logical; if \code{TRUE}, sandwich standard errors.
#' @param ... Unused.
#' @return An object of class \code{summary.power_model}.
#' @references
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. \emph{Journal of the American Statistical Association, 82}(398),
#' 605-610. \url{https://www.jstor.org/stable/2289471}
#' @seealso \code{\link{anova.power_model}}
#' @export
summary.power_model <- function(object, use.robust = FALSE, ...) {
  est <- coef(object)
  se  <- sqrt(pmax(diag(vcov(object, use.robust = use.robust)), 0))
  coefs <- cbind(Estimate = est, `Std. Error` = se)

  lrt <- NULL
  if (isTRUE(object$small_sample) && !is.null(object$nested)) {
    LR  <- max(2 * (object$ll - object$nested$ll), 0)
    lrt <- c(LR = LR, Df = 1, p = .p_boundary_lrt(LR, df = 1))
  }

  out <- list(coefficients = coefs,
              logLik = as.numeric(object$ll),
              AIC = as.numeric(AIC(object)),
              BIC = stats::BIC(object),
              nobs = nobs(object),
              parameterization = object$parameterization,
              test = object$test,
              use.robust = use.robust,
              converged = object$conv == 0,
              tries = object$tries,
              small_sample = isTRUE(object$small_sample),
              at_boundary = isTRUE(object$small_sample) && object$opt_phi[4] <= 0,
              lrt = lrt)
  class(out) <- "summary.power_model"
  out
}

#' @rdname summary.power_model
#' @param x A \code{summary.power_model} object.
#' @param digits Number of significant digits.
#' @export
print.summary.power_model <- function(x, digits = 4, ...) {
  cat("Power model fit (", x$parameterization, " parameterization, ",
      x$test, " test)\n", sep = "")
  cat("  nobs:", x$nobs, "  converged:", x$converged,
      "after", x$tries, "tries\n\n")
  cat("Coefficients", if (x$use.robust) "(robust SEs)", ":\n", sep = "")
  print(x$coefficients, digits = digits)
  cat("\nlogLik:", format(x$logLik, digits = digits + 2),
      "  AIC:", format(x$AIC, digits = digits + 2),
      "  BIC:", format(x$BIC, digits = digits + 2), "\n")
  if (!is.null(x$lrt)) {
    cat("\nLRT of beta3 = 0 (boundary; 50:50 mixture of chi2_0 and chi2_1):\n")
    cat("  LR =", format(x$lrt["LR"], digits = digits),
        "  p =", format.pval(x$lrt["p"], digits = digits), "\n")
    if (x$at_boundary) cat("  beta3 is estimated at the boundary (0); SE not interpretable.\n")
  }
  invisible(x)
}

#' Likelihood ratio tests for nested power models
#'
#' Compares two or more 'power_model' fits to the same significance decisions
#' (same \code{y}, \code{m1}, \code{m2} and \code{test}) by AIC, BIC and
#' likelihood ratio (LR) tests of consecutive models (ordered by the number of
#' parameters). The usual use case is the test of the finite-sample parameter,
#' \code{anova(fit, fit_small_sample)}.
#'
#' If a model with \code{small_sample = TRUE} is compared with the
#' corresponding model without (\code{boundary = NULL}, default), the null
#' hypothesis \eqn{\beta_3 = 0} lies on the boundary of the parameter space,
#' and the p-value is taken from the 50:50 mixture of \eqn{\chi^2_{Df-1}} and
#' \eqn{\chi^2_{Df}} (Self & Liang, 1987, Cases 5 and 6; for one parameter,
#' \eqn{\chi^2_0} and \eqn{\chi^2_1}). Using the naive \eqn{\chi^2_1}
#' reference distribution would double the p-value. Otherwise the standard
#' \eqn{\chi^2_{Df}} reference is used. The \code{"natural"} and
#' \code{"ratio"} parameterizations describe the same model, so fits that
#' differ only in parameterization are not tested (\code{Df = 0}).
#'
#' @param object A 'power_model' object.
#' @param ... Further 'power_model' objects.
#' @param boundary \code{NULL} (default: detect the \eqn{\beta_3} boundary
#'   case automatically), \code{TRUE} (always use the mixture), or
#'   \code{FALSE} (always use \eqn{\chi^2_{Df}}).
#' @return A data frame of class \code{"anova"} with columns \code{npar},
#'   \code{logLik}, \code{AIC}, \code{BIC}, \code{LR}, \code{Df} and
#'   \code{Pr(>LR)}.
#' @references
#' Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. \emph{Journal of the American Statistical Association, 82}(398),
#' 605-610. \url{https://www.jstor.org/stable/2289471}
#' @export
anova.power_model <- function(object, ..., boundary = NULL) {
  mods <- c(list(object), list(...))
  if (length(mods) < 2L) stop("anova.power_model() needs at least two models.")
  if (!all(vapply(mods, inherits, logical(1), what = "power_model"))) {
    stop("All models must be of class 'power_model'.")
  }
  cl <- match.call()
  cl$boundary <- NULL
  nm <- vapply(as.list(cl)[-1L], deparse1, character(1))

  # nested LRTs require identical data and test
  ref  <- mods[[1L]]
  same <- vapply(mods, function(m) {
    identical(m$y, ref$y) && identical(m$m1, ref$m1) &&
      identical(m$m2, ref$m2) && identical(m$test, ref$test)
  }, logical(1))
  if (!all(same)) stop("Models must be fitted to the same data (y, m1, m2) and test.")

  npar <- vapply(mods, function(m) length(m$opt_phi), integer(1))
  ord  <- order(npar)
  mods <- mods[ord]; nm <- nm[ord]; npar <- npar[ord]
  K  <- length(mods)
  ll <- vapply(mods, function(m) as.numeric(m$ll), numeric(1))
  n  <- nobs(ref)

  LR <- Df <- p <- rep(NA_real_, K)
  used_mixture <- FALSE
  for (i in seq_len(K)[-1L]) {
    Df[i] <- npar[i] - npar[i - 1L]
    if (Df[i] < 1) next
    LR[i] <- max(2 * (ll[i] - ll[i - 1L]), 0)
    is_bnd <- if (is.null(boundary)) {
      !isTRUE(mods[[i - 1L]]$small_sample) && isTRUE(mods[[i]]$small_sample)
    } else {
      isTRUE(boundary)
    }
    p[i] <- if (is_bnd) .p_boundary_lrt(LR[i], df = Df[i]) else
      stats::pchisq(LR[i], df = Df[i], lower.tail = FALSE)
    used_mixture <- used_mixture || is_bnd
  }

  tab <- data.frame(npar = npar, logLik = ll,
                    AIC = -2 * ll + 2 * npar, BIC = -2 * ll + log(n) * npar,
                    LR = LR, Df = Df, `Pr(>LR)` = p,
                    check.names = FALSE, row.names = nm)
  heading <- c("Likelihood ratio tests of nested power models\n",
               if (used_mixture) paste0(
                 "p-values for beta3 = 0 from the 50:50 mixture of chi^2_(Df-1)",
                 " and chi^2_Df\n(boundary of the parameter space;",
                 " Self & Liang, 1987, Cases 5-6)\n"))
  structure(tab, heading = heading, class = c("anova", "data.frame"))
}

# --- Helpers -------------------------------------------------------------------

# p-value of an LR statistic whose null distribution is the 50:50 mixture of
# chi^2_(df-1) and chi^2_df (one parameter of interest on the boundary,
# Self & Liang, 1987, Cases 5-6). P(chi^2_0 >= 0) = 1, hence p = 1 for LR = 0.
.p_boundary_lrt <- function(LR, df = 1) {
  if (!is.finite(LR)) return(NA_real_)
  if (LR <= 0) return(1)
  0.5 * stats::pchisq(LR, df = df - 1, lower.tail = FALSE) +
    0.5 * stats::pchisq(LR, df = df, lower.tail = FALSE)
}

# derivative of beta w.r.t. phi (diagonal of the Jacobian),
# cf. stabilityTransformation(); beta3 = phi4 is untransformed
.dbeta_dphi <- function(phi, transform = TRUE) {
  d <- if (isTRUE(transform)) {
    c(-exp(phi[1]), exp(phi[2]), exp(phi[3]))
  } else {
    c(-1, 1, 1)
  }
  if (length(phi) >= 4) d <- c(d, 1)
  d
}
