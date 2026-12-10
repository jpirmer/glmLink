#' Coefficients for \code{nchisq_fit} objects
#'
#' @param object An object of class \code{nchisq_fit}.
#' @param transformed Logical; if \code{TRUE} (default), return interpretable
#'   coefficients \code{(beta0, beta1)}. If \code{FALSE}, return native
#'   coefficients \code{(beta0, beta1_param)} used in estimation.
#' @param ... Ignored.
#' @export
coef.nchisq_fit <- function(object, transformed = TRUE, ...) {
  if (!isTRUE(transformed)) return(object$est_full_native)
  # No need for vcov to transform the mean parameters
  bpar <- object$est_full_native["beta1_param"]
  beta1 <- if (object$param_link == "identity") bpar else exp(bpar)
  c(beta0 = object$est_full_native["beta0"], beta1 = beta1)
}

#' Variance-covariance matrix for \code{nchisq_fit} objects
#'
#' @param object An object of class \code{nchisq_fit}.
#' @param transformed Logical; if \code{TRUE} (default), return the delta-method
#'   vcov on the interpretable scale. If \code{FALSE}, return the native vcov.
#'   The native vcov is computed on-demand (once) via a numeric Hessian.
#' @param ... Ignored.
#' @export
vcov.nchisq_fit <- function(object, transformed = TRUE, ...) {
  # compute/collapse native vcov on demand
  if (any(!is.finite(object$vcov_native))) {
    object$vcov_native <- .nchisq_vcov_native_compute(
      est_native     = object$est_full_native,
      beta0_is_free  = object$beta0_is_free,
      Ns = object$Ns, df = object$df, sig = object$sig,
      control = object$control)
  }
  if (!isTRUE(transformed)) return(object$vcov_native)

  tr <- .nchisq_transform_now(object$est_full_native, object$vcov_native,
                              object$param_link, object$beta0_is_free)
  tr$vcov
}

#' Log-likelihood of a noncentral chi-square power model
#'
#' Bernoulli log-likelihood at the estimates (\code{NA} for a failed fit);
#' \code{df} is 2 with a free \code{beta0} and 1 otherwise. Allows
#' \code{AIC()} and \code{BIC()} across power-model families.
#'
#' @param object An object of class \code{nchisq_fit}.
#' @param ... Ignored.
#' @return Object of class \code{"logLik"}.
#' @export
logLik.nchisq_fit <- function(object, ...) {
  val <- if (anyNA(object$est_full_native)) NA_real_ else
    sum(.nchisq_ll_vec(object$est_full_native, Ns = object$Ns, df = object$df,
                       sig = object$sig, param_link = object$param_link))
  structure(val, df = 1L + object$beta0_is_free, nobs = length(object$sig),
            class = "logLik")
}

#' @export
print.nchisq_fit <- function(x, digits = 4, ...) {
  cat("nchisq_fit (param_link =", x$param_link, ")\n")
  if (!is.null(x$df) && !is.null(x$Ns)) {
    cat("df =", x$df, " | n =", length(x$Ns), "\n\n")
  } else {
    cat("\n")
  }
  cat("Coefficients (interpretable scale):\n")
  print(round(coef(x, transformed = TRUE), digits))
  cat("\nCoefficients (native estimation space):\n")
  print(round(coef(x, transformed = FALSE), digits))
  invisible(x)
}
