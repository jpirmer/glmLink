#' Internal: map slope parameter & N to the noncentrality lambda(N)
#' @keywords internal
.nchisq_lambda <- function(beta1_param, N, param_link = "identity") {
  if (param_link == "identity") {
    return(pmax(beta1_param * (N-1), 0))
  } else {
    return(exp(beta1_param) * (N-1))
  }
}

#' Internal: Bernoulli negative log-likelihood (fast & stable)
#' @keywords internal
.nchisq_bern_nll <- function(sig, P) {
  P <- pmin(pmax(P, .Machine$double.eps), 1 - .Machine$double.eps)
  -sum(stats::dbinom(x = sig, size = 1L, prob = P, log = TRUE))
}

#' Internal: vectorized log-likelihood contributions (for numeric 'scores' etc.)
#' @keywords internal
.nchisq_ll_vec <- function(beta, Ns, df, sig, param_link = "identity") {
  beta0 <- beta[1]; beta1_param <- beta[2]
  lambda <- .nchisq_lambda(beta1_param, Ns, param_link)
  P <- stats::pchisq(q = beta0, df = df, ncp = lambda, lower.tail = FALSE)
  P <- pmin(pmax(P, .Machine$double.eps), 1 - .Machine$double.eps)
  stats::dbinom(x = sig, size = 1L, prob = P, log = TRUE)
}

#' Internal: scalar negative log-likelihood (wrapper)
#' @keywords internal
.nchisq_nll <- function(beta, Ns, df, sig, param_link = "identity") {
  -sum(.nchisq_ll_vec(beta, Ns, df, sig, param_link))
}


#' returns length(Ns) vector of log L_i(θ) (not negated), with θ = (beta0, bpar) or (bpar)  so we can get score contributions via numDeriv::jacobian for robust I.
#' @keywords internal
.nchisq_ll_vec_free <- function(par_free, Ns, df, sig, beta0_fixed, param_link) {
  if (is.null(beta0_fixed)) {
    beta0 <- par_free[1]; bpar <- par_free[2]
  } else {
    beta0 <- beta0_fixed; bpar <- par_free[1]
  }
  lam <- .nchisq_lambda(bpar, Ns, param_link)
  P   <- stats::pchisq(q = beta0, df = df, ncp = lam, lower.tail = FALSE)
  P   <- pmin(pmax(P, .Machine$double.eps), 1 - .Machine$double.eps)
  # per-observation log-likelihood contributions for Bernoulli:
  stats::dbinom(x = sig, size = 1L, prob = P, log = TRUE)
}

#' sum log-likelihood (not negated) in FREE parameter space
#' @keywords internal
.nchisq_loglik_sum_free <- function(par_free, Ns, df, sig, beta0_fixed, param_link) {
  sum(.nchisq_ll_vec_free(par_free, Ns, df, sig, beta0_fixed, param_link))
}
