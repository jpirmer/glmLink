# ==============================================================================
# ---- INTERNAL HELPERS --------------------------------------------------------
# ==============================================================================

#' Internal: first upward crossing for a piecewise-linear curve
#'
#' Finds the first x where the piecewise-linear curve y(x) reaches target.
#' For decimal = TRUE, returns the exact linear-interpolation crossing.
#' For decimal = FALSE, returns the first integer >= the crossing.
#'
#' @keywords internal
.first_crossing_piecewise_linear <- function(x, y, target,
                                             decimal = TRUE,
                                             int_tol = 1e-8) {
  ord <- order(x)
  x <- as.numeric(x[ord])
  y <- as.numeric(y[ord])

  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]

  if (!length(x)) return(NA_real_)

  idx <- which(y >= target)
  if (!length(idx)) return(NA_real_)

  i <- idx[1L]

  # If the first observed point is already >= target, take it.
  if (i == 1L) return(as.numeric(x[1L]))

  x0 <- x[i - 1L]
  x1 <- x[i]
  y0 <- y[i - 1L]
  y1 <- y[i]

  if (!is.finite(x0) || !is.finite(x1) ||
      !is.finite(y0) || !is.finite(y1)) {
    return(NA_real_)
  }

  # Should not happen for the first upward crossing, but keep it safe.
  if (y1 == y0) {
    return(if (decimal) as.numeric(x1) else as.numeric(ceiling(x1 - int_tol)))
  }

  root <- x0 + (target - y0) * (x1 - x0) / (y1 - y0)

  if (decimal) {
    as.numeric(root)
  } else {
    as.numeric(ceiling(root - int_tol))
  }
}


#' Internal: coarse-to-fine first crossing for a monotone curve
#'
#' Searches on a coarse grid, finds the first upward crossing,
#' then refines with uniroot().
#'
#' @keywords internal
.first_crossing_monotone <- function(curve_fn, p_target, max_Ns,
                                     decimal, tol,
                                     coarse_by, cap_hard, cap_mult) {
  upper <- max(10L * coarse_by, 10L * ceiling(max_Ns))
  upper <- min(upper, cap_hard)

  repeat {
    coarse_N <- seq.int(2L, upper, by = coarse_by)
    cv <- as.numeric(curve_fn(coarse_N))

    ok  <- is.finite(cv)
    cv  <- cv[ok]
    coarse_N <- coarse_N[ok]

    if (!length(coarse_N)) return(NA_real_)

    pos <- which(cv >= p_target)

    if (length(pos)) {
      first_hit <- min(pos)

      if (first_hit == 1L) {
        return(as.numeric(coarse_N[1L]))
      }

      lo <- coarse_N[first_hit - 1L]
      hi <- coarse_N[first_hit]

      f <- function(N) as.numeric(curve_fn(N) - p_target)

      ur <- try(stats::uniroot(f, lower = lo, upper = hi, tol = tol),
                silent = TRUE)

      if (inherits(ur, "try-error")) return(NA_real_)

      root <- unname(ur$root)

      if (decimal) {
        return(as.numeric(root))
      } else {
        return(as.numeric(ceiling(root - 1e-8)))
      }
    }

    if (upper >= cap_hard) {
      warning(".first_crossing_monotone(): reached cap; returning NA.")
      return(NA_real_)
    }

    new_upper <- as.integer(ceiling(upper * cap_mult))
    if (new_upper <= upper) new_upper <- upper + coarse_by
    upper <- min(new_upper, cap_hard)
  }
}


# ==============================================================================
# ---- LINEAR INTERPOLATION ----------------------------------------------------
# ==============================================================================

#' Fit, predict, and invert linear-interpolation power curve (one-step wrapper)
#'
#' @description
#' Aggregates per-N empirical power, applies a one-sided normal lower bound
#' (\code{p_hat - qnorm(1-alpha) * SE}), then linearly interpolates both
#' curves for prediction and N inversion.
#'
#' @param sig Binary 0/1 vector.
#' @param Ns Numeric vector of observed sample sizes.
#' @param N_interest Numeric vector of N values for P / CI output.
#' @param P_interest Numeric vector of target power levels for N inversion
#'   (same length as \code{N_interest}).
#' @param alpha One-sided CI level (default 0.05).
#' @param target_n_type \code{"decimal"} (default) or \code{"integer"}.
#' @param tol \code{uniroot()} tolerance (default 1e-6).
#' @param tn_coarse_by Integer; coarse grid step size (default 100L).
#' @param tn_cap Integer; hard N search cap (default 1e6).
#' @param tn_cap_multiplier Numeric; grid expansion factor (default 2).
#'
#' @return A \code{data.frame} with columns \code{P}, \code{P_LB},
#'   \code{N_est}, \code{N_est_LB}.
#' @export
FitAndPredict_LinearInterp <- function(sig,
                                       Ns,
                                       N_interest,
                                       P_interest,
                                       alpha             = 0.05,
                                       target_n_type     = c("decimal", "integer"),
                                       tol               = 1e-6,
                                       tn_coarse_by      = 100L,
                                       tn_cap            = 1e6L,
                                       tn_cap_multiplier = 2) {

  stopifnot(length(N_interest) == length(P_interest))

  target_n_type <- match.arg(target_n_type)
  decimal       <- (target_n_type == "decimal")

  agg_p   <- aggregate(sig ~ Ns, FUN = mean)
  agg_n   <- aggregate(sig ~ Ns, FUN = length)

  p_hat   <- agg_p$sig
  n_reps  <- agg_n$sig
  Ns_uniq <- agg_p$Ns

  # Keep everything ordered
  ord <- order(Ns_uniq)
  Ns_uniq <- Ns_uniq[ord]
  p_hat   <- p_hat[ord]
  n_reps  <- n_reps[ord]

  z    <- stats::qnorm(1 - alpha)
  se   <- sqrt(p_hat * (1 - p_hat) / n_reps)
  p_lb <- p_hat - z * se

  # Prediction curves
  fn_P  <- stats::approxfun(x = Ns_uniq, y = p_hat, rule = 2)
  fn_LB <- stats::approxfun(x = Ns_uniq, y = p_lb,  rule = 2)

  P_est <- fn_P(N_interest)
  P_LB  <- fn_LB(N_interest)

  # Inversion: exact first crossing on the piecewise-linear curve
  find_target <- function(p) {
    N_pt <- .first_crossing_piecewise_linear(
      x = Ns_uniq, y = p_hat, target = p,
      decimal = decimal
    )
    N_lb <- .first_crossing_piecewise_linear(
      x = Ns_uniq, y = p_lb, target = p,
      decimal = decimal
    )
    c(N_point = N_pt, N_LB = N_lb)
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


# ==============================================================================
# ---- MONOTONE-INCREASING SPLINES --------------------------------------------
# ==============================================================================

#' Fit, predict, and invert monotone-increasing spline power curve (one-step wrapper)
#'
#' Uses \code{scam::scam()} with a monotone P-spline (\code{bs = "mpi"}).
#' The one-sided lower bound is \code{fit - qnorm(1-alpha) * se.fit}.
#'
#' @param sig Binary 0/1 vector.
#' @param Ns Numeric vector of observed sample sizes.
#' @param N_interest Numeric vector of N values for P / CI output.
#' @param P_interest Numeric vector of target power levels for N inversion
#'   (same length as \code{N_interest}).
#' @param alpha One-sided CI level (default 0.05).
#' @param target_n_type \code{"decimal"} (default) or \code{"integer"}.
#' @param tol \code{uniroot()} tolerance (default 1e-6).
#' @param tn_coarse_by Integer; coarse grid step size (default 100L).
#' @param tn_cap Integer; hard N search cap (default 1e6).
#' @param tn_cap_multiplier Numeric; grid expansion factor (default 2).
#'
#' @return A \code{data.frame} with columns \code{P}, \code{P_LB},
#'   \code{N_est}, \code{N_est_LB}.
#' @export
FitAndPredict_MISplines <- function(sig,
                                    Ns,
                                    N_interest,
                                    P_interest,
                                    alpha             = 0.05,
                                    target_n_type     = c("decimal", "integer"),
                                    tol               = 1e-6,
                                    tn_coarse_by      = 100L,
                                    tn_cap            = 1e6L,
                                    tn_cap_multiplier = 2) {

  stopifnot(length(N_interest) == length(P_interest))

  target_n_type <- match.arg(target_n_type)
  decimal       <- (target_n_type == "decimal")

  cap_hard  <- as.integer(tn_cap)
  coarse_by <- as.integer(tn_coarse_by)

  mod <- scam::scam(sig ~ s(Ns, bs = "mpi"))
  z   <- stats::qnorm(1 - alpha)

  fn_P <- function(N_grid) {
    as.numeric(
      predict(mod, se.fit = TRUE,
              newdata = data.frame(Ns = N_grid))$fit
    )
  }

  fn_LB <- function(N_grid) {
    fit_out <- predict(mod, se.fit = TRUE,
                       newdata = data.frame(Ns = N_grid))
    as.numeric(fit_out$fit - z * fit_out$se.fit)
  }

  P_est <- fn_P(N_interest)
  P_LB  <- fn_LB(N_interest)

  find_target <- function(p) {
    N_pt <- .first_crossing_monotone(
      curve_fn  = fn_P,
      p_target  = p,
      max_Ns    = max(Ns),
      decimal   = decimal,
      tol       = tol,
      coarse_by = coarse_by,
      cap_hard  = cap_hard,
      cap_mult  = tn_cap_multiplier
    )

    N_lb <- .first_crossing_monotone(
      curve_fn  = fn_LB,
      p_target  = p,
      max_Ns    = max(Ns),
      decimal   = decimal,
      tol       = tol,
      coarse_by = coarse_by,
      cap_hard  = cap_hard,
      cap_mult  = tn_cap_multiplier
    )

    c(N_point = N_pt, N_LB = N_lb)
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
