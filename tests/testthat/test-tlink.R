# Tests for the t-link power models (tlink_power_fit and wrappers)

# exact two-sided power of the t-test of one coefficient among k = 2
# predictors (fixed X, lambda = sqrt(f2 * N), df = N - 3)
exact_power <- function(N, f2 = .15, alpha = .05) {
  crit <- qt(1 - alpha / 2, N - 3)
  pt(crit, N - 3, ncp = sqrt(f2 * N), lower.tail = FALSE) +
    pt(-crit, N - 3, ncp = sqrt(f2 * N))
}
df_fun <- function(N) N - 3

set.seed(2026)
Ns  <- rep(seq(6, 130, by = 2), each = 10)
sig <- rbinom(length(Ns), 1, exact_power(Ns))

test_that("nct at the true beta1 is the exact t-test power", {
  # independent check: two-sided t-test = F-test with 1 numerator df
  N  <- c(8, 20, 50, 120)
  p_nct <- .tlink_probs(sqrt(.15), N, N - 3, "nct", .05, TRUE)$p1
  p_F   <- pf(qf(.95, 1, N - 3), 1, N - 3, ncp = .15 * N, lower.tail = FALSE)
  expect_equal(p_nct, p_F, tolerance = 1e-6)
})

test_that("noncentral t family with df = Inf reproduces the probit", {
  set.seed(1)
  s1 <- rbinom(length(Ns), 1, pnorm(-qnorm(.95) + sqrt(.15 * Ns)))
  g  <- glm(s1 ~ sqrt(Ns), family = binomial("probit"))
  f  <- tlink_power_fit(s1, Ns, df = Inf, model = "nct_b0", two_sided = FALSE)
  # probit intercept = beta0 - z_{1 - alpha}
  expect_equal(unname(coef(f) - c(qnorm(.95), 0)), unname(coef(g)),
               tolerance = 1e-4)
  expect_equal(as.numeric(logLik(f)), as.numeric(logLik(g)), tolerance = 1e-6)
})

test_that("model = 'probit' agrees with glm_power_fit()", {
  f <- tlink_power_fit(sig, Ns, model = "probit")
  g <- glm_power_fit(sig, Ns, predictor = "sqrtN")
  expect_equal(unname(coef(f)), unname(coef(g)), tolerance = 1e-4)
  expect_equal(as.numeric(logLik(f)), as.numeric(logLik(g)), tolerance = 1e-6)
})

test_that("nested noncentral t models have larger log-likelihoods", {
  ll <- sapply(c("nct", "nct_b0", "nct_gamma"), function(m)
    as.numeric(logLik(tlink_power_fit(sig, Ns, df = df_fun, model = m))))
  expect_gte(ll[["nct_b0"]], ll[["nct"]] - 1e-6)
  expect_gte(ll[["nct_gamma"]], ll[["nct"]] - 1e-6)
})

test_that("gamma stays within its bounds and is reported on its own scale", {
  f <- tlink_power_fit(sig, Ns, df = df_fun, model = "nct_gamma",
                       gamma_bounds = c(.8, 1.25))
  expect_named(coef(f), c("beta1", "gamma"))
  expect_true(coef(f)[["gamma"]] >= .8 && coef(f)[["gamma"]] <= 1.25)
  expect_equal(dim(vcov(f)), c(2L, 2L))
})

test_that("tlink_target_n() inverts predict()", {
  f  <- tlink_power_fit(sig, Ns, df = df_fun, model = "nct")
  Nh <- tlink_target_n(f, .8, mode = "point")$N
  expect_equal(predict(f, N = Nh), .8, tolerance = 1e-5)
  # the lower bound needs a larger N
  expect_gt(tlink_target_n(f, .8, mode = "lower_bound")$N, Nh)
  # no prediction where df(N) <= 0
  expect_true(all(is.na(predict(f, N = c(2, 3)))))
})

test_that("fitting does not change the random number stream", {
  set.seed(3)
  r1 <- runif(1)
  set.seed(3)
  f  <- tlink_power_fit(sig, Ns, df = df_fun, model = "nct_full")
  r2 <- runif(1)
  expect_identical(r1, r2)
})

test_that("wrappers return the common FitAndPredict output", {
  a <- FitAndPredict_tlink(sig, Ns, df = df_fun, N_interest = c(40, 60),
                           P_interest = c(.8, .9), model = "nct_gamma")
  g <- FitAndPredict_glm(sig, Ns, N_interest = c(40, 60),
                         P_interest = c(.8, .9))
  expect_identical(names(a), names(g))

  res <- FitAndPredict_compare(
    sig, Ns, N_interest = c(40, 60), P_interest = c(.8, .9),
    models = list(probit = list(family = "glm", predictor = "sqrtN"),
                  nct_gamma = list(family = "tlink", model = "nct_gamma",
                                   df = df_fun),
                  no_df = list(family = "tlink", model = "nct")))
  b <- res[res$model == "nct_gamma", names(a)]
  rownames(b) <- NULL
  expect_equal(a, b)
  b <- res[res$model == "probit", names(g)]
  rownames(b) <- NULL
  expect_equal(g, b)
  # errors are caught per model
  expect_true(all(is.na(res$N_est[res$model == "no_df"])))
  expect_match(res$error[res$model == "no_df"][1], "df")
})

test_that("AIC compares power models across families", {
  a <- AIC(glm_power_fit(sig, Ns, predictor = "sqrtN"),
           wald_power_fit(sig, Ns),
           tlink_power_fit(sig, Ns, df = df_fun, model = "nct"))
  expect_equal(a$df, c(2, 2, 1))
  expect_true(all(is.finite(a$AIC)))
})
