# Tests for the finite-sample term beta3 of the crossed-design power model

m1 <- c(20, 50, 300)
m2 <- c(300, 50, 20)

test_that("beta3 = 0 reproduces the two-term model of earlier versions", {
  # natural: sqrt(1 / (b1/m1 + b2/m2))
  expect_equal(power_fun(m1, m2, -1.645, 4, 6),
               pnorm(-1.645 + sqrt(1 / (4 / m1 + 6 / m2))))
  # ratio: b1 * sqrt(m1 m2 / (b2 m2 + m1))
  expect_equal(power_fun(m1, m2, -1.645, .3, .7, parameterization = "ratio"),
               pnorm(-1.645 + .3 * sqrt(m1 * m2 / (.7 * m2 + m1))))
})

test_that("natural and ratio parameterizations coincide, including beta3", {
  d1 <- .3; d2 <- .7; d3 <- 5
  expect_equal(
    power_fun(m1, m2, -1.645, d1, d2, parameterization = "ratio", beta3 = d3),
    power_fun(m1, m2, -1.645, d2 / d1^2, 1 / d1^2, beta3 = d3 / d1^2)
  )
})

test_that("beta3 lowers power but not the maximum attainable power", {
  p0 <- power_fun(m1, m2, -1.645, .3, .7, parameterization = "ratio")
  p3 <- power_fun(m1, m2, -1.645, .3, .7, parameterization = "ratio", beta3 = 5)
  expect_true(all(p3 < p0))
  # m1 -> Inf with fixed m2: Phi(beta0 + beta1 sqrt(m2)), independent of beta3
  expect_equal(power_fun(1e12, 20, -1.645, .3, .7, parameterization = "ratio",
                         beta3 = 5),
               pnorm(-1.645 + .3 * sqrt(20)), tolerance = 1e-6)
})

test_that("boundary p-value follows the 50:50 mixture of chi2_0 and chi2_1", {
  expect_equal(glmLink:::.p_boundary_lrt(0), 1)
  expect_equal(glmLink:::.p_boundary_lrt(qchisq(.9, 1)), .05)
})

test_that("small_sample fit: nesting, information criteria and LRT", {
  grid <- expand.grid(m1 = c(20, 40, 100, 300), m2 = c(20, 40, 100, 300))
  grid <- grid[rep(seq_len(nrow(grid)), each = 50), ]
  dat  <- sim_data(grid, -1.645, .3, .7, parameterization = "ratio",
                   beta3_true = 5, seed = 123)

  f0 <- fit_model(dat, parameterization = "ratio")
  f1 <- suppressWarnings(
    fit_model(dat, parameterization = "ratio", small_sample = TRUE)
  )

  expect_length(coef(f0), 3)
  expect_length(coef(f1), 4)
  expect_gte(coef(f1)[["beta3"]], 0)
  expect_gte(f1$ll, f0$ll - 1e-8)
  expect_equal(f1$nested$ll, f0$ll, tolerance = 1e-4)
  expect_equal(attr(logLik(f1), "df"), 4)

  expect_equal(BIC(f1), -2 * f1$ll + log(nrow(dat)) * 4)
  ic <- AIC(f0, f1)
  expect_equal(ic$AIC, c(-2 * f0$ll + 6, -2 * f1$ll + 8))

  a  <- anova(f0, f1)
  LR <- max(2 * (f1$ll - f0$ll), 0)
  expect_equal(a[2, "Pr(>LR)"], glmLink:::.p_boundary_lrt(LR))
  expect_equal(summary(f1)$lrt[["p"]], a[2, "Pr(>LR)"], tolerance = 1e-4)

  pr <- predict(f1, newdata = data.frame(m1 = 30, m2 = 25))
  expect_true(pr$Power_hat > 0 && pr$Power_hat < 1)
})
