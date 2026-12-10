
### glmLink 0.7.0

* New t-link power models for t-tests with `df(N)` degrees of freedom (e.g., a regression coefficient with `df = N - k - 1`): `tlink_power_fit()` with the noncentral t family (`"nct"`, `"nct_b0"`, `"nct_gamma"`, `"nct_full"`), the shifted central t links (`"tlink_naive"`, `"tlink_offset"`) and the MSPE probit (`"probit"`, as a fallback).
  * `df` is a function of N (or a constant) and is evaluated at every N used for fitting, prediction and inversion.
  * Methods `print()`, `coef()`, `vcov()`, `logLik()`, `nobs()`, `predict()`, `confint()`; `tlink_target_n()` and the one-step wrapper `FitAndPredict_tlink()` with the same output as `FitAndPredict_glm()`.
  * Restarts after failed optimization are deterministic, so fitting does not change the random number stream of a simulation.
* New `FitAndPredict_compare()`: several power models of any family on the same decisions, one long table with required N, logLik, AIC, BIC, convergence, run time, warnings and errors (caught per model).
* New `logLik()` methods for `glm_power_fit`, `wald_power_fit` and `nchisq_fit`, so `AIC()` and `BIC()` compare models across families.
* README: section on the t-link family and figures on the size of the finite-sample term of the crossed design; README.md is now generated from `README.Rmd`.

### glmLink 0.6.0

* Crossed-design power model (`power_fun()`, `fit_model()`): optional finite-sample term `beta3 / (m1 * m2)` (residual term of Westfall et al., 2014; Jiang et al., 2026, Sec. 4.1). Estimated with `fit_model(..., small_sample = TRUE)`, default `FALSE` keeps the two-term model.
  * `beta3` is estimated on its original scale with `beta3 >= 0`; the nested two-term fit is used as start and stored for the test of `beta3 = 0`.
  * The non-natural parameterization is now called `"ratio"` (checked via `match.arg()`).
* New `anova()` method for `power_model` objects: LR tests of nested models, with the 50:50 mixture of chi^2_0 and chi^2_1 for `beta3 = 0` (Self & Liang, 1987, Case 5).
* New `summary()` and `vcov()` methods for `power_model` objects; `AIC()` now works for several models, `BIC()` works via `logLik()`.
* `sim_data()` gets `beta3_true`.
* Add README and first tests (testthat).

### glmLink 0.4.0

* Add linear interpolation and non-decreasing splines and crude and non-parametric approximations of the power curve.

### glmLink 0.3.0

* Add versions of glms with a power link function, which allows users to specify a power transformation of the response variable in their generalized linear models. These include Probit/Logit regression (with $N$ and $\sqrt{N}$ as a predictor).
  * Probit-regression with $\sqrt{N}$ as a predictor can be used as a model-implied simulation-based power model for the $z$-Test, which is a common test for comparing two means. This allows users to perform power analyses for the $z$-Test using a more flexible modeling approach that can account for non-linear relationships between the sample size and the power of the test. 

### glmLink 0.2.0

* Add non-central chi-squared distribution to the list of supported distributions for power calculations. This allows users to perform power analyses for tests that involve non-central chi-squared distributions, such as certain types of likelihood ratio tests.
  * This should be the model-implied simulation-based power model LRTs.


### glmLink 0.1.0

* Add a fittable power for cross-classified LMMs, which is a common use case for glmLink. This allows users to specify a power parameter that can be estimated from the data, providing more flexibility in modeling the relationship between the response variable and the predictors.
  * This should be the model-implied simulation-based power model for cross-classified LMM.

### glmLink 0.0.1

* Initial commit of the glmLink package with first working functions

