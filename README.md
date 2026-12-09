# glmLink

Theory-derived power models for binary significance decisions, e.g., for
model-implied simulation-based power estimation (MSPE).

> The package name may change in a future version: not all models are GLMs
> (see below), but all are fitted by maximum likelihood with a link that is
> derived from the asymptotic distribution of the test statistic.

## Purpose

In simulation-based power analysis, every simulated data set yields a binary
significance decision $S_i$. `glmLink` models the probability of a significant
result as a function of the sample size(s),

$$
P(S_i = 1 \mid n_i) = F\big(\beta_0 + \mathrm{ncp}(n_i)\big),
$$

where the inverse link $F$ and the noncentrality function $\mathrm{ncp}(\cdot)$
are not chosen ad hoc but follow from the asymptotic distribution of the test
statistic:

* For a Wald $z$-test, asymptotic normality of the estimator gives a probit
  model with $\sqrt{N}$ as predictor, $\beta_0 = -q(1-\alpha)$ and
  $\beta_1 = |\vartheta_0| / \sqrt{\mathrm{AVAR}}$ (Irmer et al., 2024a, Eqs. 5-6).
* For $\chi^2$-type tests (e.g., likelihood ratio tests), the noncentral
  $\chi^2$ distribution with a noncentrality that grows linearly in $N$.
* For fixed effects in designs with crossed random factors (subjects $\times$
  items), the variance decomposition of the estimator (Westfall et al., 2014;
  Jiang, 2025; Jiang et al., 2026).

All models are fitted to the Bernoulli likelihood of the decisions by maximum
likelihood. Some of them are GLMs (probit/logit with $N$ or $\sqrt{N}$), the
others are nonlinear in their parameters. The fitted power curves yield
predicted power with confidence bands and can be inverted to find the sample
size required for a target power. Using the lower confidence bound guards
against the simulation error of the power curve, as in MSPE (Irmer et al.,
2024a, 2024b).

## Installation

```r
# install.packages("remotes")
remotes::install_github("jpirmer/glmLink")
# development version
remotes::install_github("jpirmer/glmLink@dev")
```

## Power models

| Model | Power curve | Test | Functions |
|:------|:------------|:-----|:----------|
| Probit with $\sqrt{N}$ (MSPE) | $\Phi(\beta_0 + \beta_1\sqrt{N})$ | one-sided $z$/Wald test | `glm_power_fit()`, `FitAndPredict_glm()` |
| Probit/logit with $N$ or $\sqrt{N}$ | $g^{-1}(\beta_0 + \beta_1 f(N))$ | comparison models | `glm_power_fit()`, `FitAndPredict_glm()` |
| Two-sided Wald | $\Phi(-\beta_0 + \beta_1\sqrt{N}) + \Phi(-\beta_0 - \beta_1\sqrt{N})$, $\beta_0 > 0$ | two-sided $z$/Wald test (Irmer et al., 2024a, Eq. B2) | `wald_power_fit()`, `FitAndPredict_Wald()` |
| Noncentral $\chi^2$ | $P\big(\chi^2_{df}(\lambda) > \beta_0\big)$, $\lambda = \beta_1 (N - 1)$ | LRT / $\chi^2$ test with $df$ degrees of freedom | `nchisq_fit()`, `FitAndPredict_nchisq()` |
| Crossed design | $\Phi\big(\beta_0 + \mathrm{ncp}(m_1, m_2)\big)$, see below | $z$-test of a fixed effect with crossed random effects | `power_fun()`, `fit_model()` |
| Nonparametric benchmarks | linear interpolation; monotone P-spline (`scam`) | none (no theory) | `FitAndPredict_LinearInterp()`, `FitAndPredict_MISplines()` |

**Boundary tests.** For the likelihood ratio test of a single parameter on the
boundary of the parameter space (e.g., one variance component), the null
distribution is the 50:50 mixture of $\chi^2_0$ and $\chi^2_1$ (Self & Liang,
1987, Case 5). Asymptotically, the statistic is $\max(0, Z)^2$ with $Z$ the
standardized unrestricted estimate, and the mixture critical value is
$q(1-\alpha)^2$. The test therefore rejects if and only if $Z > q(1-\alpha)$,
i.e., it is the one-sided $z$-test, and its power curve is the probit model
$\Phi(\beta_0 + \beta_1\sqrt{N})$ with $\beta_0 = -q(1-\alpha)$. Here, $N$ is the
number of units the variance is estimated from (e.g., clusters). This argument
holds under local alternatives and should be checked by simulation for the
model at hand.

## Crossed designs

For a fixed effect in a design with $m_1$ subjects and $m_2$ items, the inverse
squared noncentrality is a sum of a subject, an item, and a residual term
(Westfall et al., 2014, p. 2026; Jiang et al., 2026, Sec. 4.1):

$$
\mathrm{ncp}^{-2} \propto \frac{V_\text{sub}}{m_1} + \frac{V_\text{item}}{m_2} + \frac{V_\text{res}}{m_1 m_2}.
$$

`power_fun()` offers two equivalent parameterizations:

| `parameterization` | $\mathrm{ncp}(m_1, m_2)$ | Meaning of the parameters |
|:---|:---|:---|
| `"natural"` | $\left(\dfrac{\beta_1}{m_1} + \dfrac{\beta_2}{m_2} + \dfrac{\beta_3}{m_1 m_2}\right)^{-1/2}$ | subject, item, and residual contribution, each divided by the squared effect |
| `"ratio"` | $\beta_1\left(\dfrac{\beta_2}{m_1} + \dfrac{1}{m_2} + \dfrac{\beta_3}{m_1 m_2}\right)^{-1/2}$ | effect relative to the item contribution; subject-to-item ratio; residual-to-item ratio |

For the fully crossed LMM of Westfall et al. (2014, p. 2026),
$\mathrm{ncp} = d \big/ \big(2\sqrt{V_{P\times C}/p + V_{S\times C}/q + V_E/(2pq)}\big)$,
so that in the `"ratio"` form $\beta_1 = d/(2\sqrt{V_{S\times C}})$,
$\beta_2 = V_{P\times C}/V_{S\times C}$, and $\beta_3 = V_E/(2V_{S\times C})$.

Properties:

* **Maximum attainable power.** For fixed $m_2$ and $m_1 \to \infty$, power
  converges to $\Phi(\beta_0 + \beta_1\sqrt{m_2})$ (`"ratio"`), i.e., below one
  (Westfall et al., 2014, p. 2032). Additional subjects cannot compensate for
  too few items, and vice versa.
* **Rate.** If both sample sizes grow proportionally, $\mathrm{ncp}$ grows like
  $\sqrt{m_1 + m_2}$, the rate that Jiang (2025, Theorem 1 and Supplement)
  established for GLMMs with crossed random intercepts under this growth
  condition (Eq. 25).
* **Finite-sample term $\beta_3$.** The residual term is exact in the crossed
  random-intercept LMM (Jiang et al., 2026, Sec. 4.1) and appears in the
  noncentrality of Westfall et al. (2014), but it is of lower order and
  therefore absent from the leading-term asymptotics (Jiang et al., 2026,
  Result 3.1). Omitting it overestimates power for small $m_1$ and $m_2$.
  `beta3 = 0` (default) gives the two-term model; `fit_model(..., small_sample = TRUE)`
  estimates $\beta_3 \ge 0$.
* **Test of $\beta_3 = 0$.** The null value lies on the boundary of the
  parameter space. `summary()` and `anova()` therefore use the 50:50 mixture of
  $\chi^2_0$ and $\chi^2_1$ (Self & Liang, 1987, Case 5), i.e.,
  $p = P(\chi^2_1 \ge LR)/2$. The naive $\chi^2_1$ reference would double the
  $p$-value.
* **Identification of $\beta_3$.** Because the residual term is of order
  $1/(m_1 m_2)$, $\beta_3$ is only informed by the smallest designs and is often
  weakly identified (see the large standard error in the example). Small
  $m_1$ and $m_2$ in the simulation design and many replications help.

## Example: crossed design

```r
library(glmLink)

# 1) Design: numbers of subjects (m1) and items (m2), 100 replications each
grid <- expand.grid(m1 = c(20, 50, 100, 200, 300),
                    m2 = c(20, 50, 100, 200, 300))
grid <- grid[rep(seq_len(nrow(grid)), each = 100), ]

# 2) Significance decisions. Here simulated from the model itself; in practice
#    y is the significance decision of a fitted GLMM per simulated data set.
dat <- sim_data(grid, beta0_true = -1.645, beta1_true = .3, beta2_true = .7,
                beta3_true = 5, parameterization = "ratio", seed = 2026)

# 3) Two-term model and model with finite-sample term
fit2  <- fit_model(dat, parameterization = "ratio")
fit2s <- fit_model(dat, parameterization = "ratio", small_sample = TRUE)
summary(fit2s)
#> Power model fit (ratio parameterization, onesided test)
#>   nobs: 2500   converged: TRUE after 1 tries
#>
#> Coefficients:
#>       Estimate Std. Error
#> beta0  -1.7093    0.12399
#> beta1   0.3061    0.01690
#> beta2   0.7033    0.08006
#> beta3   2.4575    9.56527
#>
#> logLik: -1308.44   AIC: 2624.88   BIC: 2648.18
#>
#> LRT of beta3 = 0 (boundary; 50:50 mixture of chi2_0 and chi2_1):
#>   LR = 0.0724   p = 0.3939

# 4) Model comparison
AIC(fit2, fit2s)
#>       df      AIC
#> fit2   3 2622.955
#> fit2s  4 2624.882
BIC(fit2, fit2s)
#>       df      BIC
#> fit2   3 2640.427
#> fit2s  4 2648.178
anova(fit2, fit2s)
#> Likelihood ratio tests of nested power models
#>
#> p-values for beta3 = 0 from the 50:50 mixture of chi^2_(Df-1) and chi^2_Df
#> (boundary of the parameter space; Self & Liang, 1987, Cases 5-6)
#>
#>       npar  logLik    AIC    BIC       LR Df Pr(>LR)
#> fit2     3 -1308.5 2622.9 2640.4
#> fit2s    4 -1308.4 2624.9 2648.2 0.072401  1  0.3939

# 5) Predicted power with delta-method CIs; the last design approximates the
#    maximum attainable power for 25 items
predict(fit2s, newdata = data.frame(m1 = c(30, 300, 1e6), m2 = 25))$Power_hat
#> [1] 0.3000666 0.4100403 0.4290617
```

## Example: one sample size (MSPE for the $z$-test)

```r
set.seed(1)
Ns  <- rep(seq(20, 400, by = 20), each = 50)
sig <- rbinom(length(Ns), 1, pnorm(-1.645 + 0.15 * sqrt(Ns)))

fit <- glm_power_fit(sig, Ns, family = "probit", predictor = "sqrtN")
coef(fit)
#>   beta0   beta1
#> -1.7593  0.1526

# power at N_interest and required N for P_interest (point and lower bound)
FitAndPredict_glm(sig, Ns, N_interest = c(100, 200), P_interest = c(.8, .9),
                  family = "probit", predictor = "sqrtN")
#>   N_interest P_interest         P      P_LB    N_est N_est_LB
#> 1        100        0.8 0.4077415 0.3721514 290.5173 314.1415
#> 2        200        0.9 0.6549498 0.6276300 397.1061 436.7055
```

## Arguments

### `power_fun()`

| Argument | Description |
|:---|:---|
| `m1`, `m2` | Number of subjects and number of items (vectors). |
| `beta0` | Intercept on the probit scale; asymptotically $-q(1-\alpha)$ for a one-sided test. |
| `beta1`, `beta2` | Slope parameters, meaning depends on `parameterization` (see above). |
| `alpha` | Significance level; not used in the computation (enters via `beta0`). |
| `test` | `"onesided"` (default) or `"twosided"` (Wald variant, Irmer et al., 2024a, Eq. B2). |
| `parameterization` | `"natural"` (default) or `"ratio"`. |
| `beta3` | Finite-sample parameter $\ge 0$; `0` (default) gives the two-term model. |

### `fit_model()`

| Argument | Description |
|:---|:---|
| `dat` | Data frame with columns `y` (0/1 significance decision), `m1`, `m2`. |
| `alpha`, `test`, `parameterization` | As in `power_fun()`. |
| `start` | Optional start on the optimization scale (see `stabilityTransformation()`), length 3, or 4 with `small_sample = TRUE`. Default: built-in start; with `small_sample = TRUE` the nested fit plus `beta3 = 1`. |
| `transform` | If `TRUE` (default), `beta0`, `beta1`, `beta2` are optimized on the log scale; `beta3` is always optimized on its original scale with `beta3 >= 0`. |
| `max_tries`, `jitter_scale` | Maximum number of optimization attempts and jitter of the start after a failed attempt. |
| `eps_flat_sd`, `eps_edges` | Thresholds to reject flat or degenerate power curves. |
| `small_sample` | If `TRUE`, `beta3` is estimated; default `FALSE`. |

### `sim_data()`

| Argument | Description |
|:---|:---|
| `M1M2_grid` | Data frame with columns `m1`, `m2`; one row per simulated decision. |
| `beta0_true`, ..., `beta3_true` | True parameters of `power_fun()` (`beta3_true = 0` by default). |
| `alpha`, `test`, `parameterization` | As in `power_fun()`. |
| `seed` | Optional random seed. |

### Methods for `power_model` objects

| Method | Description |
|:---|:---|
| `print()`, `coef()` | Estimates on the scale of `power_fun()`. |
| `summary(object, use.robust = FALSE)` | Estimates with delta-method (or sandwich) SEs, logLik, AIC, BIC, and the boundary LRT of `beta3 = 0`. |
| `vcov(object, use.robust = FALSE, scale = "beta")` | Covariance matrix on the `"beta"` or optimization (`"phi"`) scale. |
| `anova(object, ..., boundary = NULL)` | LR tests of nested fits; `boundary = NULL` detects the `beta3` boundary case automatically. |
| `logLik()`, `AIC()`, `BIC()`, `nobs()` | Information criteria; `AIC()` and `BIC()` accept several models. `nobs` is the number of decisions. |
| `predict(object, newdata, level = .95, use.robust = FALSE)` | Predicted power with delta-method SEs and CIs for `newdata` with columns `m1`, `m2`. |

### Other model families

| Argument | Functions | Description |
|:---|:---|:---|
| `sig`, `Ns` | all | Significance decisions (0/1) and sample sizes. |
| `beta0_fixed` | all | `NULL`: intercept/threshold estimated; numeric: fixed; `TRUE`: fixed to the theoretical value (`qnorm(alpha)`/`qlogis(alpha)` for `glm_power_fit()`, `abs(qnorm(alpha))` for `wald_power_fit()`, `qchisq(.95, df)` for `nchisq_fit()`). |
| `family`, `predictor` | `glm_power_fit()` | `"probit"` or `"logit"`; `"N"` or `"sqrtN"`. |
| `df`, `control`, `start` | `nchisq_fit()` | Degrees of freedom of the $\chi^2$ test, control list from `nchisq_control()`, optional start. |
| `alpha` | all except `nchisq_*` | One-sided level of the confidence bounds (and of fixed thresholds); for `nchisq_fit()` set via `nchisq_control(default_alpha = )`. |
| `vcov_type` | `glm_power_fit()`, `wald_power_fit()` | `"observed"` (model-based) or `"sandwich"`. |
| `ci_method` | `glm_power_fit()` | `"delta-link"` (default), `"delta"`, or `"logit-delta"`. |
| `target_n_type` | all | `"decimal"` or `"integer"` solution for the required $N$ (for `nchisq_fit()` via `nchisq_control()`). |
| `tol`, `tn_coarse_by`, `tn_cap`, `tn_cap_multiplier` | all | Tolerance of `uniroot()` and coarse-to-fine search for the required $N$ (for `nchisq_fit()` via `nchisq_control()`). |
| `N_interest`, `P_interest` | `FitAndPredict_*()` | Sample sizes for predicted power; target powers for the required $N$. The wrappers return `P`, `P_LB`, `N_est`, `N_est_LB`. |

See the help pages (e.g., `?glm_power_fit`, `?nchisq_control`) for details.

## References

Irmer, J. P., Klein, A. G., & Schermelleh-Engel, K. (2024a). Model-implied
simulation-based power estimation for correctly specified and distributionally
misspecified models: Applications to nonlinear and linear structural equation
models. *Behavior Research Methods, 56*, 8955–8991.
https://doi.org/10.3758/s13428-024-02507-z

Irmer, J. P., Klein, A. G., & Schermelleh-Engel, K. (2024b). Estimating power
in complex nonlinear structural equation modeling including moderation effects:
The powerNLSEM R-package. *Behavior Research Methods, 56*, 8897–8931.
https://doi.org/10.3758/s13428-024-02476-3

Jiang, J. (2025). Asymptotic distribution of maximum likelihood estimator in
generalized linear mixed models with crossed random effects. *The Annals of
Statistics, 53*(3), 1298–1318. https://doi.org/10.1214/25-AOS2504
(Supplement: https://doi.org/10.1214/25-AOS2504SUPP)

Jiang, J., Wand, M. P., & Ghosh, S. (2026). Precise asymptotics for linear mixed
models with crossed random effects. *Statistical Theory and Related Fields*.
https://doi.org/10.1080/24754269.2026.2633805

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood
estimators and likelihood ratio tests under nonstandard conditions. *Journal of
the American Statistical Association, 82*(398), 605–610.
https://www.jstor.org/stable/2289471

Westfall, J., Kenny, D. A., & Judd, C. M. (2014). Statistical power and optimal
design in experiments in which samples of participants respond to samples of
stimuli. *Journal of Experimental Psychology: General, 143*(5), 2020–2045.
https://doi.org/10.1037/xge0000014

## License

MIT © 2026 Julien P. Irmer
