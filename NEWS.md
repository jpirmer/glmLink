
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

