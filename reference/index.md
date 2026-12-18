# Package index

## Bias-corrected GLM / LM

Analytical bias-correction estimators (BCA, BCM, CS) and the joint
mixture-likelihood one-step estimator for GLMs with a misclassified
covariate.

- [`mcglm()`](https://ojalab.github.io/mismeasured/reference/mcglm.md) :
  Bias-Corrected GLM Estimation with Misclassified Covariates
- [`mclm()`](https://ojalab.github.io/mismeasured/reference/mclm.md) :
  Bias-Corrected Linear Model with Misclassified Covariates

## SIMEX and MC-SIMEX

Simulation-extrapolation for measurement error and misclassification.

- [`simex()`](https://ojalab.github.io/mismeasured/reference/simex.md) :
  SIMEX estimator for GLMs with measurement error or misclassification
- [`misclass()`](https://ojalab.github.io/mismeasured/reference/misclass.md)
  : Generate misclassified data
- [`me()`](https://ojalab.github.io/mismeasured/reference/me.md) :
  Specify a variable measured with error
- [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) :
  Specify a misclassified variable

## Misclassification-matrix utilities

- [`build.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/build.mc.matrix.md)
  : Build a valid misclassification matrix
- [`check.mc.matrix()`](https://ojalab.github.io/mismeasured/reference/check.mc.matrix.md)
  : Check if a misclassification matrix is valid for fractional powers
- [`diag.block()`](https://ojalab.github.io/mismeasured/reference/diag.block.md)
  : Construct a block diagonal matrix

## Validation samples and estimated misclassification

- [`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)
  : Validation sample for misclassification probabilities
- [`as_validation_sample()`](https://ojalab.github.io/mismeasured/reference/as_validation_sample.md)
  : Coerce to a validation sample
- [`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
  : Estimate misclassification probabilities from a validation sample
- [`confint(`*`<mc_estimate>`*`)`](https://ojalab.github.io/mismeasured/reference/confint.mc_estimate.md)
  : Confidence intervals for an estimated misclassification model
- [`control_mc()`](https://ojalab.github.io/mismeasured/reference/control_mc.md)
  : Control settings for estimated misclassification probabilities
- [`diagnose_mc()`](https://ojalab.github.io/mismeasured/reference/diagnose_mc.md)
  : Diagnose an estimated misclassification matrix
- [`suggest_merge()`](https://ojalab.github.io/mismeasured/reference/suggest_merge.md)
  : Suggest categories to merge
- [`merge_levels()`](https://ojalab.github.io/mismeasured/reference/merge_levels.md)
  : Recode categories according to a merge

## Methods for mcglm fits

S3 methods for objects returned by mcglm() and mclm().

- [`summary(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/summary.mcglm.md)
  :

  Summary of an `mcglm` fit

- [`print(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/print.mcglm.md)
  :

  Print method for `mcglm` fits

- [`coef(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/coef.mcglm.md)
  :

  Extract coefficients from an `mcglm` fit

- [`vcov(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/vcov.mcglm.md)
  :

  Variance-covariance matrix of an `mcglm` fit

- [`confint(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/confint.mcglm.md)
  :

  Confidence intervals for an `mcglm` fit

- [`se.mcglm()`](https://ojalab.github.io/mismeasured/reference/se.mcglm.md)
  : Standard errors of coefficient estimates

- [`predict(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/predict.mcglm.md)
  : Linear-predictor or response predictions

- [`fitted(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/fitted.mcglm.md)
  :

  Fitted values for an `mcglm` fit

- [`residuals(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/residuals.mcglm.md)
  :

  Residuals for an `mcglm` fit

- [`logLik(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/logLik.mcglm.md)
  :

  Log-likelihood of an `mcglm` fit

- [`AIC(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/AIC.mcglm.md)
  :

  AIC of an `mcglm` fit

- [`BIC(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/BIC.mcglm.md)
  :

  BIC of an `mcglm` fit

- [`nobs(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/nobs.mcglm.md)
  : Number of observations

- [`family(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/family.mcglm.md)
  :

  Family of an `mcglm` fit

- [`formula(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/formula.mcglm.md)
  :

  Formula of an `mcglm` fit (NULL for matrix interface)

- [`model.matrix(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/model.matrix.mcglm.md)
  :

  Proxy design matrix used by `mcglm`

## Ecosystem integration

Hooks for sandwich/lmtest/marginaleffects and for packages building on
mismeasured.

- [`estfun(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/estfun.mcglm.md)
  :

  Extract empirical estimating functions from an `mcglm` fit

- [`bread(`*`<mcglm>`*`)`](https://ojalab.github.io/mismeasured/reference/bread.mcglm.md)
  :

  Bread matrix for an `mcglm` fit

- [`mc_parse_formula()`](https://ojalab.github.io/mismeasured/reference/mc_parse_formula.md)
  :

  Parse an
  [`mc()`](https://ojalab.github.io/mismeasured/reference/mc.md) model
  formula

## Other methods

- [`refit()`](https://ojalab.github.io/mismeasured/reference/refit.md) :
  Refit a SIMEX model with a different extrapolation function
