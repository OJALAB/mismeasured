# Improved MC-SIMEX: corrected-moment estimator and its covariance

For a replicate with design \\\xi^\* = (R^\*, x)\\ (\\R^\*\\: dummies of
the proxy resampled through \\\Pi^\lambda\\, so that \\M = \Pi^{1 +
\lambda}\\ relates it to the true category), the naive coefficients
\\\theta\\ satisfy, in a linear model \\Y = D'\gamma + x'\alpha +
\varepsilon\\ with true dummies \\D\\, \$\$Q\theta = E(\xi^\*
D')\gamma + E(\xi^\* x')\alpha, \qquad Q = E(\xi^\* \xi^{\*\prime}).\$\$
Both moments on the right are identified from the observed data and
\\\Pi\\: \\E(R^\* D') = M\_{++}\\\mathrm{diag}(\pi\_+)\\ and \\E(x 1\\X
= l\\) = \[E(x 1\\\hat Z = \cdot\\)\Pi^{-T}\]\_l\\ (nondifferential
misclassification). The corrected coefficients are \\G^{-1} Q \theta\\
with \\G = \[E(\xi^\* D'), E(\xi^\* x')\]\\. Without other covariates,
and whenever the misclassified covariate is uncorrelated with them in
the sample, this is the correction factor \\c(\lambda)\\ of Sevilimedu
and Yu (2026) and its K-level extension; with correlated covariates it
remains exact for the linear model, where the factor \\c(\lambda)\\
alone is biased.

## Usage

``` r
.improved_mcsimex(
  y,
  z_hat,
  x_mat,
  Pi,
  K,
  family,
  wt,
  freq = NULL,
  lambda,
  B,
  seed,
  pi_vec,
  vcov = TRUE
)
```

## Arguments

- y, z_hat, x_mat:

  response, 0-based proxy codes and the design of the error-free
  covariates (with the intercept column).

- Pi:

  misclassification matrix; `K` its dimension.

- family:

  GLM family (canonical link).

- wt:

  prior weights of the naive fit (frequency weights times the binomial
  trial counts).

- freq:

  frequency weights (`NULL`: one per row).

- lambda, B, seed:

  added-misclassification exponents, replicates per exponent, and the
  seed of the resampling (the caller's random-number stream is
  restored).

- pi_vec:

  latent prevalence used in \\E(R^\* D')\\.

- vcov:

  compute the covariance?

## Value

A list with the corrected `coefficients`, their `vcov`, the corrected
replicates `theta` (one matrix per lambda), the mean transformation per
lambda (`transform`) and the number of refits that did not converge.

## Details

The covariance is the sandwich of the per-observation influence
functions of the average over replicates. It therefore accounts for the
sampling error of the naive fit, of the estimated prevalence and
cross-moments, and for the share of the resampling noise that the
average over `B` and `lambda` leaves.
