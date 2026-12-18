# Test-inversion intervals for the class means and coefficients

Test-inversion intervals for the class means and coefficients

## Usage

``` r
.mc_inversion_ci(mu, V, family, level = 0.95)
```

## Arguments

- mu:

  Unconstrained class means \\\tilde\mu\\ (they may lie outside the
  range of the outcome).

- V:

  Their K x K covariance.

- family:

  Family of the outcome model (link and range of the mean).

- level:

  Confidence level.

## Value

List with `coef` ((K - 1 + 1) x 2: the class coefficients \\g(\mu_l) -
g(\mu_0)\\, then the intercept \\g(\mu_0)\\) and `means` (K x 2). An
interval is `NA` when the Wald region misses the range (the
misclassification model does not fit the study).
