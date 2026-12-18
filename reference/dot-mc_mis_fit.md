# Fit the misclassification model of one true class

Separate slopes: a weighted multinomial logit of the proxy code. Shared
slopes: the likelihood factorises into a binary logit of being
misclassified on the covariates and the constant split of the errors
among the other categories, so the fit is a weighted logistic regression
plus proportions (intercept of error type \\c\\: the logit intercept
plus \\\log\\ of its share). Error types fixed at zero are left out. The
weights are scaled to mean 1 for the logit, which leaves its estimating
equations unchanged: [`glm.fit()`](https://rdrr.io/r/stats/glm.html)'s
binomial starting values treat weights as numbers of trials, so large
design weights start it at fitted probabilities near 0 and 1, from which
it can diverge.

## Usage

``` r
.mc_mis_fit(code, V, weights, K, con, l, prior = NULL)
```

## Arguments

- code:

  Proxy codes \\(\hat z - \ell) \bmod K\\ (0: correct).

- V:

  Design matrix.

- weights:

  Non-negative weights.

- K:

  Number of categories.

- con:

  Output of `.mc_mis_constraint`.

- l:

  True class (0-based).

- prior:

  Optional pseudo-units of the class (`.mc_mis_prior_data`): rows `V`
  with weights `a`, spread over the proxy codes as `T`; they enter as
  fractional observations.

## Value

Free parameters \\\theta\_\ell\\.
