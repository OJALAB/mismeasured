# Likelihood-ratio test of misclassification depending on covariates

Within each true class, compares a multinomial logit (binary for two
observed proxy categories) of the proxy on the non-constant columns of
`x` with an intercept-only fit, on the validation rows of that class.
The statistics and degrees of freedom are summed over the classes that
can be tested; under \\\Pr(\hat Z \mid Z, x) = \Pr(\hat Z \mid Z)\\ the
sum is asymptotically \\\chi^2\\. Sampling on the proxy (audits
stratified on \\\hat Z\\) shifts only the intercepts, so the test is run
without design weights.

## Usage

``` r
.mc_misclass_test(z, z_hat, x, K, w = NULL, min_n = 10)
```

## Arguments

- z, z_hat:

  True and proxy codes of the validation rows (0-based).

- x:

  Covariates of the validation rows.

- K:

  Number of categories.

- w:

  Frequency weights of the validation rows (`NULL`: one each).

- min_n:

  Smallest number of units (rows counted with their frequency weights)
  for a class to be tested.

## Value

`NULL` when `x` has no non-constant column, otherwise a data frame with
one row per class (`part` `"p01"`, `"p10"` for K = 2 and `"z = <code>"`
otherwise) and a last row `"all"` with the combined test.
