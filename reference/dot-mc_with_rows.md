# Row-specific probabilities for the main study

Adds to the parameters returned by an estimate's `map()`: `Wi` (n x K,
\\\Pr(Z = \ell \mid \hat Z_i, x_i)\\): the proxy's row of the predictive
matrix for constant probabilities, otherwise \\L\_{i\ell}\pi\_\ell(x_i)
/ \sum_m L\_{im}\pi_m(x_i)\\ with \\L\_{i\ell} = \Pr(\hat Z = \hat z_i
\mid Z = \ell, x_i)\\. With a prevalence or misclassification model it
also adds `P` (n x K prevalences) and, for K = 2, the per-row `p01_i`,
`p10_i` and `rho_i`; for K \> 2, `Pi_i`: the n x K x K array of per-row
misclassification matrices, or the constant \\\Pi\\ without a
misclassification model.

## Usage

``` r
.mc_with_rows(par, z_hat, est)
```

## Arguments

- par:

  Output of `est$map(eta)`.

- z_hat:

  Main-study proxy codes.

- est:

  The `"mc_estimate"` object (its main-study designs).
