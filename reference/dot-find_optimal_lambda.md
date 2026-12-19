# Find the lambda with the smallest correction

`lambda` counts the misclassification *added* to the observed proxy, so
the grid starts at 0 (the observed proxy itself; \\\lambda = 1\\ in the
notation of Sevilimedu and Yu, 2026). The criterion is the size of the
correction that maps the naive dummy coefficients to the true ones:
\\\|c(\lambda)\|\\ for two categories and, for \\K \> 2\\, the largest
singular value of the correction matrix \\C(\lambda)\\ of
`.compute_k_correction` (which is \\\|c(\lambda)\|\\ when \\K = 2\\).
Added misclassification is a garbling of the proxy, which cannot raise
its covariance with the true category relative to its variance, so the
criterion is smallest at 0 for every valid matrix; the search is kept so
that the criterion is evaluated rather than assumed.

## Usage

``` r
.find_optimal_lambda(Pi, pi_vec, grid = seq(0, 3, by = 0.01))
```

## Arguments

- Pi:

  misclassification matrix.

- pi_vec:

  latent prevalence (a scalar \\P(X = 1)\\ is accepted for two
  categories).

- grid:

  candidate exponents.
