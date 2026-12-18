# Maximum-likelihood prevalence of one cell with exact zeros

Maximises \\\sum_i w_i \log \sum\_\ell L\_{i\ell}\pi\_\ell\\ over the
simplex: EM iterations, then Newton steps on the classes with positive
prevalence (the support), dropping classes that reach 0 and adding back
classes whose derivative violates the Karush-Kuhn-Tucker conditions.
Classes outside the support are returned as exact zeros.

## Usage

``` r
.mc_cell_em(L, w, boundary_tol = 1e-06)
```

## Arguments

- L:

  Rows of \\\Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)\\ (n x K).

- w:

  Non-negative weights.

- boundary_tol:

  Prevalences below this are set to 0.

## Value

Prevalence vector of length K.
