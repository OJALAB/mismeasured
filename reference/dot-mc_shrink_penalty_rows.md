# Rows of the shrinkage prior in the induced likelihood

`method = "il"` adds the penalty \\c\\T - \Pi\\\\ of the Dirichlet prior
to its \\\Pi\\ score, with the concentration \\c\\ and the target \\T\\
of the
[`estimate_mc()`](https://ojalab.github.io/mismeasured/reference/estimate_mc.md)
object. With `estimator = "eb"` both are functions of the audit's table
of counts \\C\\, so each audited unit also contributes
\\(\partial\\c\\T - \Pi\\ / \partial C)\\\tilde d_i(e_i - C/n_V)\\ to
the equations (and, for `target = "main"`, each main-study unit the
corresponding term in the proxy counts). These rows sum to zero, so the
estimate is unchanged; in the sandwich they carry the sampling variation
of the target and of the concentration, which the rows of a fixed prior
leave out (the standard errors of \\\Pi\\ then go to zero as \\c\\
grows).

## Usage

``` r
.mc_shrink_penalty_rows(est, Pi, z_hat = NULL, wt_m = NULL)
```

## Arguments

- est:

  An `"mc_estimate"` object.

- Pi:

  K x K matrix at which the penalty is evaluated (the fit's).

- z_hat, wt_m:

  Main-study proxies (0-based) and frequency weights.

## Value

`NULL` when nothing is estimated (no shrinkage, `"dirichlet"`, or a
given target with a given concentration), otherwise a list with `v` (n_V
x K(K-1), rows of the audited units, to be weighted by their frequency
weights) and `m` (n x K(K-1) or `NULL`).
