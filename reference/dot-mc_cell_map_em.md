# Posterior mode of the prevalence of one cell under a Dirichlet prior

EM for \\\max\_\pi \sum_i w_i \log \sum\_\ell L\_{i\ell}\pi\_\ell +
\sum\_\ell a\_\ell \log \pi\_\ell\\: \\\pi \leftarrow (\sum_i w_i
p_i(\pi) + a) / (\sum_i w_i + \sum\_\ell a\_\ell)\\ with the posterior
class probabilities \\p_i\\. The objective is concave, so the fixed
point is the unique mode; it is positive wherever \\a\_\ell \> 0\\.

## Usage

``` r
.mc_cell_map_em(L, w, a, maxit = 10000L, tol = 1e-13)
```

## Arguments

- L:

  Rows of \\\Pr(\hat Z = \hat z_i \mid Z = \ell, x_i)\\ (n x K).

- w:

  Non-negative weights.

- a:

  Pseudo-counts (length K).

## Value

Prevalence vector of length K.
