# Estimating-function rows of the empirical-Bayes estimate

Rows whose influence \\-A\_{\Pi\Pi}^{-1} g_u\\ is that of the estimate
with its target and concentration estimated: for validation unit \\i\\,
\\g_i = -A\_{\Pi\Pi}\\(d\hat\Pi/dC)\\\tilde d_i(e_i - C/n_V)\\ with
\\e_i\\ the indicator of its cell of the table and \\\tilde d_i\\ its
normalised design weight; for `target = "main"` main unit \\i\\ adds
\\-A\_{\Pi\Pi}\\(d\hat\Pi/dP)\\(h_i - P/N)\\ with \\h_i\\ the indicator
of its proxy. They replace the rows \\\tilde d_i 1(Z_i = \ell)\\1(\hat
Z_i = j) - \Pi\_{j\ell}\\\\, which hold the target and the concentration
fixed.

## Usage

``` r
.mc_shrink_rows(C, shrink, control, vb, d_pi, z_hat, wt_m, A_pp)
```

## Arguments

- C, shrink, control:

  As in `.mc_shrink_influence`.

- vb:

  Bound validation sample.

- d_pi:

  Normalised design weights of the validation units.

- z_hat, wt_m:

  Main-study proxies and frequency weights.

- A_pp:

  Jacobian block of the \\\Pi\\ equations.

## Value

List with `v` (n_V x K(K-1)) and `m` (n x K(K-1), or `NULL`).
