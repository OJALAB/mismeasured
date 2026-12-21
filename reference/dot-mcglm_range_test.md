# Range test from the probabilities given to or estimated by mcglm()

Takes \\(\Pi, \pi)\\ from the estimate (averages for covariate-
dependent probabilities) or from the supplied `Pi`, or `p01`/`p10`
(means of per-observation rates), and `pi_z`; without `pi_z`, \\\pi\\ is
the EM prevalence of the main-study proxies, whose variance the standard
errors include (also when `pi_em` says that `pi_z` is that EM
prevalence).

## Usage

``` r
.mcglm_range_test(
  y,
  z_hat,
  K,
  family,
  wt,
  est,
  Pi,
  pi_z,
  p01,
  p10,
  levels = NULL,
  pi_em = FALSE
)
```

## Value

Output of `.mc_range_test`, or `NULL` when the probabilities are not
available (`c1`/`c2` only).
