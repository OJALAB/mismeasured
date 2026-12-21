# Variance added by a prevalence estimated from the proxies

The rows \\U_i(\theta; \pi)\\ of a Z-estimator gain the first-order
effect of \\\hat\pi\\: \\G_i = U_i + D h_i\\, with \\D = \partial \bar U
/ \partial \pi^\top\\ (numerical) and \\h_i\\ from `.mcglm_pi_em_if`.
The covariance gains \\J^{-1}(S_G - S_U)J^{-\top}/N\\, \\S_G - S_U =
N^{-1}\sum_i w_i (D h_i h_i^\top D^\top + D h_i U_i^\top + U_i h_i^\top
D^\top)\\, which leaves the rest of the covariance as the method
computes it (a sandwich, or the inverse Hessian of `"onestep"`).

## Usage

``` r
.mcglm_pi_em_extra(theta, rows, pi, h, w)
```

## Arguments

- theta:

  Estimate at which the rows vanish on average.

- rows:

  `function(theta, pi)` from `.mcglm_pi_em_rows`.

- pi:

  Estimated prevalence (K-vector).

- h:

  Influence rows from `.mcglm_pi_em_if`.

- w:

  Frequency weights.

## Value

List with `V` (the added covariance of `theta`) and `Dh` (the n x q rows
\\D h_i\\).
