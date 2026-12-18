# Compute per-observation drift m_i(psi) for multicategory misclassification

\\m_i = \sum\_{j,\ell} \Pi\_{j\ell}\pi\_\ell \hat\xi_j
\\\mu\_\ell(x_i) - \mu_j(x_i)\\\\, with `Pi` and `pi_z` constant or
given per row (see `.mcglm_joint_rows`).

## Usage

``` r
.mcglm_compute_m_multi(psi, x, K, mu_fun, Pi, pi_z)
```
