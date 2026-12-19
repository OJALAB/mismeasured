# Jackknife variance estimation for SIMEX (continuous measurement error)

Computes Var_model (mean of model-based vcov across B refits) minus
Var_sim (empirical covariance of B coefficient estimates) at each
lambda, then extrapolates to lambda = -1.

## Usage

``` r
jackknife_variance_simex(
  theta_list,
  naive_fit,
  lambda,
  jk_method,
  vcov_model_list = NULL,
  Var_naive = NULL,
  sim_scale = 1
)
```

## Details

This follows the Stefanski & Cook (1995) measurement-error jackknife,
where Var_model at each lambda is the average of vcov(glm_b) across the
B simulation replicates. The per-lambda model vcov averages are computed
in C++ and passed in via `vcov_model_list`.

With frequency weights the gaussian dispersion divides by the sum of the
weights minus the number of coefficients, as for the expanded data;
`Var_naive` carries the naive covariance on that scale
([`glm()`](https://rdrr.io/r/stats/glm.html) divides by the number of
rows minus the number of coefficients).
