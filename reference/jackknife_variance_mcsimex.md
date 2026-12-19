# Jackknife variance estimation for MC-SIMEX

Computes Var_jk = Var_model - Var_sim at each lambda, then extrapolates
each variance element to lambda = -1.

## Usage

``` r
jackknife_variance_mcsimex(
  theta_list,
  psi_naive,
  naive_fit,
  lambda,
  jk_method,
  fam,
  xi_hat,
  y,
  wt,
  freq = NULL
)
```

## Details

The model variance is a sandwich whose middle matrix sums the squared
scores of the independent units. `wt` are the prior weights of the naive
fit, `wt = freq * trials`: `freq` are the user's frequency weights (a
row stands for `freq` independent units) and `trials` the binomial
denominators of a [`cbind()`](https://rdrr.io/r/base/cbind.html)
response, for which `y` is the success proportion. The score of one unit
is then `trials * (y - mu) * x`, so its square carries `trials^2`;
weighting the squared proportion residual by `wt` alone understated the
variance by the factor `trials`.
