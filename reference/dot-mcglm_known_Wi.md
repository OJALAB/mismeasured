# Rows of the predictive matrix for known probabilities

Returns the n x K matrix of \\\Pr(Z = \ell \mid \hat Z_i, x_i)\\. With
constant probabilities these are rows of
`.mcglm_predictive_matrix(Pi, pi_z)`. For \\K = 2\\, `p01`, `p10` and
`pi_z` may hold one value per observation, and then \\\Pr(Z = \ell \mid
\hat Z_i, x_i) \propto \Pr(\hat Z_i \mid Z = \ell, x_i)\Pr(Z = \ell \mid
x_i)\\.

## Usage

``` r
.mcglm_known_Wi(z_hat, K, Pi = NULL, p01 = NULL, p10 = NULL, pi_z)
```
