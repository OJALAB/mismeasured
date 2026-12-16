# Fit or evaluate one binary nuisance block with proportion fallback

Estimates a logistic regression block for `rho`, `p01`, or `p10` on
validation rows `idx` (or evaluates a supplied `eta_blk`) and returns
its validation influence matrix. Whenever the logistic model is
degenerate, fails to converge, or produces a singular or near-singular
Hessian block \\H_k\\, the block falls back to the standard sample
proportion estimator on `idx` with exact scalar influence function
\\s\_{k,i} = I\_{k,i}(y\_{k,i} - \bar p_k) / \bar I_k\\.

## Usage

``` r
.mcglm_fit_nuisance_block(
  w_val,
  w_main,
  idx,
  y_full,
  ind,
  block_name,
  eta_blk = NULL,
  tol_eig = 1e-07
)
```
