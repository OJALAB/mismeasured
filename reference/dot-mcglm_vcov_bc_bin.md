# Sandwich variance for BCA/BCM estimators (binary)

`corrected = TRUE`: the variance at fixed misclassification
probabilities (`.mcglm_vcov_bc_stacked`; for iterated BCM, which solves
the corrected-score equation, the CS sandwich). `corrected = FALSE`: the
drifting-regime variance of Battaglia et al. (2025), the naive sandwich
\\A^{-1} C A^{-1}\\ at the naive estimate.

## Usage

``` r
.mcglm_vcov_bc_bin(
  psi_bc,
  y,
  xi_hat,
  x,
  family,
  p01 = NULL,
  p10 = NULL,
  pi_z = NULL,
  c1 = NULL,
  c2 = NULL,
  psi_naive = NULL,
  type = c("bca", "bcm"),
  corrected = FALSE,
  wt = NULL,
  iterate = FALSE
)
```
