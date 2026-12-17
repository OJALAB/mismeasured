# Stacked covariance of "bca" / "bcm" with estimated probabilities

Both are written as estimating equations in \\(\psi_n, \psi, \eta)\\,
with \\\psi_n\\ the naive estimate (naive score rows \\S_i(\psi_n)\\),
so that the sampling variability of every average they use (information,
drift, score) enters the sandwich:

- BCA: \\\dot\mu_i \hat\xi_i\hat\xi_i^\top(\psi - \psi_n) +
  m_i(\psi_n)\\ (iterated: \\m_i(\psi)\\);

- BCM: \\(\dot\mu_i \hat\xi_i\hat\xi_i^\top + M_i)(\psi - \psi_n) -
  \\S_i(\psi_n) - m_i(\psi_n)\\\\, with \\M_i = \partial m_i /
  \partial\psi^\top\\ at \\\psi_n\\ (iterated: the corrected score
  \\S_i(\psi) - m_i(\psi)\\);

each summing to zero at the fitted values. They are stacked with the
estimating functions of the estimate object.

## Usage

``` r
.mcglm_bc_validated_vcov(
  type,
  psi_naive,
  psi,
  y,
  xi_hat,
  z_hat,
  x,
  K,
  family,
  est,
  wt = NULL,
  iterate = FALSE
)
```

## Arguments

- type:

  `"bca"` or `"bcm"`.
