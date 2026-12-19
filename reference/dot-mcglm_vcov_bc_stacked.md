# Stacked sandwich variance for BCA/BCM with known probabilities

Both corrections are functions of the naive estimate \\\hat\psi\\, so
they are written as estimating equations in \\(\psi_n, \psi)\\ and
stacked with the naive score \\S_i(\psi_n)\\:

- BCA: \\\dot\mu_i\hat\xi_i\hat\xi_i^\top(\psi - \psi_n) + m_i(\psi_n)\\
  (iterated: \\m_i(\psi)\\);

- BCM: \\(\dot\mu_i\hat\xi_i\hat\xi_i^\top + M_i)(\psi - \psi_n) -
  \\S_i(\psi_n) - m_i(\psi_n)\\\\ with \\M_i = \partial m_i /
  \partial\psi^\top\\ at \\\psi_n\\.

The M-estimation sandwich of the stacked system carries every
first-order term at fixed misclassification probabilities: the sampling
variability of the naive score, of the estimated drift and of the
estimated information, and the dependence of the information (and of
\\M\\) on \\\hat\psi\\, which is absent only for the identity link.
Frequency weights multiply the rows.

## Usage

``` r
.mcglm_vcov_bc_stacked(
  type,
  psi_naive,
  psi_bc,
  y,
  xi_hat,
  fam,
  drift_rows,
  M_avg,
  wt = NULL,
  iterate = FALSE
)
```

## Arguments

- type:

  `"bca"` or `"bcm"` (one-step BCM or BCA; iterated BCA with
  `iterate = TRUE`).

- psi_naive, psi_bc:

  Naive and bias-corrected estimates.

- drift_rows:

  `function(b)`: the n x p rows \\m_i(b)\\.

- M_avg:

  `function(b)`: the p x p weighted average of \\\partial m_i /
  \partial\psi^\top\\ at `b`, or `NULL` to take its product with
  \\\psi - \psi_n\\ as a central difference of the average drift
  (`jacobian = "numerical"`).

## Value

The p x p covariance of `psi_bc`.
