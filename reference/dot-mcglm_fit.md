# Core mcglm fitting (internal, called by mcglm after dispatch)

Core mcglm fitting (internal, called by mcglm after dispatch)

## Usage

``` r
.mcglm_fit(
  y,
  z_hat,
  x,
  family = "poisson",
  method = c("naive", "bca", "bcm", "sub"),
  p01 = NULL,
  p10 = NULL,
  pi_z = NULL,
  Pi = NULL,
  K = NULL,
  c1 = NULL,
  c2 = NULL,
  iterate = FALSE,
  jacobian = c("analytical", "numerical"),
  fix_omega = NULL,
  vcov_corrected = TRUE,
  weights = NULL,
  J = NULL,
  homoskedastic = TRUE,
  optim_control = list(),
  z_levels = NULL,
  x_names = NULL,
  validation = NULL,
  mc_control = control_mc(),
  check_labels = list(z = "z_hat", covariates = NULL),
  pi_em = FALSE
)
```
