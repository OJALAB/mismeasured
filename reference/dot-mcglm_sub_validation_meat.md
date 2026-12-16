# Validation-sample meat adjustment for subtraction-correction variance

Adjusts the sandwich meat matrix S on the sqrt(n) scale for either
regressed logistic nuisance parameters eta (K = 2) or constant empirical
cell proportions B (K \>= 2), under external or internal validation.

## Usage

``` r
.mcglm_sub_validation_meat(
  S,
  phi_mat,
  psi,
  xi_hat,
  z_hat,
  x,
  K,
  fam,
  validation,
  pi_star = NULL,
  P_post = NULL,
  q_marg = NULL
)
```
