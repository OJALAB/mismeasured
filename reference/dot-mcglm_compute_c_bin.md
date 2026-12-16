# Compute c1 and c2 from regressed parameters eta and covariates w

Evaluates rho(x; eta_rho) = expit(w' eta_rho), p01(x; eta_01) = expit(w'
eta_01), and p10(x; eta_10) = expit(w' eta_10), and computes c1(x) =
p01(x) \* (1 - rho(x)) and c2(x) = c1(x) - p10(x) \* rho(x).

## Usage

``` r
.mcglm_compute_c_bin(eta, w)
```

## Arguments

- eta:

  Named list with elements 'rho', 'p01', 'p10' or numeric vector of
  length 3 \* ncol(w).

- w:

  Covariate matrix (n x q).

## Value

List with components c1, c2, rho, p01, p10, eta.
