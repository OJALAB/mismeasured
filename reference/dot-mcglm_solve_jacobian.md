# Newton step of BCM, refused when the Jacobian is numerically singular

[`solve()`](https://rdrr.io/r/base/solve.html) stops only for an exactly
singular matrix; a Jacobian \\\hat I + \hat M\\ that is singular up to
rounding returns a step of the order of 1e14, which would be reported as
the estimate. The reciprocal condition number is taken after scaling by
the diagonal of the information, so that the scale of the covariates
does not matter.

## Usage

``` r
.mcglm_solve_jacobian(J, Phi, I_hat)
```

## Arguments

- J:

  The Jacobian \\\hat I + \hat M\\.

- Phi:

  The drift-corrected mean score.

- I_hat:

  The naive information (for the scaling).

## Value

The step \\J^{-1}\Phi\\; an error when `J` is singular.
