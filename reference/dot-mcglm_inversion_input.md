# Unconstrained class means and their covariance for an mcglm fit

From the bounded refit when the method had no root; otherwise from the
coefficients and their covariance by the delta method (the estimating
equations are linear in the class means, so this is the sandwich of
\\\tilde\mu\\).

## Usage

``` r
.mcglm_inversion_input(object, method)
```

## Arguments

- object:

  An `mcglm` fit.

- method:

  Method name.

## Value

List with `ok` and either `mu`, `V` or `reason`.
