# Unconstrained class means and their covariance for an mcglm fit

From the bounded refit when the method had no root; otherwise from the
coefficients and their covariance by the delta method (the estimating
equations are linear in the class means, so this is the sandwich of
\\\tilde\mu\\). With `control_mc(variance = "bootstrap")` or
`"posterior"` the covariance is that of the replicates' unconstrained
class means, which stay finite when a replicate's class mean is beyond a
bound (the replicate covariance of the coefficients does not).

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
