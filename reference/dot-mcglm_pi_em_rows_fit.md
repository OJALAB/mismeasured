# Rows D h_i of a fitted method whose prevalence came from the proxies

For `estfun()`: `NULL` unless the fit estimated the prevalence from the
proxies with a known \\\Pi\\ (inside the simplex) and the method uses
it.

## Usage

``` r
.mcglm_pi_em_rows_fit(x, method, theta)
```

## Arguments

- x:

  An `mcglm` object.

- theta:

  The method's coefficients (with \\\log\sigma\\ for the induced
  likelihood of the gaussian family).
