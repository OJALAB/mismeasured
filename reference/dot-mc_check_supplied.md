# Check supplied probabilities against a validation-sample estimate

Plug-in methods accept probabilities together with a validation sample
only when they equal the sample's estimates (the variance assumes so).

## Usage

``` r
.mc_check_supplied(
  est,
  K,
  Pi = NULL,
  pi_z = NULL,
  p01 = NULL,
  p10 = NULL,
  c1 = NULL,
  c2 = NULL
)
```
