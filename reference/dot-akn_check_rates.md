# Guard against near-singular AKN transforms with binary rates (K = 2)

The surrogate divides by \\1 - p\_{01}(x_i) - p\_{10}(x_i)\\. When its
smallest absolute value is below `control$sigma_min`, constant rates are
flagged per `control$on_ill`; rates that vary by row (supplied per
observation or estimated with `misclass_formula`) stop the fit unless
`on_ill = "none"`: a few rows near zero dominate the corrected score and
its variance.

## Usage

``` r
.akn_check_rates(
  p01,
  p10,
  control = control_mc(),
  source = c("supplied", "estimated")
)
```

## Arguments

- source:

  `"supplied"` or `"estimated"` rates, for the message.
