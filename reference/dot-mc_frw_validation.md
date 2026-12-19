# External audit with fractional random weights

Its design weights times Exp(1) draws scaled to mean 1 within each
stratum (\\n_h\\ times a Dirichlet(1, ..., 1) draw); the draws are not
scaled for an audit drawn by Poisson sampling
(`validation_sample(sampling = "poisson")`), whose size is random.

## Usage

``` r
.mc_frw_validation(val, vb)
```

## Arguments

- val:

  The validation sample
  ([`validation_sample()`](https://ojalab.github.io/mismeasured/reference/validation_sample.md)).

- vb:

  Its bound form (with the design weights `d`).
