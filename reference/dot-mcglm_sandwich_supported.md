# Methods of a fit that have estimating functions

`"naive"`, `"bca"`, `"bcm"`, `"cs"` and `"sub"` always (`"sub"` stops
later with a validation sample); `"cs_akn"`, `"ec"`, `"il"` and
fixed-weight `"onestep"` when the misclassification probabilities are
known, so that the method is an M-estimator in the regression parameters
(and the gaussian scale).

## Usage

``` r
.mcglm_sandwich_supported(x)
```

## Value

Named character vector: the supported methods, and as attribute `"why"`
the reason for each unsupported one.
