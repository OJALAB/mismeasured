# Complete the main-study designs of an estimate

An estimate built from an external audit without the main-study data has
no main-study model matrices; they are built here from `data` (or, for
an intercept-only design, from the number of rows). Called for estimates
with a misclassification or prevalence model.

## Usage

``` r
.mc_complete_designs(est, data, n)
```
