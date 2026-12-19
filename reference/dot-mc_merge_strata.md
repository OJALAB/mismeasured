# Strata of a proxy-stratified audit after merging categories

The audit was drawn within the unmerged proxy categories. When the
mapping merges some of them, the merged sample keeps them as user strata
with their frame sizes, so the design weights \\N_h / n_h\\ stay those
of the audit; otherwise only the stratum names are recoded.

## Usage

``` r
.mc_merge_strata(out, x, recode, z_hat = NULL, main_weights = NULL)
```

## Arguments

- out:

  The recoded validation sample.

- x:

  The validation sample before recoding.

- recode:

  Function applying the mapping to labels.

- z_hat, main_weights:

  Unmerged main-study proxies and frequency weights (internal audits).
