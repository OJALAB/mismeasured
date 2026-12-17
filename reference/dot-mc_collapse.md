# Collapse a misclassification matrix over a partition of the categories

Collapse a misclassification matrix over a partition of the categories

## Usage

``` r
.mc_collapse(Pi, pi, clusters)
```

## Arguments

- Pi:

  K x K column-stochastic matrix.

- pi:

  Prevalence (length K).

- clusters:

  List of integer index vectors partitioning `1:K`.

## Value

List with the collapsed `Pi` and `pi`.
