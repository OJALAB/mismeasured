# Range of g(mu_l) - g(mu_0) over the Wald region of a pair of class means

For each \\\mu_0\\ the region's slice in \\\mu_l\\ is an interval (cut
to the range); \\g\\ is monotone, so the extremes of \\g(\mu_l)\\ are at
the ends of the slice and the interval for the coefficient comes from a
search over \\\mu_0\\.

## Usage

``` r
.mc_inversion_pair(m, V, g, rg, crit)
```

## Arguments

- m:

  Unconstrained means `c(mu_0, mu_l)`.

- V:

  Their 2 x 2 covariance.

- g:

  Link function.

- rg:

  Range of the mean.

- crit:

  Critical value of the chi-squared distribution on 1 df.

## Value

`c(lower, upper)`, possibly infinite, or `NA`s when the region misses
the range.
