# glm.fit() with a start that does not depend on the scale of the weights

The binomial initialiser of [`glm()`](https://rdrr.io/r/stats/glm.html)
reads prior weights as trial counts,
`mustart = (w * y + 0.5) / (w + 1)`, so 0/1 responses with frequency
weights in the hundreds or thousands start IRLS at probabilities next to
0 and 1, from where it can diverge to coefficients near 1e15. Weights
rescaled to mean 1 have the same estimating equations and the usual
start; their solution then starts the fit with the original weights,
which keeps the standard errors
[`glm()`](https://rdrr.io/r/stats/glm.html) gives for frequency weights.
Other families, and fits given starting values, go to
[`glm.fit()`](https://rdrr.io/r/stats/glm.html) unchanged. Use as
`glm(..., method = .glm_fit_wt)`.

## Usage

``` r
.glm_fit_wt(
  x,
  y,
  weights = NULL,
  start = NULL,
  etastart = NULL,
  mustart = NULL,
  offset = NULL,
  family = stats::gaussian(),
  ...
)
```

## Arguments

- x, y, weights, start, etastart, mustart, offset, family, ...:

  As in [`glm.fit`](https://rdrr.io/r/stats/glm.html).

## Value

The [`glm.fit()`](https://rdrr.io/r/stats/glm.html) result.
