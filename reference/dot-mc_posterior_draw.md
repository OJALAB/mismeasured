# One draw of (Pi, pi) from the posterior of an external audit

Simple random audit: each column of \\\Pi\\ from its Dirichlet
posterior. Audit with unequal design weights or strata: the same draw
written as normalised Gamma draws, with each unit's Exp(1) draw
multiplied by its (normalised) design weight and scaled to mean 1 within
each stratum, plus the prior's Gamma draws (a weighted Bayesian
bootstrap), so that the spread of the draws follows the design. The
prevalence of such an audit is drawn as the ratio of the same weighted
totals (the Hajek estimator) or, for `estimator = "ht"` without strata,
as the weighted totals over the frame size \\N\\, with the Exp(1) draws
scaled to mean 1 for a sample of fixed size and left unscaled for
`validation_sample(sampling = "poisson")`; the draws are then centred on
the Horvitz–Thompson estimate and have its variance. With
`prevalence = "em"` or `"inverse"` the prevalence comes from \\\Pi\\ and
the main-study proxy shares, which are drawn from their Dirichlet
posterior (counts, or frequency-weight totals, plus 1/2).

## Usage

``` r
.mc_posterior_draw(est, out)
```
