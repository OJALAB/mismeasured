# Scale of the simulation variance under frequency weights

The simulated refits draw one error (or one resampled category) per row.
A row with frequency weight \\w\\ stands for \\w\\ units, each of which
would get its own draw, so the between-replicate covariance of the
weighted refits, of order \\\sum w_i^2 v_i\\, is larger than that of the
expanded data, \\\sum w_i v_i\\. Whole-number weights are expanded
before fitting (`.simex_expand`) and need no correction; for weights
that are left to the weighted algorithm the covariance is multiplied by
\\\sum w / \sum w^2\\, which is the ratio of the two when the weights
are unrelated to the per-row simulation variances \\v_i\\.

## Usage

``` r
.simex_sim_scale(freq)
```

## Arguments

- freq:

  frequency weights or `NULL`.
