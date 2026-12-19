# Expand whole-number frequency weights for the simulation step

A row with frequency weight `w` stands for `w` units. In the simulation
step each of them gets its own simulated error (or resampled category),
which a single weighted row cannot represent: it shares one draw among
its copies, and the between-replicate variance that the jackknife
subtracts is then too large by about \\\sum w^2 / \sum w\\. Whole-number
weights are therefore expanded into rows before fitting, which gives
exactly the fit of the expanded data (same seed, rows in the order
`rep(seq_len(n), weights)`). Fractional weights, and weights whose sum
exceeds `getOption("mismeasured.simex_max_rows", 1e6)`, are left to the
weighted algorithm.

## Usage

``` r
.simex_expand(parsed, data, weights)
```

## Arguments

- parsed:

  parsed formula (a per-row
  [`me()`](https://ojalab.github.io/mismeasured/reference/me.md) sd is
  expanded too).

- data, weights:

  data and frequency weights (or `NULL`).

## Value

A list with `parsed`, `data`, `weights` (`NULL` after expansion) and
`expanded`: `NULL` or the row `index` of the expanded data and the
position of the `first` copy of every data row.
