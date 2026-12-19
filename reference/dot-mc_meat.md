# Meat of a stacked sandwich over main and validation units

Meat of a stacked sandwich over main and validation units

## Usage

``` r
.mc_meat(G_m, G_v, vb, wt_m, n_m, phase2 = FALSE)
```

## Arguments

- G_m:

  Rows of main-study units (n x k) or `NULL`.

- G_v:

  Rows of validation units (n_V x k).

- vb:

  Bound validation sample.

- wt_m:

  Main-study frequency weights.

- n_m:

  Number of main-study rows.

- phase2:

  For an internal sample: whether `G_v` is everything in a unit's row
  that depends on its being validated (`G_m` is then what the unit
  contributes whether validated or not). If so, and the design weights
  follow from the design (\\N_h / n_h\\ within strata, \\N / n\\ for a
  simple random subsample), the second-phase variance is that of
  sampling a fixed number of units without replacement in each stratum;
  see Details.

## Details

Internal validation rows are added to their main-study unit (one unit,
one row) and the meat is the frequency-weighted sum of outer products.
This is the two-phase variance when units are validated independently
(Poisson sampling with the inclusion probabilities \\1 / d_i\\): the
first-phase variance plus \\\sum_V (1 - 1/d_i) v_i v_i^\top\\. When a
fixed number \\n_h\\ of the \\N_h\\ units of a stratum is validated, the
second-phase variance is \\\sum_h (1 - n_h/N_h)\sum\_{V_h} (v_i - \bar
v_h)(v_i - \bar v_h)^\top\\ instead, so with `phase2 = TRUE` the meat is
reduced by \\\sum_h (1 - n_h/N_h) n_h \bar v_h \bar v_h^\top\\. The two
agree when the validation rows have mean zero in every stratum (ratio
estimators under simple random subsampling); the unit-level meat
overstates the variance when the stratum means differ, as they do for an
audit stratified on the proxy. For an external sample the validation
part is added separately: stratum-centred with factor \\n_h/(n_h - 1)\\
when strata are given, the plain sum of outer products otherwise.
