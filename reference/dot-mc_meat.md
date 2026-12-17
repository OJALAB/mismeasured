# Meat of a stacked sandwich over main and validation units

Meat of a stacked sandwich over main and validation units

## Usage

``` r
.mc_meat(G_m, G_v, vb, wt_m, n_m)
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

## Details

Internal validation rows are added to their main-study unit (one unit,
one row) and the meat is the frequency-weighted sum of outer products.
For an external sample the validation part is added separately:
stratum-centred with factor \\n_h/(n_h - 1)\\ when strata are given, the
plain sum of outer products otherwise.
