# Second-phase correction of the meat of an internal validation sample

Subtracts \\\sum_h (1 - n_h/N_h) n_h \bar v_h \bar v_h^\top\\ from the
unit-level meat when the design weights are \\N_h / n_h\\ (strata, or
one stratum for a simple random subsample); see `.mc_meat`. User design
weights describe unit-level inclusion probabilities, for which the
unit-level (Poisson-sampling) meat is kept. The uncorrected meat is
returned if the corrected one is not positive semi-definite.

## Usage

``` r
.mc_meat_phase2(B, G_v, vb)
```

## Arguments

- B:

  Unit-level meat.

- G_v:

  Rows of the validation units.

- vb:

  Bound validation sample.
