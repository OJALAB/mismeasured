# Category labels shared by a validation sample and a main study

Determines the model's category labels and converts the main-study
proxies to 0-based codes.

## Usage

``` r
.mc_category_levels(val, z_hat = NULL, K = NULL, levels = NULL)
```

## Arguments

- val:

  An `"mc_validation"` object.

- z_hat:

  Main-study proxies (factor, character, integer codes) or `NULL`.

- K:

  Optional number of categories.

- levels:

  Optional category labels (fix order and K).

## Value

List with `levels` and `z_hat` (0-based codes or `NULL`).
