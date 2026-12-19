# Bind a validation sample to the main study

Maps the audit's labels to the model's category codes, checks them
against the main-study proxies, resolves internal proxies, and computes
the design weights, frame sizes and strata used by the estimating
functions.

## Usage

``` r
.mc_bind_validation(
  val,
  z_hat,
  K,
  wt = NULL,
  levels = as.character(seq_len(K) - 1L)
)
```

## Arguments

- val:

  An `"mc_validation"` object.

- z_hat:

  Main-study proxies as 0-based codes (required for internal validation
  and for main-study-based quantities; may be `NULL` otherwise).

- K:

  Number of categories.

- wt:

  Main-study frequency weights (`NULL` for unit weights).

- levels:

  Category labels of the model (code k has label `levels[k + 1]`);
  defaults to `"0", ..., "K-1"`.

## Value

List with `type`, `z`, `proxy` (0-based codes), `index`, `n`, `d`
(design weights), `w_v` (frequency weights of validation rows), `strata`
(factor or `NULL`), `N`, `N_h` (frame size per validation unit's
stratum), `estimator`, `user_weights`, `sampling` and `levels`.
