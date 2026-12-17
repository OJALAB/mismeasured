# Weighted multinomial logit fit with nnet::multinom

Weighted multinomial logit fit with nnet::multinom

## Usage

``` r
.mc_multinom(codes, w, weights, K)
```

## Arguments

- codes:

  0-based class codes.

- w:

  Design matrix (including any intercept column).

- weights:

  Non-negative weights.

- K:

  Number of classes.

## Value

(K - 1) x q coefficient matrix.
