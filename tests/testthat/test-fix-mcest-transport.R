# Transport score test of il with control_mc(il_feedback = 0): evaluated at
# the fit under the null hypothesis, with notes on what it can detect.

.ft_fit <- function(K, family, seed, n = 1500L, na = 400L, shift = 0) {
  Pi <- if (K == 2L) matrix(c(0.9, 0.1, 0.15, 0.85), 2L) else
    matrix(c(0.8, 0.15, 0.05, 0.1, 0.75, 0.15, 0.05, 0.2, 0.75), 3L)
  Pm <- Pi
  if (shift > 0) {
    Pm[K, K] <- Pi[K, K] - shift
    Pm[1L, K] <- Pi[1L, K] + shift
  }
  pr <- if (K == 2L) c(0.6, 0.4) else c(0.5, 0.3, 0.2)
  bet <- if (K == 2L) c(0, 2) else c(0, 1.5, 3)
  set.seed(seed)
  z <- sample(0:(K - 1L), n, TRUE, pr)
  zh <- vapply(z, function(k) sample(0:(K - 1L), 1L, prob = Pm[, k + 1L]), 0L)
  x1 <- rnorm(n)
  y <- if (family == "gaussian") bet[z + 1L] + 0.5 * x1 + rnorm(n, sd = 0.5) else
    rbinom(n, 1L, plogis(-0.5 + bet[z + 1L] / 1.5 + 0.5 * x1))
  za <- sample(0:(K - 1L), na, TRUE, pr)
  zha <- vapply(za, function(k) sample(0:(K - 1L), 1L, prob = Pi[, k + 1L]), 0L)
  mcglm(y ~ mc(z_hat) + x1, data = data.frame(y, z_hat = factor(zh), x1),
        family = if (family == "gaussian") gaussian() else binomial(),
        method = "il", validation = validation_sample(factor(za), factor(zha)),
        mc_control = control_mc(il_feedback = 0, on_ill = "none"))
}

test_that("the transport test is evaluated at the null fit", {
  fit <- .ft_fit(2L, "gaussian", 1001L)
  tt <- fit$transport_test
  expect_s3_class(tt, "mc_transport")
  expect_identical(tt$evaluated, "null")
  expect_equal(tt$df, 2)
  expect_true(tt$p_value > 0.01)
  expect_length(tt$notes, 0L)
  expect_output(print(tt), "Score test of the audit")
  # a shifted Pi in the main study is detected
  expect_lt(.ft_fit(2L, "gaussian", 1002L, shift = 0.15)$transport_test$p_value,
            0.01)
})

test_that("a 0/1 outcome gets a warning and a note instead of a silent p-value", {
  expect_warning(fit <- .ft_fit(2L, "binomial", 1003L),
                 "conservative and has little power")
  tt <- fit$transport_test
  expect_match(tt$notes[1L], "0/1 outcome")
  expect_output(print(tt), "Note: 0/1 outcome")
})

test_that("rare audited error types are flagged", {
  fit <- .ft_fit(3L, "gaussian", 1004L)
  tt <- fit$transport_test
  expect_identical(tt$evaluated, "null")
  expect_true(any(grepl("rarest error type", tt$notes)))
})

test_that("the transport test holds its level better with a small audit", {
  skip_on_cran()
  skip_if(Sys.getenv("MISMEASURED_SLOW_TESTS") == "", "slow Monte Carlo")
  p <- vapply(seq_len(200L), function(r) {
    tt <- suppressWarnings(.ft_fit(3L, "gaussian", 2000L + r))$transport_test
    if (is.null(tt)) NA_real_ else tt$p_value
  }, 0)
  expect_lt(mean(p < 0.05, na.rm = TRUE), 0.11)  # 0.13 at the restricted fit
})
