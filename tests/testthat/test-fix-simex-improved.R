# Improved MC-SIMEX: lambda convention and default, exactness with
# correlated covariates, the prevalence under label shift, and the
# covariance (estimated prevalence; lambda grid with B > 1).

Pi_sy <- matrix(c(0.9, 0.1, 0.3, 0.7), 2, 2)   # Sevilimedu & Yu, Table 1

test_that("lambda counts added misclassification: paper lambda = 1 + lambda", {
  # Table 1 of Sevilimedu & Yu (2026), pi_x = 0.3: c = 1.600, 2.035, 2.595
  # at their lambda = 1, 1.5, 2.
  expect_equal(mismeasured:::.compute_c_lambda(Pi_sy, 0.3, c(0, 0.5, 1)),
               c(1.600, 2.035, 2.595), tolerance = 5e-4)
})

test_that("c(lambda) never decreases, so 'optimal' is lambda = 0", {
  grid <- seq(0, 3, by = 0.05)
  for (P in list(Pi_sy, matrix(c(0.8, 0.2, 0.2, 0.8), 2, 2),
                 matrix(c(0.95, 0.05, 0.4, 0.6), 2, 2),
                 matrix(c(1, 0, 0.3, 0.7), 2, 2))) {
    for (px in c(0.05, 0.3, 0.5, 0.7, 0.95)) {
      cl <- mismeasured:::.compute_c_lambda(P, px, grid)
      expect_true(all(diff(cl) > -1e-10))
      expect_identical(mismeasured:::.find_optimal_lambda(P, px), 0)
    }
  }
})

test_that("the improved default is lambda = 0, B = 1: no simulation, seed-free", {
  set.seed(4)
  n <- 2000
  z <- rbinom(n, 1, 0.3)
  w <- ifelse(z == 1, rbinom(n, 1, 0.7), rbinom(n, 1, 0.1))
  df <- data.frame(y = z + rnorm(n), w = factor(w))

  fit <- simex(y ~ mc(w, Pi_sy), data = df)
  expect_identical(fit$method, "improved")
  expect_identical(fit$lambda, c(0, 0))
  expect_identical(fit$B, 1L)
  expect_identical(coef(simex(y ~ mc(w, Pi_sy), data = df, seed = 7)),
                   coef(fit))
  expect_identical(vcov(simex(y ~ mc(w, Pi_sy), data = df, seed = 7)),
                   vcov(fit))
  opt <- simex(y ~ mc(w, Pi_sy), data = df, lambda = "optimal")
  expect_identical(opt$lambda, c(0, 0))
  expect_identical(coef(opt), coef(fit))

  # without other covariates the correction is exactly c(lambda) * naive
  # (Sevilimedu & Yu, eq. 3), with pi_x from the proxies
  expect_equal(unname(coef(fit)[1]),
               unname(fit$c.lambda * fit$naive.coefficients[1]),
               tolerance = 1e-10)
  p_w <- mean(w)
  expect_equal(unname(fit$pi.x), (p_w - 0.1) / 0.6, tolerance = 1e-8)
  expect_equal(unname(fit$c.lambda),
               mismeasured:::.compute_c_lambda(Pi_sy, (p_w - 0.1) / 0.6, 0),
               tolerance = 1e-8)
  # lambda = 1 (the former default) has a larger factor and a larger SE
  f1 <- simex(y ~ mc(w, Pi_sy), data = df, lambda = 1)
  expect_gt(f1$c.lambda, 1.5 * fit$c.lambda)
  expect_gt(sqrt(vcov(f1)[1, 1]), 1.3 * sqrt(vcov(fit)[1, 1]))
  expect_output(print(summary(fit)), "Lambda (added misclassification): 0",
                fixed = TRUE)
})

test_that("K-level: without covariates the correction equals the K-level matrix", {
  set.seed(42)
  n <- 3000
  P3 <- matrix(c(.8, .15, .05, .1, .7, .2, .05, .25, .7), 3, 3)
  z <- sample(0:2, n, TRUE, c(.5, .3, .2))
  w <- vapply(z, function(k) sample(0:2, 1, prob = P3[, k + 1]), integer(1))
  df <- data.frame(y = 1 + c(0, 1, -2)[z + 1] + rnorm(n), w = factor(w))
  fit <- simex(y ~ mc(w, P3), data = df)
  C <- fit$correction.matrix$lambda_0
  expect_equal(unname(coef(fit)[1:2]),
               as.numeric(C %*% fit$naive.coefficients[1:2]),
               tolerance = 1e-8)
  expect_equal(unname(fit$transform$lambda_0[1:2, 1:2]), unname(C),
               tolerance = 1e-8)
})

test_that("improved MC-SIMEX is exact for a linear model when z depends on x", {
  set.seed(5)
  n <- 40000
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(-0.5 + 1.2 * x))
  w <- ifelse(z == 1, rbinom(n, 1, 0.7), rbinom(n, 1, 0.1))
  df <- data.frame(y = 1 + z + 0.5 * x + rnorm(n), w = factor(w), x = x)

  fit <- simex(y ~ mc(w, Pi_sy) + x, data = df)
  truth <- c(1, 1, 0.5)                 # dummy, intercept, x
  se <- sqrt(diag(vcov(fit)))
  expect_lt(max(abs(coef(fit) - truth) / se), 3.5)
  expect_lt(max(abs(coef(fit) - truth)), 0.08)
  # the factor c(lambda) alone (what versions <= 0.7.1 applied) is far off:
  # about (0.82, 1.07, 0.70)
  old <- c(fit$c.lambda * fit$naive.coefficients[1],
           fit$naive.coefficients[3])
  expect_gt(abs(old[1] - 1), 0.12)
  expect_gt(abs(old[2] - 0.5), 0.12)

  # K = 3, also through added misclassification (lambda > 0)
  P3 <- matrix(c(.8, .15, .05, .1, .7, .2, .05, .25, .7), 3, 3)
  z3 <- ifelse(x + rnorm(n) > 0.8, 2L, ifelse(x + rnorm(n) > 0, 1L, 0L))
  w3 <- integer(n)
  for (k in 0:2) {
    idx <- which(z3 == k)
    w3[idx] <- sample(0:2, length(idx), TRUE, prob = P3[, k + 1])
  }
  df3 <- data.frame(y = 1 + c(0, 1, -2)[z3 + 1] + 0.5 * x + rnorm(n),
                    w = factor(w3), x = x)
  truth3 <- c(1, -2, 1, 0.5)
  for (lam in c(0, 0.5)) {
    f3 <- simex(y ~ mc(w, P3) + x, data = df3, lambda = lam)
    expect_lt(max(abs(coef(f3) - truth3) / sqrt(diag(vcov(f3)))), 3.5)
    expect_lt(max(abs(coef(f3) - truth3)), 0.25)
  }
})

test_that("mc(z, estimate): the prevalence comes from the main study under label shift", {
  set.seed(11)
  n <- 20000
  z <- rbinom(n, 1, 0.3)                       # main study: 30%
  w <- ifelse(z == 1, rbinom(n, 1, 0.7), rbinom(n, 1, 0.1))
  df <- data.frame(y = 1 + z + rnorm(n), z = factor(w))
  nv <- 4000
  zv <- rbinom(nv, 1, 0.7)                     # audit: 70%
  est <- estimate_mc(validation_sample(
    zv, ifelse(zv == 1, rbinom(nv, 1, 0.7), rbinom(nv, 1, 0.1))))
  expect_gt(est$pi[[2]], 0.65)

  fit <- simex(y ~ mc(z, est), data = df, mc_variance = "conditional")
  expect_lt(abs(fit$pi.x - 0.3), 0.06)
  # truth (1, 1); with the audit's prevalence the old code gave about
  # (1.25, 0.48)
  expect_lt(max(abs(coef(fit) - c(1, 1))), 0.1)
  # draws use each drawn matrix with the main-study proxies
  fd <- simex(y ~ mc(z, est), data = df, mc_draws = 10)
  expect_identical(coef(fd), coef(fit))
  expect_gt(vcov(fd)[1, 1], fd$vcov.conditional[1, 1])
})

test_that("improved SEs include the estimated prevalence (calibration)", {
  skip_on_cran()
  # pi_x = 0.7, beta = 3: treating the estimated prevalence as fixed gave
  # SE/SD 0.64-0.79 in this setting.
  set.seed(2026)
  res <- vapply(1:300, function(r) {
    n <- 1000
    x <- rbinom(n, 1, 0.7)
    zc <- rnorm(n)
    w <- ifelse(x == 1, rbinom(n, 1, 0.7), rbinom(n, 1, 0.1))
    f <- simex(y ~ mc(w, Pi_sy) + zc,
               data = data.frame(y = 3 * x + log(2) * zc + rnorm(n),
                                 w = factor(w), zc = zc))
    c(coef(f), sqrt(diag(vcov(f))))
  }, numeric(6))
  ratio <- rowMeans(res[4:6, ]) / apply(res[1:3, ], 1, sd)
  expect_true(all(ratio > 0.85 & ratio < 1.17),
              info = paste(round(ratio, 3), collapse = ", "))
  cover <- rowMeans(abs(res[1:3, ] - c(3, 0, log(2))) <= 1.96 * res[4:6, ])
  expect_true(all(cover > 0.9), info = paste(round(cover, 3), collapse = ", "))
})

test_that("improved SEs are calibrated with a lambda grid, B > 1 and a logit link", {
  skip_on_cran()
  # The earlier formula subtracted the between-replicate covariance, which
  # for a non-identity link also holds the systematic spread across
  # lambda, and reported too small or clipped variances.
  set.seed(2027)
  res <- vapply(1:150, function(r) {
    n <- 1500
    z <- rbinom(n, 1, 0.4)
    x <- rnorm(n)
    w <- ifelse(z == 1, rbinom(n, 1, 0.7), rbinom(n, 1, 0.1))
    f <- simex(y ~ mc(w, Pi_sy) + x, family = binomial(), method = "improved",
               data = data.frame(y = rbinom(n, 1, plogis(-1 + z + 0.5 * x)),
                                 w = factor(w), x = x),
               lambda = c(0.5, 1.5), B = 4, seed = r)
    c(coef(f), sqrt(diag(vcov(f))))
  }, numeric(6))
  ratio <- rowMeans(res[4:6, ]) / apply(res[1:3, ], 1, sd)
  expect_true(all(ratio > 0.8 & ratio < 1.25),
              info = paste(round(ratio, 3), collapse = ", "))
})

test_that("frequency weights: improved estimates and SEs equal the expanded data", {
  set.seed(3)
  m <- 400
  z <- rbinom(m, 1, .4)
  x <- rnorm(m) + 0.5 * z
  zh <- ifelse(z == 1, rbinom(m, 1, .85), rbinom(m, 1, .1))
  fw <- sample(1:3, m, TRUE)
  P1 <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
  d0 <- data.frame(y = 1 + z + 0.5 * x + rnorm(m), z = factor(zh), x = x)
  fa <- simex(y ~ mc(z, P1) + x, data = d0, weights = fw)
  fb <- simex(y ~ mc(z, P1) + x, data = d0[rep(seq_len(m), fw), ])
  expect_equal(coef(fa), coef(fb), tolerance = 1e-8)
  expect_equal(vcov(fa), vcov(fb), tolerance = 1e-8)
})
