# Smaller simex() fixes: grouped-binomial standard errors, input checks,
# negative jackknife variances, complex eigenvalues, refit().

Pi_m <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)

test_that("standard MC-SIMEX SEs for a cbind() response count the trials", {
  # With (almost) no misclassification the SIMEX fit is the glm fit, so its
  # SEs must be the glm SEs. The sandwich used to weight the squared
  # proportion residual by the trial count once instead of twice, giving
  # SEs too small by 1 / sqrt(trials) = 0.32 here.
  set.seed(4)
  n <- 1500
  m <- 10
  z <- rbinom(n, 1, 0.4)
  x <- rnorm(n)
  s <- rbinom(n, m, plogis(-0.5 + z + 0.5 * x))
  d <- data.frame(s = s, f = m - s, z = factor(z), x = x)
  Pi0 <- matrix(c(0.999, 0.001, 0.001, 0.999), 2, 2)
  fit <- simex(cbind(s, f) ~ mc(z, Pi0) + x, family = binomial(), data = d,
               method = "standard", B = 30)
  g <- glm(cbind(s, f) ~ z + x, family = binomial(), data = d)
  ratio <- sqrt(diag(vcov(fit))) / sqrt(diag(vcov(g)))[c(2, 1, 3)]
  expect_true(all(ratio > 0.9 & ratio < 1.1),
              info = paste(round(ratio, 3), collapse = ", "))

  # refit() uses the same weights
  r <- refit(fit, extrapolation = "quadratic")
  expect_equal(vcov(r), vcov(fit), tolerance = 1e-10)

  # 0/1 responses and frequency weights are unchanged by the fix
  y01 <- rbinom(n, 1, plogis(-0.5 + z + 0.5 * x))
  f01 <- simex(y ~ mc(z, Pi0) + x, family = binomial(),
               data = data.frame(y = y01, z = factor(z), x = x),
               method = "standard", B = 30)
  g01 <- glm(y01 ~ z + x, family = binomial())
  r01 <- sqrt(diag(vcov(f01))) / sqrt(diag(vcov(g01)))[c(2, 1, 3)]
  expect_true(all(r01 > 0.9 & r01 < 1.1))
})

test_that("grouped binomial: improved SEs count the trials as well", {
  set.seed(5)
  n <- 1500
  m <- 8
  z <- rbinom(n, 1, 0.4)
  s <- rbinom(n, m, plogis(-0.5 + z))
  d <- data.frame(s = s, f = m - s, z = factor(z))
  Pi0 <- matrix(c(0.999, 0.001, 0.001, 0.999), 2, 2)
  fit <- simex(cbind(s, f) ~ mc(z, Pi0), family = binomial(), data = d,
               method = "improved")
  g <- glm(cbind(s, f) ~ z, family = binomial(), data = d)
  ratio <- sqrt(diag(vcov(fit))) / sqrt(diag(vcov(g)))[c(2, 1)]
  expect_true(all(ratio > 0.9 & ratio < 1.1),
              info = paste(round(ratio, 3), collapse = ", "))
})

test_that("formulas with mc() covariates need an intercept", {
  set.seed(1)
  n <- 300
  z <- rbinom(n, 1, 0.4)
  d <- data.frame(y = 2 + z + rnorm(n), w = factor(z), x = rnorm(n))
  for (meth in c("standard", "improved"))
    for (f in list(y ~ 0 + mc(w, Pi_m) + x, y ~ mc(w, Pi_m) + x - 1))
      expect_error(simex(f, data = d, method = meth, B = 5),
                   "needs an intercept")
  # continuous error does not need one
  d$xe <- d$x + rnorm(n, sd = 0.2)
  expect_s3_class(simex(y ~ 0 + me(xe, 0.2), data = d, B = 5), "simex")
})

test_that("mc() on the response needs two levels and a binomial family", {
  set.seed(2)
  n <- 300
  d <- data.frame(yy = factor(sample(c("a", "b", "c"), n, TRUE)),
                  y2 = factor(rbinom(n, 1, 0.5)), x = rnorm(n))
  P3 <- matrix(c(.8, .1, .1, .1, .8, .1, .1, .1, .8), 3, 3)
  expect_error(simex(mc(yy, P3) ~ x, family = binomial(), data = d, B = 5),
               "two-level response")
  expect_error(suppressWarnings(
    simex(mc(y2, Pi_m) ~ x, family = poisson(), data = d, B = 5)),
    "two-level response")
  expect_s3_class(simex(mc(y2, Pi_m) ~ x, family = binomial(), data = d,
                        B = 5), "simex")
})

test_that("a negative jackknife variance is reported, not shown as SE 0", {
  Pi <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, 2)
  set.seed(8)
  n <- 40
  zz <- rbinom(n, 1, .5)
  d <- data.frame(y = rnorm(n) + zz, w = factor(zz))
  expect_warning(
    fit <- simex(y ~ mc(w, Pi), data = d, method = "standard", B = 3,
                 seed = 8),
    "jackknife variance estimate is negative"
  )
  skip_if(!any(diag(vcov(fit)) < 0), "no negative variance on this platform")
  neg <- diag(vcov(fit)) < 0
  se <- coef(summary(fit))[, "Std. Error"]
  expect_true(all(is.na(se[neg])))
  expect_true(all(is.na(confint(fit)[neg, ])))
  expect_true(all(is.finite(se[!neg])))
  expect_warning(refit(fit, extrapolation = "quadratic"),
                 "jackknife variance estimate is negative")
})

test_that("matrices with complex eigenvalues work in check.mc.matrix() and misclass()", {
  P <- matrix(c(0.8, 0.15, 0.05, 0.05, 0.8, 0.15, 0.15, 0.05, 0.8), 3, 3)
  expect_true(is.complex(eigen(P)$values))
  # it has a valid generator: every fractional power is a stochastic matrix
  expect_true(check.mc.matrix(list(P)))
  for (k in c(0.01, 0.25, 0.5)) {
    Pk <- mismeasured:::.mat_power_r(P, k)
    expect_true(all(Pk >= 0))
    expect_equal(colSums(Pk), rep(1, 3), tolerance = 1e-8)
  }
  # the answers for real-eigenvalue matrices are unchanged
  expect_identical(
    check.mc.matrix(list(
      matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2),
      matrix(c(0.4, 0.6, 0.6, 0.4), 2, 2),
      matrix(c(0.60, 0.30, 0.10, 0.40, 0.30, 0.30, 0.05, 0.05, 0.90), 3L),
      matrix(c(0.989, 0.01, 0.001, 0.17, 0.829, 0.001, 0.001, 0.18, 0.819), 3),
      matrix(c(0.85, 0.10, 0.05, 0.10, 0.80, 0.10, 0.05, 0.10, 0.85), 3))),
    c(TRUE, FALSE, FALSE, FALSE, TRUE))
  # a matrix with a negative eigenvalue has no real logarithm
  expect_false(check.mc.matrix(list(
    matrix(c(0.2, 0.4, 0.4, 0.4, 0.2, 0.4, 0.4, 0.4, 0.2), 3, 3))))

  set.seed(1)
  x <- data.frame(z = factor(rep(0:2, each = 4000)))
  dimnames(P) <- list(levels(x$z), levels(x$z))
  xm <- misclass(x, list(z = P), k = 0.5)
  tab <- prop.table(table(xm$z, x$z), 2)
  expect_equal(unclass(tab)[, ], mismeasured:::.mat_power_r(P, 0.5),
               tolerance = 0.03, ignore_attr = TRUE)
  expect_identical(misclass(x, list(z = P), k = 0)$z, x$z)
  # no valid power: an informative error
  P2 <- matrix(c(0.4, 0.6, 0.6, 0.4), 2, 2,
               dimnames = list(c("0", "1"), c("0", "1")))
  x2 <- data.frame(z = factor(rep(0:1, 50)))
  expect_error(misclass(x2, list(z = P2), k = 0.5), "imaginary|negative")
})

test_that("refit() keeps the uncertainty of an estimated matrix", {
  set.seed(9)
  n <- 800
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .85), rbinom(n, 1, .1))
  zv <- rbinom(150, 1, .4)
  zhv <- ifelse(zv == 1, rbinom(150, 1, .85), rbinom(150, 1, .1))
  est <- estimate_mc(validation_sample(zv, zhv))
  dd <- data.frame(y = 1 + z + rnorm(n), z = factor(zh))
  fit <- simex(y ~ mc(z, est), data = dd, method = "standard", B = 20,
               mc_draws = 10)
  expect_gt(vcov(fit)[1, 1], fit$vcov.conditional[1, 1])

  # same extrapolation: the Rubin covariance is reproduced, not replaced by
  # the conditional jackknife
  r <- refit(fit, extrapolation = "quadratic")
  expect_equal(coef(r), coef(fit))
  expect_equal(vcov(r), vcov(fit), tolerance = 1e-10)
  expect_equal(r$vcov.conditional, fit$vcov.conditional, tolerance = 1e-10)
  expect_match(r$vcov.assumption, "Rubin's rule")

  # another extrapolation: every draw is re-extrapolated
  rl <- refit(fit, extrapolation = "linear")
  expect_gt(vcov(rl)[1, 1], rl$vcov.conditional[1, 1])
  expect_false(isTRUE(all.equal(rl$mc.draws$coefficients,
                                fit$mc.draws$coefficients)))
  known <- simex(y ~ mc(z, est$Pi), data = dd, method = "standard", B = 20)
  expect_equal(rl$vcov.conditional,
               vcov(refit(known, extrapolation = "linear")),
               tolerance = 1e-10)

  # without a jackknife the stale covariance is dropped
  nj <- refit(fit, extrapolation = "linear", jackknife = FALSE)
  expect_null(vcov(nj))
  expect_error(confint(nj), "No variance estimates")
  expect_equal(ncol(coef(summary(nj))), 1L)
})
