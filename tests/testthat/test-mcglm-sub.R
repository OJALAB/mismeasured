# Subtraction-correction estimator (method = "sub") with known
# misclassification probabilities.

.sub_data <- function(n, K = 2L, family = "poisson", seed = 101L) {
  set.seed(seed)
  if (K == 2L) {
    Pi <- matrix(c(0.88, 0.12, 0.15, 0.85), 2L)
    prev <- c(0.6, 0.4)
    gamma <- c(0, 0.8)
  } else {
    Pi <- matrix(c(0.85, 0.10, 0.05,
                   0.10, 0.80, 0.10,
                   0.05, 0.10, 0.85), 3L)
    prev <- c(0.5, 0.3, 0.2)
    gamma <- c(0, 0.7, -0.6)
  }
  z <- sample.int(K, n, TRUE, prev) - 1L
  z_hat <- vapply(z, function(k) sample.int(K, 1L, prob = Pi[, k + 1L]) - 1L,
                  0L)
  x1 <- rnorm(n)
  eta <- gamma[z + 1L] - 0.3 + 0.5 * x1
  y <- switch(family,
              poisson  = rpois(n, exp(eta)),
              binomial = rbinom(n, 1L, plogis(eta)),
              gaussian = rnorm(n, eta, 0.7))
  list(y = y, z = z, z_hat = z_hat, x = cbind(1, x1), x1 = x1, Pi = Pi,
       prev = prev, psi = c(gamma[-1L], -0.3, 0.5),
       pi_z = if (K == 2L) prev[2L] else prev)
}

test_that("gaussian sub equals its closed-form instrumental-variable solution", {
  for (K in 2:3) {
    d <- .sub_data(800L, K = K, family = "gaussian")
    fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "gaussian",
                 method = "sub", Pi = d$Pi, pi_z = d$pi_z)
    joint <- sweep(d$Pi, 2, d$prev, "*")
    W <- joint / rowSums(joint)
    xi_hat <- fit$xi_hat
    D <- cbind(W[d$z_hat + 1L, -1L, drop = FALSE], d$x)
    closed <- solve(crossprod(xi_hat, D), crossprod(xi_hat, d$y))
    expect_equal(unname(coef(fit, method = "sub")), as.numeric(closed),
                 tolerance = 1e-8)
    expect_true(fit$convergence$sub$converged)
  }
})

test_that("sub recovers the true parameters where naive is biased", {
  skip_on_cran()
  for (fam in c("poisson", "binomial")) {
    d <- .sub_data(30000L, family = fam, seed = 7L)
    fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = fam,
                 method = c("naive", "sub"), Pi = d$Pi, pi_z = d$pi_z)
    expect_lt(max(abs(coef(fit, method = "sub") - d$psi)), 0.08)
    expect_gt(abs(coef(fit, method = "naive")[1] - d$psi[1]), 0.15)
  }
  d <- .sub_data(30000L, K = 3L, family = "poisson", seed = 8L)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
               method = "sub", Pi = d$Pi, pi_z = d$pi_z)
  expect_lt(max(abs(coef(fit, method = "sub") - d$psi)), 0.08)
})

test_that("sub is no less efficient than cs (Rao-Blackwell ordering)", {
  skip_on_cran()
  set.seed(11)
  n <- 40000L
  Pi <- matrix(c(0.80, 0.20, 0.25, 0.75), 2L)
  z <- rbinom(n, 1L, 0.4)
  z_hat <- ifelse(z == 1L, rbinom(n, 1L, 0.75), rbinom(n, 1L, 0.20))
  x1 <- rnorm(n)
  y <- rpois(n, exp(-0.3 + 1.5 * z + 0.5 * x1))
  fit <- mcglm(y, z_hat = z_hat, x = cbind(1, x1), family = "poisson",
               method = c("cs", "sub"), Pi = Pi, pi_z = 0.4)
  ratio <- diag(vcov(fit, method = "sub")) / diag(vcov(fit, method = "cs"))
  # Population ordering is exact; sample sandwiches scatter around it.
  expect_true(all(ratio < 1.01))
  # The noise term b = -delta(x)(z_hat - pbar)v(x) scales with x, so the
  # gain is clearest on the slope.
  expect_lt(ratio[3], 0.95)
})

test_that("sub sandwich matches a numerical-Jacobian reference", {
  d <- .sub_data(600L, K = 3L, family = "binomial", seed = 21L)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "binomial",
               method = "sub", Pi = d$Pi, pi_z = d$pi_z)
  psi <- unname(coef(fit, method = "sub"))
  joint <- sweep(d$Pi, 2, d$prev, "*")
  W <- joint / rowSums(joint)
  rows <- function(b) {
    eta <- drop(d$x %*% b[3:4])
    mu <- plogis(outer(eta, c(0, b[1:2]), "+"))
    fit$xi_hat * (d$y - rowSums(W[d$z_hat + 1L, ] * mu))
  }
  expect_lt(max(abs(colMeans(rows(psi)))), 1e-8)
  J <- vapply(seq_along(psi), function(j) {
    h <- 1e-6; e <- replace(numeric(4), j, h)
    (colMeans(rows(psi + e)) - colMeans(rows(psi - e))) / (2 * h)
  }, numeric(4))
  S <- crossprod(rows(psi)) / 600
  V <- solve(J) %*% S %*% t(solve(J)) / 600
  expect_equal(unname(vcov(fit, method = "sub")), V, tolerance = 1e-6)
})

test_that("integer frequency weights equal replicated rows for sub", {
  d <- .sub_data(300L, family = "poisson", seed = 31L)
  w <- rep(c(1L, 2L, 3L), length.out = 300L)
  idx <- rep(seq_len(300L), w)
  fw <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
              method = "sub", Pi = d$Pi, pi_z = d$pi_z, weights = w)
  fr <- mcglm(d$y[idx], z_hat = d$z_hat[idx], x = d$x[idx, ],
              family = "poisson", method = "sub", Pi = d$Pi, pi_z = d$pi_z)
  expect_equal(coef(fw, method = "sub"), coef(fr, method = "sub"),
               tolerance = 1e-8)
  expect_equal(vcov(fw, method = "sub"), vcov(fr, method = "sub"),
               tolerance = 1e-8)
})

test_that("sub accepts p01/p10 and the formula interface", {
  d <- .sub_data(500L, family = "binomial", seed = 41L)
  df <- data.frame(y = d$y, z = factor(d$z_hat), x1 = d$x1)
  f_pi <- mcglm(y ~ mc(z, d$Pi) + x1, data = df, family = "binomial",
                method = "sub", pi_z = d$pi_z)
  f_pp <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "binomial",
                method = "sub", p01 = d$Pi[2, 1], p10 = d$Pi[1, 2],
                pi_z = d$pi_z)
  expect_equal(unname(coef(f_pi, method = "sub")),
               unname(coef(f_pp, method = "sub")), tolerance = 1e-10)
  expect_equal(names(coef(f_pi, method = "sub")),
               c("gamma", "(Intercept)", "x1"))
})

test_that("sub without P(Z | Z_hat) information errors informatively", {
  d <- .sub_data(200L, seed = 51L)
  expect_error(
    mcglm(d$y, z_hat = d$z_hat, x = d$x, method = "sub"),
    "For sub, supply Pi")
  expect_error(
    mcglm(d$y, z_hat = d$z_hat, x = d$x, method = "sub", c1 = 0.05,
          c2 = -0.01),
    "unused argument")
  expect_error(
    mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "multinomial",
          method = "sub"),
    "Unsupported: sub")
})

# ---- Tests from the main-branch implementation of "sub" (PR #24) ----------
# Both implementations give identical estimates and standard errors with
# known probabilities; these tests carry over its family, weight and
# sandwich-integration coverage.

gen_sub_binary <- function(n = 3000, gamma = 0.8, alpha = c(-0.5, 0.7),
                           p01 = 0.12, p10 = 0.15, prev = 0.4, family,
                           seed = 42) {
  set.seed(seed)
  Pi <- matrix(c(1 - p01, p01, p10, 1 - p10), 2, 2)
  z  <- rbinom(n, 1, prev)
  z_hat <- z
  z_hat[z == 0] <- rbinom(sum(z == 0), 1, p01)
  z_hat[z == 1] <- 1 - rbinom(sum(z == 1), 1, p10)
  x1  <- rnorm(n)
  eta <- gamma * z + alpha[1] + alpha[2] * x1
  y <- switch(family,
              poisson  = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta)),
              gaussian = eta + rnorm(n, 0, 0.4))
  list(df = data.frame(y = y, z = factor(z_hat), x1 = x1),
       y = y, z = z, z_hat = z_hat, x = cbind(1, x1),
       Pi = Pi, p01 = p01, p10 = p10, pi_z = prev,
       truth = c(gamma, alpha))
}

gen_sub_multi <- function(n = 3000, K = 3,
                          gamma = c(1.0, -0.8), alpha = c(0.4, -0.6),
                          family = "poisson", seed = 7) {
  set.seed(seed)
  Pi <- matrix(0.1, K, K); diag(Pi) <- 0.8
  pi_z <- c(0.5, 0.3, 0.2)
  Z  <- sample(0:(K - 1), n, replace = TRUE, prob = pi_z)
  Zh <- vapply(Z, function(z) sample(0:(K - 1), 1, prob = Pi[, z + 1]), 0L)
  x1 <- rnorm(n)
  eta <- c(0, gamma)[Z + 1] + alpha[1] + alpha[2] * x1
  y <- switch(family,
              poisson  = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta)),
              gaussian = eta + rnorm(n, 0, 0.4))
  list(y = y, z = Z, z_hat = Zh, x = cbind(1, x1),
       df = data.frame(y = y, z = factor(Zh), x1 = x1),
       Pi = Pi, pi_z = pi_z, truth = c(gamma, alpha))
}

test_that("sub recovers true parameters across binary GLM families", {
  for (fam in c("poisson", "binomial", "gaussian")) {
    d <- gen_sub_binary(n = 4000, family = fam, seed = 42)
    fit <- mcglm(y ~ mc(z, d$Pi) + x1, data = d$df, family = fam,
                 method = c("naive", "cs", "sub"), pi_z = d$pi_z)
    cf <- coef(fit, method = "sub")
    tol <- if (fam == "binomial") 0.15 else 0.08
    expect_true(all(abs(cf - d$truth) < tol), info = fam)
    V <- vcov(fit, method = "sub")
    expect_true(all(is.finite(V)), info = fam)
    expect_true(all(diag(V) > 0), info = fam)
    ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
    expect_true(min(ev) > -1e-10, info = fam)
  }
})

test_that("sub reduces exactly to naive GLM under zero misclassification", {
  d <- gen_sub_binary(n = 500, p01 = 0, p10 = 0, prev = 0.4,
                      family = "poisson", seed = 13)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
               method = c("naive", "sub"), p01 = 0, p10 = 0, pi_z = 0.4)
  expect_equal(coef(fit, method = "sub"), coef(fit, method = "naive"),
               tolerance = 1e-8)
  expect_equal(vcov(fit, method = "sub"), vcov(fit, method = "naive"),
               tolerance = 1e-8)
})

test_that("sub works for multicategory (K = 3) across GLM families", {
  for (fam in c("poisson", "binomial", "gaussian")) {
    d <- gen_sub_multi(n = 4000, K = 3, family = fam, seed = 7)
    fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = fam,
                 method = c("naive", "cs", "sub"),
                 Pi = d$Pi, pi_z = d$pi_z)
    cf <- coef(fit, method = "sub")
    expect_named(cf, c("gamma1", "gamma2", "alpha0", "alpha1"))
    tol <- if (fam == "binomial") 0.25 else 0.15
    expect_true(all(abs(cf - d$truth) < tol), info = fam)
    V <- vcov(fit, method = "sub")
    expect_true(all(is.finite(V)) && all(diag(V) > 0), info = fam)
  }
})

test_that("sub handles frequency weights (binary and multicategory)", {
  for (fam in c("poisson", "gaussian")) {
    d  <- gen_sub_binary(n = 1500, family = fam, seed = 9)
    wt <- runif(nrow(d$df), 0.5, 1.5)
    fit <- mcglm(y ~ mc(z, d$Pi) + x1, data = d$df, family = fam,
                 method = "sub", pi_z = d$pi_z, weights = wt)
    expect_true(all(is.finite(coef(fit, method = "sub"))), info = fam)
    V <- vcov(fit, method = "sub")
    expect_true(all(is.finite(V)) && all(diag(V) > 0), info = fam)

    dm <- gen_sub_multi(n = 1500, K = 3, family = fam, seed = 10)
    wtm <- runif(length(dm$y), 0.5, 1.5)
    fitm <- mcglm(dm$y, z_hat = dm$z_hat, x = dm$x, family = fam,
                  method = "sub", Pi = dm$Pi, pi_z = dm$pi_z, weights = wtm)
    expect_true(all(is.finite(coef(fitm, method = "sub"))), info = fam)
    Vm <- vcov(fitm, method = "sub")
    expect_true(all(is.finite(Vm)) && all(diag(Vm) > 0), info = fam)
  }
})

test_that("sub: formula and matrix interfaces agree with a validation sample; mclm forwards it", {
  d <- gen_sub_binary(n = 800, family = "poisson", seed = 66)
  idx <- sample.int(800, 200)
  v <- list(z = d$z[idx], index = idx)
  fit_form <- mcglm(y ~ mc(z) + x1, data = d$df, family = "poisson",
                    method = "sub", validation = v)
  fit_mat  <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                    method = "sub", validation = v)
  expect_equal(unname(coef(fit_form, method = "sub")),
               unname(coef(fit_mat, method = "sub")), tolerance = 1e-8)
  expect_equal(unname(vcov(fit_form, method = "sub")),
               unname(vcov(fit_mat, method = "sub")), tolerance = 1e-8)

  fit_lm <- mclm(y ~ mc(z) + x1, data = d$df, method = "sub", validation = v,
                 mc_control = control_mc(variance = "conditional"))
  expect_length(coef(fit_lm, method = "sub"), 3L)
  expect_true(all(is.finite(vcov(fit_lm, method = "sub"))))
})

test_that("sandwich::estfun and bread match vcov for sub (binary and K = 3)", {
  skip_if_not_installed("sandwich")
  d2 <- gen_sub_binary(n = 1000, family = "poisson", seed = 19)
  fit2 <- mcglm(d2$y, z_hat = d2$z_hat, x = d2$x, family = "poisson",
                method = c("cs", "sub"), p01 = d2$p01, p10 = d2$p10,
                pi_z = d2$pi_z)
  expect_equal(colMeans(sandwich::estfun(fit2, method = "sub")),
               rep(0, 3), ignore_attr = TRUE, tolerance = 1e-6)
  B2 <- sandwich::bread(fit2, method = "sub")
  S2 <- sandwich::meat(fit2, method = "sub")
  expect_equal(unname(B2 %*% S2 %*% t(B2) / nobs(fit2)),
               unname(vcov(fit2, method = "sub")), tolerance = 1e-10)

  d3 <- gen_sub_multi(n = 1000, K = 3, family = "poisson", seed = 23)
  fit3 <- mcglm(d3$y, z_hat = d3$z_hat, x = d3$x, family = "poisson",
                method = c("cs", "sub"), Pi = d3$Pi, pi_z = d3$pi_z)
  expect_equal(colMeans(sandwich::estfun(fit3, method = "sub")),
               rep(0, 4), ignore_attr = TRUE, tolerance = 1e-6)
  B3 <- sandwich::bread(fit3, method = "sub")
  S3 <- sandwich::meat(fit3, method = "sub")
  expect_equal(unname(B3 %*% S3 %*% t(B3) / nobs(fit3)),
               unname(vcov(fit3, method = "sub")), tolerance = 1e-10)

  idx <- sample.int(1000, 200)
  fit_v <- mcglm(d2$y, z_hat = d2$z_hat, x = d2$x, family = "poisson",
                 method = "sub", validation = list(z = d2$z[idx], index = idx))
  expect_error(sandwich::estfun(fit_v, method = "sub"), "known misclassification")
  expect_error(sandwich::bread(fit_v, method = "sub"), "known misclassification")
})

test_that("sub guards against zero proxy probability and unidentified systems", {
  set.seed(99)
  n <- 100
  x <- cbind(1, rnorm(n))
  zh <- rbinom(n, 1, 0.5)
  y_p <- rpois(n, exp(0.5 + 0.3 * x[, 2]))
  # p10 = 1 with p01 = 0: no unit can have z_hat = 1
  expect_error(
    mcglm(y_p, z_hat = zh, x = x, family = "poisson", method = "sub",
          p01 = 0, p10 = 1, pi_z = 0.5),
    "P\\(Z_hat = j\\) implied by Pi and pi_z is zero")
  # Pi with identical columns: P(Z | Z_hat) is constant and gamma is not
  # identified; the fit warns, records the failure and reports no variance.
  for (fam in c("gaussian", "poisson")) {
    y <- if (fam == "gaussian") rnorm(n) else y_p
    fit <- suppressWarnings(
      mcglm(y, z_hat = zh, x = x, family = fam, method = "sub",
            p01 = 0.5, p10 = 0.5, pi_z = 0.5))
    expect_false(fit$convergence$sub$converged, info = fam)
    expect_error(vcov(fit, method = "sub"), "No variance", info = fam)
    expect_warning(
      mcglm(y, z_hat = zh, x = x, family = fam, method = "sub",
            p01 = 0.5, p10 = 0.5, pi_z = 0.5),
      "did not converge")
  }
})
