# Per-observation (covariate-dependent) misclassification probabilities for
# K = 2: p01(x_i), p10(x_i) and pi_z = P(Z = 1 | x_i) given as vectors.

gen_per_obs <- function(n = 1500, family = "poisson", seed = 1) {
  set.seed(seed)
  x1  <- rnorm(n)
  rho <- plogis(-0.3 + 0.8 * x1)
  p01 <- plogis(-2 + 0.5 * x1)
  p10 <- plogis(-1.5 - 0.3 * x1)
  z   <- rbinom(n, 1, rho)
  zh  <- ifelse(z == 1, 1 - rbinom(n, 1, p10), rbinom(n, 1, p01))
  eta <- 0.6 * z - 0.4 + 0.5 * x1
  y <- switch(family,
              poisson  = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta)),
              gaussian = rnorm(n, eta))
  list(y = y, z_hat = zh, x = cbind(1, x1), x1 = x1, rho = rho, p01 = p01,
       p10 = p10)
}

# Root of the mean of a per-observation estimating function, numerical
# Jacobian: an implementation independent of the package's helpers.
solve_ee <- function(start, phi) {
  f <- function(p) colMeans(phi(p))
  unname(nleqslv::nleqslv(unname(start), f, control = list(ftol = 1e-13))$x)
}

test_that("constant per-observation vectors reproduce the scalar fit", {
  d <- gen_per_obs(n = 800, seed = 3)
  n <- length(d$y)
  m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "il", "cs_akn")
  f1 <- mcglm(d$y, z_hat = d$z_hat, x = d$x, method = m,
              p01 = 0.1, p10 = 0.15, pi_z = 0.4, vcov_corrected = TRUE)
  f2 <- mcglm(d$y, z_hat = d$z_hat, x = d$x, method = m,
              p01 = rep(0.1, n), p10 = rep(0.15, n), pi_z = rep(0.4, n),
              vcov_corrected = TRUE)
  for (mm in m) {
    expect_equal(coef(f2, method = mm), coef(f1, method = mm),
                 tolerance = 1e-8, info = mm)
    expect_equal(vcov(f2, method = mm), vcov(f1, method = mm),
                 tolerance = 1e-6, info = mm)
  }
})

test_that("cs with per-observation c1(x), c2(x) solves the paper's equation", {
  skip_if_not_installed("numDeriv")
  for (fam in c("poisson", "binomial", "gaussian")) {
    d <- gen_per_obs(family = fam, seed = 5)
    fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = fam,
                 method = c("naive", "cs"), p01 = d$p01, p10 = d$p10,
                 pi_z = d$rho)
    mu <- .normalize_family(fam)$linkinv
    c1 <- d$p01 * (1 - d$rho)
    c2 <- c1 - d$p10 * d$rho
    xh <- cbind(d$z_hat, d$x)
    phi <- function(p) {
      delta <- mu(p[1] + drop(d$x %*% p[-1])) - mu(drop(d$x %*% p[-1]))
      xh * (d$y - mu(drop(xh %*% p))) - cbind(-c1 * delta, -c2 * delta * d$x)
    }
    est <- solve_ee(coef(fit, method = "naive"), phi)
    expect_equal(unname(coef(fit, method = "cs")), est, tolerance = 1e-8,
                 info = fam)
    J <- numDeriv::jacobian(function(p) colMeans(phi(p)), est)
    V <- solve(J) %*% (crossprod(phi(est)) / length(d$y)) %*% t(solve(J)) /
      length(d$y)
    expect_equal(unname(vcov(fit, method = "cs")), V, tolerance = 1e-6,
                 info = fam)
    expect_true(fit$convergence$cs$converged)
  }
})

test_that("sub, ec and cs_akn use the per-observation probabilities", {
  d <- gen_per_obs(seed = 7)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x,
               method = c("naive", "sub", "ec", "il", "cs_akn"),
               p01 = d$p01, p10 = d$p10, pi_z = d$rho)
  mu <- exp
  # sub: P(Z = 1 | Z_hat_i, x_i) by Bayes, row by row
  a1 <- ifelse(d$z_hat == 1, 1 - d$p10, d$p10) * d$rho
  a0 <- ifelse(d$z_hat == 1, d$p01, 1 - d$p01) * (1 - d$rho)
  w1 <- a1 / (a0 + a1)
  xh <- cbind(d$z_hat, d$x)
  sub <- solve_ee(coef(fit, method = "naive"), function(p) {
    eta <- drop(d$x %*% p[-1])
    xh * (d$y - ((1 - w1) * mu(eta) + w1 * mu(p[1] + eta)))
  })
  expect_equal(unname(coef(fit, method = "sub")), sub, tolerance = 1e-8)
  # ec = il: posterior mean of the complete-data score
  ec <- solve_ee(coef(fit, method = "naive"), function(p) {
    eta <- drop(d$x %*% p[-1])
    f0 <- (1 - w1) * dpois(d$y, mu(eta))
    f1 <- w1 * dpois(d$y, mu(p[1] + eta))
    post <- f1 / (f0 + f1)
    (1 - post) * cbind(0, d$x) * (d$y - mu(eta)) +
      post * cbind(1, d$x) * (d$y - mu(p[1] + eta))
  })
  expect_equal(unname(coef(fit, method = "ec")), ec, tolerance = 1e-6)
  expect_equal(coef(fit, method = "il"), coef(fit, method = "ec"))
  # cs_akn: surrogate (z_hat - p01_i) / (1 - p01_i - p10_i)
  zs <- (d$z_hat - d$p01) / (1 - d$p01 - d$p10)
  akn <- solve_ee(coef(fit, method = "naive"), function(p) {
    eta <- drop(d$x %*% p[-1])
    s0 <- cbind(0, d$x) * (d$y - mu(eta))
    s1 <- cbind(1, d$x) * (d$y - mu(p[1] + eta))
    s0 + zs * (s1 - s0)
  })
  expect_equal(unname(coef(fit, method = "cs_akn")), akn, tolerance = 1e-8)
  for (mm in c("sub", "ec", "cs_akn"))
    expect_true(all(is.finite(sqrt(diag(vcov(fit, method = mm))))), info = mm)
})

test_that("a constant Pi with a per-observation prevalence works", {
  d <- gen_per_obs(n = 600, seed = 9)
  Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2L)
  f1 <- mcglm(d$y, z_hat = d$z_hat, x = d$x, method = c("cs", "sub"),
              Pi = Pi, pi_z = d$rho)
  f2 <- mcglm(d$y, z_hat = d$z_hat, x = d$x, method = c("cs", "sub"),
              p01 = 0.1, p10 = 0.15, pi_z = d$rho)
  expect_equal(coef(f1, method = "cs"), coef(f2, method = "cs"))
  expect_equal(coef(f1, method = "sub"), coef(f2, method = "sub"))
})

test_that("formula interface and mclm() accept per-observation probabilities", {
  d <- gen_per_obs(n = 600, family = "gaussian", seed = 11)
  df <- data.frame(y = d$y, z = d$z_hat, x1 = d$x1)
  f_mat <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "gaussian",
                 method = c("cs", "sub"), p01 = d$p01, p10 = d$p10,
                 pi_z = d$rho)
  f_frm <- mcglm(y ~ mc(z) + x1, data = df, family = "gaussian",
                 method = c("cs", "sub"), p01 = d$p01, p10 = d$p10,
                 pi_z = d$rho)
  f_lm <- mclm(y ~ mc(z) + x1, data = df, method = c("cs", "sub"),
               p01 = d$p01, p10 = d$p10, pi_z = d$rho)
  for (mm in c("cs", "sub")) {
    expect_equal(unname(coef(f_frm, method = mm)),
                 unname(coef(f_mat, method = mm)), info = mm)
    expect_equal(unname(coef(f_lm, method = mm)),
                 unname(coef(f_mat, method = mm)), info = mm)
  }
})

test_that("estfun and bread match vcov with per-observation probabilities", {
  skip_if_not_installed("sandwich")
  d <- gen_per_obs(n = 800, seed = 13)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, method = c("cs", "sub"),
               p01 = d$p01, p10 = d$p10, pi_z = d$rho)
  for (mm in c("cs", "sub")) {
    expect_equal(colMeans(sandwich::estfun(fit, method = mm)), rep(0, 3),
                 ignore_attr = TRUE, tolerance = 1e-6, info = mm)
    B <- sandwich::bread(fit, method = mm)
    S <- sandwich::meat(fit, method = mm)
    expect_equal(unname(B %*% S %*% t(B) / nobs(fit)),
                 unname(vcov(fit, method = mm)), tolerance = 1e-8, info = mm)
  }
})

test_that("per-observation probabilities are validated", {
  d <- gen_per_obs(n = 300, seed = 15)
  n <- length(d$y)
  fit_po <- function(...)
    mcglm(d$y, z_hat = d$z_hat, x = d$x, method = c("naive", "cs"), ...)
  expect_error(fit_po(p01 = d$p01[-1], p10 = 0.1, pi_z = 0.4),
               "one per observation \\(length 300\\)")
  expect_error(fit_po(p01 = c(d$p01[-1], 1.2), p10 = 0.1, pi_z = 0.4),
               "finite probability")
  expect_error(fit_po(p01 = 0.1, p10 = 0.1, pi_z = d$rho[-1]),
               "pi_z must have length 1 or 300")
  expect_error(fit_po(Pi = diag(2) * 0.8 + 0.1, p01 = d$p01, pi_z = 0.4),
               "without Pi")
  expect_error(mcglm(d$y, z_hat = d$z_hat, x = d$x, method = "onestep",
                     fix_omega = TRUE, p01 = 0.1, p10 = 0.1, pi_z = d$rho),
               "not supported for method 'onestep'")
  expect_error(mcglm(d$y, z_hat = d$z_hat, x = d$x, method = "cs",
                     pi_z = d$rho,
                     validation = list(z = rbinom(50, 1, 0.4),
                                       z_hat = rbinom(50, 1, 0.4))),
               "cannot be combined with a validation sample")
  zh3 <- sample(0:2, n, replace = TRUE)
  expect_error(mcglm(d$y, z_hat = zh3, x = d$x, method = "cs", K = 3,
                     Pi = diag(3) * 0.7 + 0.1, pi_z = rep(1 / 3, 3),
                     p01 = d$p01),
               "without Pi|K = 2 only")
  # P(Z_hat = z_hat_i | x_i) = 0 for a row with z_hat = 1, p01 = 0, rho = 0
  rho0 <- d$rho
  rho0[which(d$z_hat == 1)[1]] <- 0
  expect_error(mcglm(d$y, z_hat = d$z_hat, x = d$x, method = "sub",
                     p01 = 0, p10 = 0.1, pi_z = rho0),
               "is zero for 1 observation")
  # rates that vary by row: a near-zero 1 - p01 - p10 stops cs_akn
  expect_error(mcglm(d$y, z_hat = d$z_hat, x = d$x, method = "cs_akn",
                     p01 = replace(d$p01, 1, 0.5), p10 = 0.48),
               "below control_mc\\(sigma_min = 0.05\\) in 1 of")
  expect_silent(mcglm(d$y, z_hat = d$z_hat, x = d$x, method = "cs_akn",
                      p01 = replace(d$p01, 1, 0.5), p10 = 0.48,
                      mc_control = control_mc(on_ill = "none")))
  # constant rates keep following on_ill
  expect_warning(mismeasured:::.akn_check_rates(0.5, 0.48),
                 "\\|1 - p01 - p10\\| = 0.02")
  expect_error(mismeasured:::.akn_check_rates(
    0.5, 0.48, control_mc(on_ill = "error")), "is below 0.05")
})

test_that("per-observation probabilities remove the bias when Z depends on x", {
  skip_on_cran()
  d <- gen_per_obs(n = 20000, seed = 17)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x,
               method = c("cs", "sub", "ec", "cs_akn"),
               p01 = d$p01, p10 = d$p10, pi_z = d$rho)
  for (mm in c("cs", "sub", "ec", "cs_akn")) {
    se <- sqrt(vcov(fit, method = mm)[1, 1])
    expect_lt(abs(coef(fit, method = mm)[[1]] - 0.6), 4 * se, label = mm)
  }
})
