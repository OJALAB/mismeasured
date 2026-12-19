# --------------------------------------------------------------------------
# mcglm() under frequency weights
# Strategy: duplication-equivalence — fitting on n rows with frequency
# weights w_i must equal fitting on the row-replicated dataset (each row
# repeated w_i times). Held to numerical precision.
# --------------------------------------------------------------------------

# Helper: replicate rows according to weights and refit unweighted
.expand_by_weights <- function(z, x, y, w) {
  idx <- rep.int(seq_along(w), w)
  list(z = z[idx], x = x[idx, , drop = FALSE], y = y[idx])
}

.simulate_binary <- function(n, family, p01 = 0.10, p10 = 0.15,
                             alpha = c(-0.5, 0.7), gamma = 0.8, pi_z = 0.4,
                             seed = 1) {
  set.seed(seed)
  x  <- cbind(1, rnorm(n))
  z  <- rbinom(n, 1, pi_z)
  eta <- drop(x %*% alpha + gamma * z)
  y <- switch(family,
              binomial = rbinom(n, 1, plogis(eta)),
              poisson  = rpois(n, exp(eta)),
              gaussian = eta + rnorm(n, sd = 0.5))
  z_hat <- z
  z_hat[z == 0] <- rbinom(sum(z == 0), 1, p01)
  z_hat[z == 1] <- 1 - rbinom(sum(z == 1), 1, p10)
  list(y = y, z_hat = z_hat, x = x, p01 = p01, p10 = p10, pi_z = pi_z)
}

.simulate_K <- function(n, K = 3, family = "poisson", seed = 1) {
  set.seed(seed)
  pi_vec <- c(0.5, 0.3, 0.2)[seq_len(K)]
  pi_vec <- pi_vec / sum(pi_vec)
  Pi <- matrix(0.05, K, K); diag(Pi) <- 1 - 0.05 * (K - 1)
  z <- sample(0:(K - 1), n, replace = TRUE, prob = pi_vec)
  z_hat <- vapply(z, function(zi) sample(0:(K - 1), 1, prob = Pi[, zi + 1]),
                  integer(1))
  x <- cbind(1, rnorm(n))
  gamma_full <- c(0, 0.7, -0.4)[seq_len(K)]
  alpha <- c(-0.3, 0.5)
  eta <- drop(x %*% alpha) + gamma_full[z + 1]
  y <- switch(family,
              binomial = rbinom(n, 1, plogis(eta)),
              poisson  = rpois(n, exp(eta)),
              gaussian = eta + rnorm(n, sd = 0.5))
  list(y = y, z_hat = z_hat, x = x, Pi = Pi, pi_z = pi_vec)
}

# ==========================================================================
# Binary case: bcm, cs match expansion under integer weights
# ==========================================================================

test_that("binary bcm/cs respect frequency weights (Poisson)", {
  d <- .simulate_binary(150, "poisson", seed = 11)
  w <- sample(1:3, 150, replace = TRUE)
  ex <- .expand_by_weights(d$z_hat, d$x, d$y, w)

  fit_w <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                 method = c("naive", "bca", "bcm", "cs"),
                 p01 = d$p01, p10 = d$p10, pi_z = d$pi_z,
                 weights = w)
  fit_e <- mcglm(ex$y, z_hat = ex$z, x = ex$x, family = "poisson",
                 method = c("naive", "bca", "bcm", "cs"),
                 p01 = d$p01, p10 = d$p10, pi_z = d$pi_z)

  for (m in c("naive", "bca", "bcm", "cs")) {
    expect_equal(fit_w$coefficients[[m]], fit_e$coefficients[[m]],
                 tolerance = 1e-6, info = m)
  }
})

test_that("binary bcm/cs respect frequency weights (binomial)", {
  d <- .simulate_binary(150, "binomial", seed = 12)
  w <- sample(1:3, 150, replace = TRUE)
  ex <- .expand_by_weights(d$z_hat, d$x, d$y, w)

  fit_w <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "binomial",
                 method = c("bcm", "cs"),
                 p01 = d$p01, p10 = d$p10, pi_z = d$pi_z, weights = w)
  fit_e <- mcglm(ex$y, z_hat = ex$z, x = ex$x, family = "binomial",
                 method = c("bcm", "cs"),
                 p01 = d$p01, p10 = d$p10, pi_z = d$pi_z)

  expect_equal(fit_w$coefficients$bcm, fit_e$coefficients$bcm, tolerance = 1e-6)
  expect_equal(fit_w$coefficients$cs,  fit_e$coefficients$cs,  tolerance = 1e-6)
})

# ==========================================================================
# Multicategory case: bca, bcm, cs (analytical & numerical Jacobian)
# ==========================================================================

test_that("multicategory bca/bcm/cs respect frequency weights (analytical)", {
  d <- .simulate_K(120, K = 3, family = "poisson", seed = 21)
  w <- sample(1:3, 120, replace = TRUE)
  ex <- .expand_by_weights(d$z_hat, d$x, d$y, w)

  fit_w <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                 method = c("naive", "bca", "bcm", "cs"),
                 Pi = d$Pi, pi_z = d$pi_z, weights = w,
                 jacobian = "analytical")
  fit_e <- mcglm(ex$y, z_hat = ex$z, x = ex$x, family = "poisson",
                 method = c("naive", "bca", "bcm", "cs"),
                 Pi = d$Pi, pi_z = d$pi_z,
                 jacobian = "analytical")
  for (m in c("naive", "bca", "bcm", "cs")) {
    expect_equal(fit_w$coefficients[[m]], fit_e$coefficients[[m]],
                 tolerance = 1e-6, info = m)
  }
})

test_that("multicategory bcm/cs respect frequency weights (numerical Jacobian)", {
  d <- .simulate_K(120, K = 3, family = "binomial", seed = 22)
  w <- sample(1:3, 120, replace = TRUE)
  ex <- .expand_by_weights(d$z_hat, d$x, d$y, w)

  fit_w <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "binomial",
                 method = c("bcm", "cs"),
                 Pi = d$Pi, pi_z = d$pi_z, weights = w,
                 jacobian = "numerical")
  fit_e <- mcglm(ex$y, z_hat = ex$z, x = ex$x, family = "binomial",
                 method = c("bcm", "cs"),
                 Pi = d$Pi, pi_z = d$pi_z,
                 jacobian = "numerical")
  expect_equal(fit_w$coefficients$bcm, fit_e$coefficients$bcm, tolerance = 1e-5)
  expect_equal(fit_w$coefficients$cs,  fit_e$coefficients$cs,  tolerance = 1e-5)
})

# ==========================================================================
# Onestep: K=2 and K=3 must respect weights too
# ==========================================================================

test_that("binary onestep respects frequency weights", {
  skip_if_not_installed("RTMB")
  d <- .simulate_binary(200, "poisson", seed = 31)
  w <- sample(1:2, 200, replace = TRUE)
  ex <- .expand_by_weights(d$z_hat, d$x, d$y, w)

  fit_w <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                 method = "onestep",
                 p01 = d$p01, p10 = d$p10, pi_z = d$pi_z,
                 fix_omega = TRUE, weights = w)
  fit_e <- mcglm(ex$y, z_hat = ex$z, x = ex$x, family = "poisson",
                 method = "onestep",
                 p01 = d$p01, p10 = d$p10, pi_z = d$pi_z,
                 fix_omega = TRUE)

  expect_equal(fit_w$coefficients$onestep, fit_e$coefficients$onestep,
               tolerance = 1e-3)
})

test_that("multicategory onestep respects frequency weights", {
  skip_if_not_installed("RTMB")
  d <- .simulate_K(150, K = 3, family = "poisson", seed = 32)
  w <- sample(1:2, 150, replace = TRUE)
  ex <- .expand_by_weights(d$z_hat, d$x, d$y, w)

  fit_w <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                 method = "onestep",
                 Pi = d$Pi, pi_z = d$pi_z, fix_omega = TRUE, weights = w)
  fit_e <- mcglm(ex$y, z_hat = ex$z, x = ex$x, family = "poisson",
                 method = "onestep",
                 Pi = d$Pi, pi_z = d$pi_z, fix_omega = TRUE)

  expect_equal(fit_w$coefficients$onestep, fit_e$coefficients$onestep,
               tolerance = 1e-3)
})

# --------------------------------------------------------------------------
# All corrected methods, validation samples, estimated pi_z and the
# likelihood-based S3 methods under frequency weights
# --------------------------------------------------------------------------

gen_w <- function(n = 300, family = "poisson", seed = 1) {
  set.seed(seed)
  x1 <- rnorm(n)
  z  <- rbinom(n, 1, 0.4)
  zh <- ifelse(z == 1, 1 - rbinom(n, 1, 0.15), rbinom(n, 1, 0.1))
  eta <- 0.6 * z - 0.4 + 0.5 * x1
  y <- switch(family,
              poisson  = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta)),
              gaussian = rnorm(n, eta))
  w <- sample(1:4, n, replace = TRUE)
  list(y = y, z = z, zh = zh, x = cbind(1, x1), w = w,
       i = rep(seq_len(n), w))
}

test_that("weighted fits equal expanded-data fits for every method", {
  m <- c("naive", "bca", "bcm", "cs", "sub", "ec", "il", "cs_akn")
  for (fam in c("poisson", "binomial", "gaussian")) {
    d <- gen_w(family = fam, seed = 2)
    args <- list(family = fam, method = m, p01 = 0.1, p10 = 0.15, pi_z = 0.4,
                 vcov_corrected = TRUE)
    fw <- do.call(mcglm, c(list(d$y, z_hat = d$zh, x = d$x, weights = d$w),
                           args))
    fe <- do.call(mcglm, c(list(d$y[d$i], z_hat = d$zh[d$i],
                                x = d$x[d$i, ]), args))
    for (mm in m) {
      expect_equal(coef(fw, method = mm), coef(fe, method = mm),
                   tolerance = 1e-6, info = paste(fam, mm))
      expect_equal(vcov(fw, method = mm), vcov(fe, method = mm),
                   tolerance = 1e-6, info = paste(fam, mm))
    }
  }
})

test_that("weighted fits equal expanded fits with a validation sample", {
  d <- gen_w(n = 500, seed = 3)
  m <- c("naive", "cs", "sub", "ec", "il", "cs_akn")
  set.seed(30)
  zv  <- rbinom(150, 1, 0.4)
  zhv <- ifelse(zv == 1, 1 - rbinom(150, 1, 0.15), rbinom(150, 1, 0.1))
  fw <- mcglm(d$y, z_hat = d$zh, x = d$x, method = m, weights = d$w,
              validation = list(z = zv, z_hat = zhv))
  fe <- mcglm(d$y[d$i], z_hat = d$zh[d$i], x = d$x[d$i, ], method = m,
              validation = list(z = zv, z_hat = zhv))
  idx <- 1:120
  idx_e <- which(d$i %in% idx)
  fwi <- mcglm(d$y, z_hat = d$zh, x = d$x, method = m, weights = d$w,
               validation = list(z = d$z[idx], index = idx))
  fei <- mcglm(d$y[d$i], z_hat = d$zh[d$i], x = d$x[d$i, ], method = m,
               validation = list(z = d$z[d$i][idx_e], index = idx_e))
  for (mm in m) {
    expect_equal(coef(fw, method = mm), coef(fe, method = mm),
                 tolerance = 1e-8, info = mm)
    expect_equal(vcov(fw, method = mm), vcov(fe, method = mm),
                 tolerance = 1e-5, info = mm)
    expect_equal(coef(fwi, method = mm), coef(fei, method = mm),
                 tolerance = 1e-8, info = mm)
    expect_equal(vcov(fwi, method = mm), vcov(fei, method = mm),
                 tolerance = 1e-5, info = mm)
  }
})

test_that("pi_z estimated from the proxies uses the weights", {
  d <- gen_w(seed = 4)
  Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2L)
  fw <- mcglm(d$y, z_hat = d$zh, x = d$x, method = c("cs", "sub"), Pi = Pi,
              weights = d$w)
  fe <- mcglm(d$y[d$i], z_hat = d$zh[d$i], x = d$x[d$i, ],
              method = c("cs", "sub"), Pi = Pi)
  expect_equal(fw$misclass$pi_z, fe$misclass$pi_z)
  expect_equal(coef(fw, method = "sub"), coef(fe, method = "sub"))
})

test_that("nobs, logLik, AIC and BIC follow the expanded data", {
  for (fam in c("poisson", "binomial", "gaussian")) {
    d <- gen_w(family = fam, seed = 5)
    fw <- mcglm(d$y, z_hat = d$zh, x = d$x, family = fam, method = "naive",
                weights = d$w)
    fe <- mcglm(d$y[d$i], z_hat = d$zh[d$i], x = d$x[d$i, ], family = fam,
                method = "naive")
    expect_equal(nobs(fw), sum(d$w))
    expect_equal(nobs(fw), nobs(fe))
    expect_equal(logLik(fw), logLik(fe), info = fam)
    expect_equal(AIC(fw), AIC(fe), info = fam)
    expect_equal(BIC(fw), BIC(fe), info = fam)
    expect_equal(summary(fw)$df.residual, summary(fe)$df.residual)
  }
})

test_that("AIC and BIC honour method", {
  skip_if_not_installed("RTMB")
  d <- gen_w(seed = 6)
  fit <- mcglm(d$y, z_hat = d$zh, x = d$x, method = c("naive", "onestep"))
  for (mm in c("naive", "onestep")) {
    ll <- logLik(fit, method = mm)
    expect_equal(AIC(fit, method = mm),
                 -2 * as.numeric(ll) + 2 * attr(ll, "df"), info = mm)
    expect_equal(BIC(fit, method = mm),
                 -2 * as.numeric(ll) + log(nobs(fit)) * attr(ll, "df"),
                 info = mm)
  }
  expect_false(isTRUE(all.equal(AIC(fit, method = "naive"),
                                AIC(fit, method = "onestep"))))
})

test_that("estfun and bread default to the method of coef()", {
  skip_if_not_installed("sandwich")
  d <- gen_w(seed = 7)
  # the default method (il) has estimating functions when the
  # probabilities are known
  fit <- mcglm(d$y, z_hat = d$zh, x = d$x, method = c("naive", "cs", "il"),
               p01 = 0.1, p10 = 0.15, pi_z = 0.4)
  expect_no_message(ef <- sandwich::estfun(fit))
  expect_equal(ef, sandwich::estfun(fit, method = "il"))
  expect_no_message(B <- sandwich::bread(fit))
  expect_equal(B, sandwich::bread(fit, method = "il"))
  expect_false(isTRUE(all.equal(B, sandwich::bread(fit, method = "cs"))))
  fit_cs <- mcglm(d$y, z_hat = d$zh, x = d$x, method = c("naive", "il", "cs"),
                  p01 = 0.1, p10 = 0.15, pi_z = 0.4)
  expect_equal(sandwich::estfun(fit_cs),
               sandwich::estfun(fit_cs, method = "cs"))
  expect_equal(sandwich::bread(fit_cs), sandwich::bread(fit_cs, method = "cs"))
  fit_il <- mcglm(d$y, z_hat = d$zh, x = d$x, method = "il",
                  p01 = 0.1, p10 = 0.15, pi_z = 0.4)
  expect_equal(sandwich::sandwich(fit_il), vcov(fit_il), ignore_attr = TRUE)
})

test_that("Z_hat-stratified audits with main-study frequency weights equal the expanded data", {
  d <- gen_w(n = 600, seed = 8)
  m <- c("cs", "sub", "il", "cs_akn")
  idx <- c(which(d$zh == 0)[1:60], which(d$zh == 1)[1:60])
  idx_e <- which(d$i %in% idx)
  quiet <- control_mc(on_ill = "none", covariate_check = "none")
  fw <- mcglm(d$y, z_hat = d$zh, x = d$x, method = m, weights = d$w,
              validation = validation_sample(d$z[idx], index = idx,
                                             strata = "z_hat"),
              mc_control = quiet)
  fe <- mcglm(d$y[d$i], z_hat = d$zh[d$i], x = d$x[d$i, ], method = m,
              validation = validation_sample(d$z[d$i][idx_e], index = idx_e,
                                             strata = "z_hat"),
              mc_control = quiet)
  set.seed(80)
  zv  <- rbinom(400, 1, 0.4)
  zhv <- ifelse(zv == 1, 1 - rbinom(400, 1, 0.15), rbinom(400, 1, 0.1))
  iv  <- c(which(zhv == 0)[1:80], which(zhv == 1)[1:80])
  ext <- validation_sample(zv[iv], zhv[iv], strata = "z_hat",
                           N_strata = c("0" = sum(zhv == 0),
                                        "1" = sum(zhv == 1)))
  fwx <- mcglm(d$y, z_hat = d$zh, x = d$x, method = m, weights = d$w,
               validation = ext)
  fex <- mcglm(d$y[d$i], z_hat = d$zh[d$i], x = d$x[d$i, ], method = m,
               validation = ext)
  for (mm in m) {
    expect_equal(coef(fw, method = mm), coef(fe, method = mm),
                 tolerance = 1e-8, info = mm)
    expect_equal(vcov(fw, method = mm), vcov(fe, method = mm),
                 tolerance = 1e-5, info = mm)
    expect_equal(coef(fwx, method = mm), coef(fex, method = mm),
                 tolerance = 1e-8, info = mm)
    expect_equal(vcov(fwx, method = mm), vcov(fex, method = mm),
                 tolerance = 1e-5, info = mm)
  }
})

test_that("the covariate checks count validated rows with their weights", {
  d <- gen_w(n = 600, seed = 9)
  idx <- 1:150
  idx_e <- which(d$i %in% idx)
  fw <- suppressWarnings(mcglm(d$y, z_hat = d$zh, x = d$x, method = "sub",
                               weights = d$w,
                               validation = list(z = d$z[idx], index = idx)))
  fe <- suppressWarnings(mcglm(d$y[d$i], z_hat = d$zh[d$i], x = d$x[d$i, ],
                               method = "sub",
                               validation = list(z = d$z[d$i][idx_e],
                                                 index = idx_e)))
  expect_false(is.null(fw$covariate_tests))
  expect_equal(fw$covariate_tests, fe$covariate_tests, tolerance = 1e-6)
})

test_that("binomial fits do not depend on the scale of frequency weights", {
  # glm()'s binomial start reads the weights as trial counts; weights in the
  # thousands made the naive fit, and every method started from it, diverge
  d <- gen_w(n = 400, family = "binomial", seed = 21)
  m <- c("naive", "bca", "bcm", "cs")
  fit <- function(s) mcglm(d$y, z_hat = d$zh, x = d$x, family = "binomial",
                           method = m, p01 = 0.1, p10 = 0.15, pi_z = 0.4,
                           weights = s * d$w)
  f1 <- fit(1)
  f2 <- fit(2000)
  for (mm in m) {
    expect_equal(coef(f2, method = mm), coef(f1, method = mm),
                 tolerance = 1e-8, info = mm)
    expect_equal(2000 * vcov(f2, method = mm), vcov(f1, method = mm),
                 tolerance = 1e-6, info = mm)
  }

  # (fractional weights: whole-number weights are expanded into rows by
  # simex(), and a fit of 2000 times as many rows has other simulated errors)
  x1 <- d$x[, 2]
  fs <- function(s) simex(y ~ me(x1, 0.5), family = binomial(),
                          data = data.frame(y = d$y, x1 = x1),
                          weights = s * d$w, B = 10)
  # glm() warns about non-integer binomial counts for fractional weights
  expect_equal(suppressWarnings(coef(fs(2000.5))),
               suppressWarnings(coef(fs(1.5))), tolerance = 1e-8)
})

test_that("multinomial onestep starts do not depend on the weight scale", {
  skip_if_not_installed("RTMB")
  set.seed(22)
  n <- 400
  x1 <- rnorm(n)
  z <- rbinom(n, 1, 0.4)
  zh <- ifelse(z == 1, 1 - rbinom(n, 1, 0.1), rbinom(n, 1, 0.15))
  eta <- cbind(0, -0.5 + 0.8 * z + 0.3 * x1, -1 - 0.4 * z + 0.5 * x1)
  y <- apply(exp(eta) / rowSums(exp(eta)), 1,
             function(p) sample(0:2, 1, prob = p))
  df <- data.frame(y = y, z = zh, x1 = x1)
  Pi <- matrix(c(0.85, 0.15, 0.1, 0.9), 2)
  w <- sample(1:4, n, replace = TRUE)
  fit <- function(s) suppressWarnings(
    mcglm(y ~ mc(z, Pi) + x1, data = df, family = "multinomial",
          method = "onestep", pi_z = 0.4, weights = s * w, fix_omega = TRUE))
  expect_equal(unlist(coef(fit(500), method = "onestep")),
               unlist(coef(fit(1), method = "onestep")), tolerance = 1e-3)
})
