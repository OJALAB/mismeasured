# --------------------------------------------------------------------------
# estfun() and bread() for cs_akn, ec, il and fixed-weight onestep with
# known misclassification probabilities; a numerically singular Jacobian of
# the one-step bcm correction.
# --------------------------------------------------------------------------

.sw_sim <- function(n, fam, K = 2, seed = 1) {
  set.seed(seed)
  if (K == 2) {
    Pi <- matrix(c(.9, .1, .15, .85), 2)
    pz <- c(.6, .4)
  } else {
    Pi <- matrix(c(.8, .15, .05, .1, .8, .1, .05, .15, .8), 3)
    pz <- c(.5, .3, .2)
  }
  z <- sample(K, n, TRUE, pz)
  zh <- vapply(z, function(k) sample(K, 1, prob = Pi[, k]), 0L)
  x1 <- rnorm(n)
  eta <- c(0, .8, -.5)[z] + .2 + .3 * x1
  y <- switch(fam, poisson = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta)),
              gaussian = rnorm(n, eta, .7))
  list(d = data.frame(y = y, z = zh - 1L, x1 = x1), Pi = Pi,
       pz = if (K == 2) pz[2] else pz)
}

test_that("the sandwich of cs_akn, ec and il is vcov() (known probabilities)", {
  skip_if_not_installed("sandwich")
  for (K in 2:3) for (fam in c("poisson", "binomial", "gaussian")) {
    s <- .sw_sim(600, fam, K)
    for (m in c("cs_akn", "ec", "il")) {
      lab <- paste(K, fam, m)
      fit <- mcglm(y ~ mc(z, s$Pi) + x1, s$d, fam, method = c("naive", m),
                   pi_z = s$pz)
      expect_no_message(ef <- sandwich::estfun(fit))
      expect_identical(dim(ef), c(nrow(s$d), fit$p), info = lab)
      expect_identical(colnames(ef), names(coef(fit)), info = lab)
      # the rows sum to zero at the estimate
      expect_lt(max(abs(colSums(ef))), 1e-5 * nrow(s$d))
      B <- sandwich::bread(fit)
      V <- B %*% (crossprod(ef) / nrow(s$d)) %*% t(B) / nrow(s$d)
      expect_equal(V, vcov(fit), tolerance = 1e-8, ignore_attr = TRUE,
                   info = lab)
      expect_equal(sandwich::sandwich(fit), vcov(fit), tolerance = 1e-8,
                   ignore_attr = TRUE, info = lab)
    }
  }
})

test_that("frequency weights: estfun() rows carry the weights", {
  skip_if_not_installed("sandwich")
  s <- .sw_sim(500, "poisson", 2, seed = 3)
  w <- rep(1:3, length.out = nrow(s$d))
  for (m in c("cs_akn", "ec")) {
    fit <- mcglm(y ~ mc(z, s$Pi) + x1, s$d, "poisson", method = c("naive", m),
                 pi_z = s$pz, weights = w)
    ef <- sandwich::estfun(fit)
    B <- sandwich::bread(fit)
    expect_lt(max(abs(colSums(ef))), 1e-5 * sum(w))
    # vcov() reads the weights as frequencies: sum of w * phi phi'
    V <- B %*% crossprod(ef / sqrt(w)) %*% t(B) / nrow(s$d)^2
    expect_equal(V, vcov(fit), tolerance = 1e-8, ignore_attr = TRUE,
                 info = m)
  }
})

test_that("per-observation probabilities: cs_akn and il have estimating functions", {
  skip_if_not_installed("sandwich")
  s <- .sw_sim(600, "poisson", 2, seed = 5)
  n <- nrow(s$d)
  p01 <- plogis(-2.2 + .3 * s$d$x1)
  p10 <- plogis(-1.8 - .2 * s$d$x1)
  for (m in c("cs_akn", "il")) {
    fit <- mcglm(y ~ mc(z) + x1, s$d, "poisson", method = c("naive", m),
                 p01 = p01, p10 = p10, pi_z = .4)
    expect_equal(sandwich::sandwich(fit), vcov(fit), tolerance = 1e-8,
                 ignore_attr = TRUE, info = m)
  }
})

test_that("fixed-weight onestep: the likelihood scores at its estimate", {
  skip_if_not_installed("sandwich")
  skip_if_not_installed("RTMB")
  for (fam in c("poisson", "gaussian")) {
    s <- .sw_sim(800, fam, 2, seed = 7)
    fit <- mcglm(y ~ mc(z, s$Pi) + x1, s$d, fam, method = c("il", "onestep"),
                 pi_z = s$pz)
    expect_true(fit$fix_omega)
    expect_no_message(ef <- sandwich::estfun(fit))
    expect_identical(ef, sandwich::estfun(fit, method = "onestep"))
    # the robust sandwich of the maximum likelihood estimate: that of il
    # (same estimator), close to the inverse Hessian that vcov() reports
    expect_equal(sandwich::sandwich(fit), vcov(fit, method = "il"),
                 tolerance = 1e-4, ignore_attr = TRUE, info = fam)
    expect_equal(sqrt(diag(sandwich::sandwich(fit))),
                 sqrt(diag(vcov(fit))), tolerance = 0.15, ignore_attr = TRUE,
                 info = fam)
  }
  # free weights: no per-row scores; the fallback is named, or an error
  s <- .sw_sim(800, "poisson", 2, seed = 7)
  free <- suppressMessages(mcglm(y ~ mc(z, s$Pi) + x1, s$d, "poisson",
                method = c("cs", "onestep"), pi_z = s$pz, fix_omega = FALSE))
  expect_message(sandwich::estfun(free), "'onestep'.*those of 'cs'")
  expect_error(sandwich::bread(free, method = "onestep"),
               "not available for method 'onestep'.*free mixture weights")
  het <- mcglm(y ~ mc(z, s$Pi) + x1, .sw_sim(800, "gaussian", 2)$d,
               "gaussian", method = "onestep", pi_z = s$pz,
               homoskedastic = FALSE)
  expect_error(sandwich::estfun(het), "none was fitted")
})

test_that("a method that was not fitted, or has no estimates, is an error", {
  skip_if_not_installed("sandwich")
  s <- .sw_sim(300, "poisson", 2)
  fit <- mcglm(y ~ mc(z, s$Pi) + x1, s$d, "poisson",
               method = c("naive", "ec"), pi_z = s$pz)
  expect_error(sandwich::estfun(fit, method = "cs_akn"), "was not fit")
  expect_error(sandwich::estfun(fit, method = "nonsense"))
})

test_that("a numerically singular Jacobian of one-step bcm is not returned", {
  set.seed(1)
  n <- 400
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .8), rbinom(n, 1, .1))
  d <- data.frame(y = 1 + z + rnorm(n), zh = zh)
  ph <- mean(zh)
  # with these probabilities I + M is singular up to rounding: solve() does
  # not stop and the step was of the order of 1e14
  pz <- (ph - .1) * (1 - ph) / (.9 * ph - .1 * (1 - ph))
  expect_warning(
    fit <- mcglm(y ~ mc(zh), d, "gaussian", method = c("naive", "bca", "bcm"),
                 p01 = .1, p10 = .9, pi_z = pz),
    "correction of 'bcm' is not finite")
  expect_true(all(is.na(coef(fit, "bcm"))))
  expect_true(all(is.na(vcov(fit, method = "bcm"))))
  expect_true(all(is.finite(coef(fit, "bca"))))
  expect_error(
    mcglm(y ~ mc(zh), d, "gaussian", method = c("naive", "bcm"), p01 = .1,
          p10 = .9, pi_z = pz, mc_control = control_mc(on_no_root = "error")),
    "correction of 'bcm' is not finite")
  # a badly scaled covariate does not trip the guard
  set.seed(2)
  d2 <- data.frame(y = rpois(n, exp(.2 + .5 * z)), zh = zh,
                   big = rnorm(n, 5e5, 1e5))
  ok <- expect_no_warning(
    mcglm(y ~ mc(zh) + I(big / 1e5), d2, "poisson", method = "bcm",
          p01 = .1, p10 = .2, pi_z = .4))
  big <- expect_no_warning(
    mcglm(y ~ mc(zh) + big, d2, "poisson", method = "bcm", p01 = .1,
          p10 = .2, pi_z = .4))
  expect_equal(coef(big)[["gamma"]], coef(ok)[["gamma"]], tolerance = 1e-5)
})
