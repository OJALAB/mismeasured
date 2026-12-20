# --------------------------------------------------------------------------
# One-step: a supplied Pi is used (fixed weights) unless free weights are
# asked for, and free weights with a 0/1 response warn.
# estfun()/bread(): the default method is the one coef()/vcov() use.
# --------------------------------------------------------------------------

.os_sim <- function(n, family, seed = 1) {
  set.seed(seed)
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .85), rbinom(n, 1, .1))
  x1 <- rnorm(n)
  eta <- 0.8 * z - 0.5 + 0.7 * x1
  y <- if (family == "binomial") rbinom(n, 1, plogis(eta)) else
    rpois(n, exp(eta))
  data.frame(y = y, z = zh, x1 = x1)
}
.os_Pi <- matrix(c(.9, .1, .15, .85), 2, 2)

test_that("onestep uses a supplied Pi by default (fixed weights, equal to il)", {
  skip_if_not_installed("RTMB")
  d <- .os_sim(1500, "binomial")
  expect_null(formals(mcglm)$fix_omega)
  fit <- expect_no_warning(
    mcglm(y ~ mc(z, .os_Pi) + x1, d, "binomial", method = c("il", "onestep")))
  expect_true(fit$fix_omega)
  expect_equal(coef(fit, "onestep"), coef(fit, "il"), tolerance = 1e-4)
  # a different Pi changes the estimate (it was ignored before)
  # (the proxies contradict this Pi: the prevalence is on the boundary and
  # the class contrast is not identified, which mcglm() reports)
  other <- suppressWarnings(
    mcglm(y ~ mc(z, matrix(c(.6, .4, .45, .55), 2, 2)) + x1, d, "binomial",
          method = "onestep"))
  expect_gt(max(abs(coef(other) - coef(fit, "onestep"))), 0.05)
})

test_that("explicit free weights say that Pi is unused and warn for 0/1 responses", {
  skip_if_not_installed("RTMB")
  d <- .os_sim(800, "binomial")
  msgs <- character()
  wrn <- character()
  fit <- withCallingHandlers(
    mcglm(y ~ mc(z, .os_Pi) + x1, d, "binomial", method = "onestep",
          fix_omega = FALSE),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      wrn <<- c(wrn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_false(fit$fix_omega)
  expect_true(any(grepl("not used", msgs)))
  expect_true(any(grepl("not identified", wrn)))
  # no probabilities: free weights, and the same warning for a 0/1 response
  expect_warning(mcglm(y ~ mc(z) + x1, d, "binomial", method = "onestep"),
                 "not identified")
  expect_error(mcglm(y ~ mc(z, .os_Pi) + x1, d, "binomial",
                     method = "onestep", fix_omega = NA),
               "fix_omega must be")
})

test_that("free weights with a count response do not warn", {
  skip_if_not_installed("RTMB")
  d <- .os_sim(1500, "poisson", seed = 2)
  fit <- expect_no_warning(mcglm(y ~ mc(z) + x1, d, "poisson",
                                 method = "onestep"))
  expect_false(fit$fix_omega)
  expect_lt(abs(coef(fit)[["gamma"]] - 0.8), 0.4)
})

test_that("estfun() and bread() default to the method of coef()", {
  skip_if_not_installed("sandwich")
  d <- .os_sim(800, "poisson", seed = 3)
  fit <- mcglm(y ~ mc(z, .os_Pi) + x1, d, "poisson",
               method = c("naive", "sub", "ec"))
  # with known probabilities the default method ec has estimating
  # functions of its own, and their sandwich is vcov()
  expect_no_message(ef <- sandwich::estfun(fit))
  expect_identical(ef, sandwich::estfun(fit, method = "ec"))
  expect_equal(sandwich::sandwich(fit), vcov(fit), ignore_attr = TRUE)
  B <- sandwich::bread(fit, method = "sub")
  S <- crossprod(sandwich::estfun(fit, method = "sub")) / nrow(d)
  expect_equal(B %*% S %*% t(B) / nrow(d), vcov(fit, method = "sub"),
               ignore_attr = TRUE)

  # with a validation sample ec has none: the last fitted method that has
  # them is used, and a message names it
  set.seed(5)
  aud <- sort(sample(nrow(d), 250))
  val <- list(z = rbinom(250, 1, ifelse(d$z[aud] == 1, .85, .1)), index = aud)
  fit_v <- suppressWarnings(mcglm(y ~ mc(z) + x1, d, "poisson",
                                  method = c("naive", "cs", "ec"),
                                  validation = val))
  expect_message(ef <- sandwich::estfun(fit_v),
                 "'ec'.*has no estimating functions.*those of 'cs'")
  expect_identical(ef, expect_no_message(sandwich::estfun(fit_v,
                                                           method = "cs")))
  expect_message(B0 <- sandwich::bread(fit_v), "those of 'cs'")
  expect_identical(B0, sandwich::bread(fit_v, method = "cs"))
  expect_error(sandwich::estfun(fit_v, method = "ec"),
               "not available for method 'ec'.*validation sample")
  fit_il <- suppressWarnings(mcglm(y ~ mc(z) + x1, d, "poisson",
                                   method = "il", validation = val))
  expect_error(sandwich::estfun(fit_il), "none was fitted")

  fit2 <- mcglm(y ~ mc(z, .os_Pi) + x1, d, "poisson",
                method = c("naive", "cs", "sub"))
  expect_no_message(B <- sandwich::bread(fit2))
  S <- sandwich::meat(fit2)
  expect_equal(B %*% S %*% t(B) / nrow(d), vcov(fit2), ignore_attr = TRUE)
})

test_that("estfun()/bread() of bca and bcm give the drifting-regime sandwich", {
  skip_if_not_installed("sandwich")
  d <- .os_sim(800, "poisson", seed = 4)
  fit <- mcglm(y ~ mc(z, .os_Pi) + x1, d, "poisson",
               method = c("naive", "bca", "bcm"), vcov_corrected = FALSE)
  for (m in c("bca", "bcm")) {
    ef <- sandwich::estfun(fit, method = m)
    expect_lt(max(abs(colSums(ef))), 1e-6)
    B <- sandwich::bread(fit, method = m)
    expect_equal(B %*% (crossprod(ef) / nrow(d)) %*% t(B) / nrow(d),
                 vcov(fit, method = m), ignore_attr = TRUE)
  }
})
