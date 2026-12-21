# Bug fixes for 0.8.1, one block per issue.

test_that("the covariate-prevalence EM honours em_maxit and em_tol (#48)", {
  set.seed(11)
  n <- 4000
  x <- factor(sample(c("a", "b", "c"), n, TRUE))
  x2 <- rbinom(n, 1, .5)
  pz <- cbind(1, ifelse(x == "b", 1.5, ifelse(x == "c", 0.4, 1)), 0.6 + x2)
  z <- apply(pz, 1, function(p) sample(0:2, 1, prob = p))
  Pi <- matrix(c(.85, .10, .05, .08, .80, .12, .04, .10, .86), 3)
  zh <- sapply(z, function(k) sample(0:2, 1, prob = Pi[, k + 1]))
  iv <- sample(n, 400)
  d <- data.frame(x, x2)
  val <- validation_sample(z[iv], z_hat = zh[iv], data = d[iv, ])
  fit <- function(...)
    estimate_mc(val, z_hat = zh, data = d, prevalence_formula = ~ x + x2,
                control = control_mc(prevalence = "em", ...))
  e1 <- fit()
  expect_true(e1$prevalence$em$converged)
  # 0.8.0 capped the EM at 300 iterations and ignored em_tol
  e2 <- fit(em_maxit = 2)
  expect_identical(e2$prevalence$em$iterations, 2L)
  expect_false(e2$prevalence$em$converged)
  e3 <- fit(em_tol = 1e-4)
  expect_lt(e3$prevalence$em$iterations, e1$prevalence$em$iterations)
  # the EM is a warm start: the joint solve ends at the same estimate
  expect_equal(e2$eta, e1$eta, tolerance = 1e-8)
  expect_equal(e3$eta, e1$eta, tolerance = 1e-8)
})

test_that("MC-SIMEX names the mc() dummies by variable and level (#1)", {
  set.seed(2)
  n <- 400
  z <- rbinom(n, 1, 0.4)
  zh <- ifelse(runif(n) < 0.9, z, 1 - z)
  df <- data.frame(y = 0.5 + z + rnorm(n), z = factor(zh), x = rnorm(n))
  Pi <- matrix(c(0.9, 0.1, 0.1, 0.9), 2)
  fit <- simex(y ~ mc(z, Pi) + x, data = df, B = 5, jackknife = FALSE,
               seed = 1)
  # 0.8.0 named the dummy "1"
  expect_identical(names(coef(fit)), c("z1", "(Intercept)", "x"))
  expect_identical(colnames(fit$SIMEX.estimates),
                   c("z1", "(Intercept)", "x"))
  # the same convention as glm() and as several mc() terms
  expect_identical(names(coef(fit))[1L],
                   colnames(model.matrix(~ z, df))[2L])
})

test_that("cs_akn flags a near-singular Q and stops on a singular one (#9)", {
  set.seed(9)
  n <- 600
  z <- sample(0:2, n, TRUE)
  x <- rnorm(n)
  # columns 2 and 3 nearly equal: kappa(Q) is about 104 (kappa_max = 100)
  Pi3 <- matrix(c(0.8, 0.1, 0.1, 0.3, 0.4, 0.3, 0.3, 0.395, 0.305), 3L)
  zh <- sapply(z, function(k) sample(0:2, 1, prob = Pi3[, k + 1]))
  d <- data.frame(y = c(0, 1, -1)[z + 1] + 0.5 * x + rnorm(n), x = x,
                  zh = factor(zh, 0:2))
  # pi_z is given: cs_akn does not use the prevalence
  fit <- function(Pi, on_ill = "warn")
    mcglm(y ~ mc(zh, Pi) + x, data = d, family = "gaussian",
          method = "cs_akn", pi_z = rep(1 / 3, 3),
          mc_control = control_mc(on_ill = on_ill))
  expect_warning(fit(Pi3), "cs_akn: the condition number of Q is 104")
  expect_error(fit(Pi3, "error"), "condition number of Q .* unstable")
  expect_silent(f <- fit(Pi3, "none"))
  expect_true(all(is.finite(coef(f, method = "cs_akn"))))
  # columns 2 and 3 equal: Q is singular and the surrogate is not identified
  Pis <- matrix(c(0.8, 0.1, 0.1, 0.3, 0.4, 0.3, 0.3, 0.4, 0.3), 3L)
  expect_error(fit(Pis, "none"), "Q matrix .* is singular")
})

test_that("simex() repairs a numeric Pi without valid fractional powers (#18)", {
  set.seed(18)
  K <- 10
  Pi <- matrix(0.02, K, K)
  diag(Pi) <- 0.82
  # an estimate from 100 audited units per class has no valid powers
  cnt <- sapply(seq_len(K), function(l) rmultinom(1, 100, Pi[, l]))
  Ph <- sweep(cnt, 2, colSums(cnt), "/")
  expect_false(check.mc.matrix(list(Ph)))
  n <- 3000
  z <- sample(0:(K - 1), n, TRUE)
  zh <- sapply(z, function(k) sample(0:(K - 1), 1, prob = Pi[, k + 1]))
  df <- data.frame(y = rpois(n, exp(0.2 + 0.1 * (z %% 3))),
                   z = factor(zh, 0:(K - 1)))
  fit <- function(P, ...)
    simex(y ~ mc(z, P), family = poisson(), data = df, B = 3,
          jackknife = FALSE, seed = 1, ...)
  # 0.8.0: "Powered misclassification matrix contains negative probabilities"
  expect_warning(f1 <- fit(Ph, method = "standard"),
                 "no valid fractional powers .* build.mc.matrix\\(\\)")
  expect_silent(f2 <- fit(build.mc.matrix(Ph), method = "standard"))
  expect_equal(coef(f1), coef(f2))
  # no powers are taken by the improved method with lambda = 0
  expect_no_warning(simex(y ~ mc(z, Ph), data = df, method = "improved",
                          lambda = 0, jackknife = FALSE))
})

test_that("the no-root message names the noise of an estimated Pi (#44)", {
  rt <- structure(data.frame(class = c("0", "1"), mean = c(0.3, -0.01),
                             se = c(0.01, 0.02),
                             status = c("inside", "boundary")),
                  range = c(0, 1), estimated = TRUE)
  msg <- .mc_range_message(rt)
  expect_match(msg, "may be at or near the bound")
  expect_match(msg, "or of the estimated Pi")
  expect_no_match(msg, "probably at the bound")
  attr(rt, "estimated") <- FALSE
  expect_no_match(.mc_range_message(rt), "estimated Pi")
})
