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
