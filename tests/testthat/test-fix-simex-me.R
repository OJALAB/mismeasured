# me(type = "berkson") and me(mean = ).

test_that("Berkson data: the naive linear fit is consistent, classical SIMEX is not, and type = 'berkson' stops", {
  set.seed(1)
  n <- 20000
  w <- rnorm(n)                       # assigned value
  x <- w + rnorm(n, sd = 0.5)         # truth, Berkson error
  df <- data.frame(y = 1 + 2 * x + rnorm(n, sd = 0.5), x = w)

  expect_lt(abs(coef(lm(y ~ x, data = df))[["x"]] - 2), 0.03)
  # what the old type = "berkson" returned (noise with the sign flipped has
  # the same distribution): slope(lambda) = 2 / (1 + 0.25 lambda)
  classical <- simex(y ~ me(x, 0.5), data = df, B = 20)
  expect_gt(coef(classical)[["x"]], 2.3)

  expect_error(simex(y ~ me(x, 0.5, type = "berkson"), data = df, B = 20),
               "berkson.*not supported")
  expect_error(simex(y ~ me(x, 0.5, type = "berkson"), data = df,
                     family = poisson()),
               "cannot correct Berkson error")
  # the constructor keeps accepting the value (the error comes from simex())
  expect_s3_class(me(x, 0.5, type = "berkson"), "me_term")
})

test_that("me(mean = m) equals SIMEX on the variable with the mean removed", {
  set.seed(3)
  n <- 4000
  xt <- rnorm(n)
  xo <- xt + rnorm(n, mean = 0.3, sd = 0.5)
  df <- data.frame(y = 1 + 2 * xt + rnorm(n, sd = 0.5), x = xo, xs = xo - 0.3)

  f_mean <- simex(y ~ me(x, 0.5, mean = 0.3), data = df, B = 30)
  f_pre <- simex(y ~ me(xs, 0.5), data = df, B = 30)
  f_ign <- simex(y ~ me(x, 0.5), data = df, B = 30)

  expect_equal(unname(coef(f_mean)), unname(coef(f_pre)), tolerance = 1e-8)
  expect_equal(unname(vcov(f_mean)), unname(vcov(f_pre)), tolerance = 1e-8)
  # truth: intercept 1, slope 2. Ignoring the mean shifts the intercept by
  # about slope * mean = 0.6; the old mean handling left about +0.1.
  expect_lt(abs(coef(f_mean)[["(Intercept)"]] - 1), 0.05)
  expect_gt(abs(coef(f_ign)[["(Intercept)"]] - 1), 0.4)
  expect_equal(coef(f_mean)[["x"]], coef(f_ign)[["x"]], tolerance = 1e-8)

  # predictions take the observed (shifted) variable
  expect_equal(unname(predict(f_mean, newdata = df[1:6, ])),
               unname(fitted(f_mean)[1:6]))
  expect_equal(unname(predict(f_mean, newdata = df[1:6, ])),
               unname(predict(f_pre, newdata = df[1:6, ])), tolerance = 1e-8)
})

test_that("me(mean = m) is right in a non-linear model as well", {
  skip_on_cran()
  set.seed(4)
  n <- 20000
  xt <- rnorm(n)
  df <- data.frame(y = rpois(n, exp(0.2 + 0.4 * xt)),
                   x = xt + rnorm(n, mean = -0.5, sd = 0.4))
  fit <- simex(y ~ me(x, 0.4, mean = -0.5), family = poisson(), data = df,
               B = 30)
  expect_lt(max(abs(coef(fit) - c(0.2, 0.4))), 0.05)
})
