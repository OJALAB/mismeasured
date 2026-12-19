# --------------------------------------------------------------------------
# Frequency weights in simex(): whole-number weights give the fit of the
# expanded data (each unit needs its own simulated error), fractional
# weights use the degrees of freedom and simulation scale of the expanded
# data.
# --------------------------------------------------------------------------

.fw_data <- function(n = 200, seed = 21) {
  set.seed(seed)
  x <- rnorm(n)
  u <- rnorm(n)
  z <- rbinom(n, 1, 0.4)
  zs <- ifelse(z == 1, rbinom(n, 1, 0.8), rbinom(n, 1, 0.1))
  d <- data.frame(y = 1 + 2 * x + 0.5 * u + rnorm(n),
                  y2 = 1 + 1.5 * z + 0.5 * u + rnorm(n),
                  yp = rpois(n, exp(0.2 + 0.4 * x)),
                  w = x + rnorm(n, sd = 0.5), u = u, z = factor(zs),
                  sd = runif(n, 0.3, 0.6), fw = sample(1:4, n, TRUE))
  list(d = d, long = d[rep(seq_len(n), d$fw), ],
       Pi = matrix(c(0.9, 0.1, 0.2, 0.8), 2, 2))
}

test_that("whole-number weights equal the expanded data: me()", {
  s <- .fw_data()
  a <- simex(y ~ me(w, 0.5) + u, data = s$d, weights = s$d$fw, B = 20)
  b <- simex(y ~ me(w, 0.5) + u, data = s$long, B = 20)
  expect_identical(coef(a), coef(b))
  expect_identical(vcov(a), vcov(b))
  # one fitted value and residual per data row; nobs is the sum of weights
  expect_length(fitted(a), nrow(s$d))
  expect_length(residuals(a), nrow(s$d))
  expect_equal(unname(fitted(a)), unname(fitted(b)[a$expanded$first]))
  expect_equal(nobs(a), sum(s$d$fw))
  expect_identical(nrow(a$data), nrow(s$d))
  expect_equal(unname(predict(a)), unname(predict(a, newdata = s$d)))
  # a non-gaussian family and a per-row error sd
  ap <- simex(yp ~ me(w, sd), family = poisson(), data = s$d,
              weights = s$d$fw, B = 20)
  bp <- simex(yp ~ me(w, sd), family = poisson(), data = s$long, B = 20)
  expect_identical(coef(ap), coef(bp))
  expect_identical(vcov(ap), vcov(bp))
})

test_that("whole-number weights equal the expanded data: standard MC-SIMEX", {
  s <- .fw_data()
  Pi <- s$Pi
  a <- simex(y2 ~ mc(z, Pi) + u, data = s$d, weights = s$d$fw,
             method = "standard", B = 20)
  b <- simex(y2 ~ mc(z, Pi) + u, data = s$long, method = "standard", B = 20)
  expect_identical(coef(a), coef(b))
  expect_identical(vcov(a), vcov(b))
  expect_length(fitted(a), nrow(s$d))
  expect_equal(nobs(a), sum(s$d$fw))
  # refit() keeps the equivalence and the one-value-per-row convention
  ra <- refit(a, extrapolation = "linear")
  rb <- refit(b, extrapolation = "linear")
  expect_identical(coef(ra), coef(rb))
  expect_identical(vcov(ra), vcov(rb))
  expect_length(fitted(ra), nrow(s$d))
  # the improved method needs no expansion and agrees too
  ia <- simex(y2 ~ mc(z, Pi) + u, data = s$d, weights = s$d$fw)
  ib <- simex(y2 ~ mc(z, Pi) + u, data = s$long)
  expect_equal(coef(ia), coef(ib))
  expect_equal(vcov(ia), vcov(ib))
  expect_null(ia$expanded)
  expect_equal(nobs(ia), sum(s$d$fw))
})

test_that("weights left to the weighted algorithm use the expanded scale", {
  s <- .fw_data()
  wf <- s$d$fw + 0.25
  a <- simex(y ~ me(w, 0.5) + u, data = s$d, weights = wf, B = 20)
  expect_null(a$expanded)
  expect_equal(nobs(a), sum(wf))
  # gaussian dispersion on sum(w) - p degrees of freedom
  g <- glm(y ~ w + u, data = s$d, weights = wf)
  expect_equal(unname(a$vcov.naive),
               unname(vcov(g) * (nrow(s$d) - 3) / (sum(wf) - 3)))
  expect_equal(mismeasured:::.simex_sim_scale(wf), sum(wf) / sum(wf^2))
  expect_equal(mismeasured:::.simex_sim_scale(NULL), 1)
  expect_equal(mismeasured:::.simex_sim_scale(rep(1, 5)), 1)
  # the C++ model covariance uses the same degrees of freedom
  X <- cbind(1, s$d$w, s$d$u)
  one <- mismeasured:::simex_sim_cpp(s$d$y, X, 1L,
                                     matrix(0, nrow(s$d), 1), 1L, 0, 1L,
                                     wf, 1L)
  expect_equal(matrix(one$vcov_model[1, ], 3, 3), unname(a$vcov.naive),
               tolerance = 1e-8)
  # whole-number weights above the row limit also use it, with a warning
  old <- options(mismeasured.simex_max_rows = 100)
  on.exit(options(old))
  expect_warning(
    b <- simex(y ~ me(w, 0.5) + u, data = s$d, weights = s$d$fw, B = 20),
    "simex_max_rows")
  expect_null(b$expanded)
})

test_that("fractional weights give standard errors close to the expanded data", {
  skip_on_cran()
  s <- .fw_data(n = 500, seed = 5)
  Pi <- s$Pi
  wf <- s$d$fw + 0.001
  a <- simex(y ~ me(w, 0.5) + u, data = s$d, weights = wf, B = 600)
  b <- simex(y ~ me(w, 0.5) + u, data = s$long, B = 600)
  r <- sqrt(diag(vcov(a)) / diag(vcov(b)))
  expect_true(all(r > 0.85 & r < 1.15))
  a2 <- simex(y2 ~ mc(z, Pi) + u, data = s$d, weights = wf,
              method = "standard", B = 600)
  b2 <- simex(y2 ~ mc(z, Pi) + u, data = s$long, method = "standard",
              B = 600)
  r2 <- sqrt(diag(vcov(a2)) / diag(vcov(b2)))
  expect_true(all(r2 > 0.85 & r2 < 1.15))
})

test_that("a per-row me() sd follows rows dropped for missing values", {
  s <- .fw_data()
  d <- s$d
  d$u[c(3, 17)] <- NA
  expect_warning(a <- simex(y ~ me(w, sd) + u, data = d, B = 10), "dropped")
  b <- simex(y ~ me(w, sd) + u, data = d[-c(3, 17), ], B = 10)
  expect_identical(coef(a), coef(b))
})
