# The C++ IRLS used by the simulated refits. It used to start Poisson and
# binomial fits by writing log(mean(y)) / logit(mean(y)) into the first
# coefficient, which is an intercept in me() designs but a dummy of the
# misclassified covariate in mc() designs, and it had neither a deviance
# check nor step-halving. Poisson MC-SIMEX then returned diverged
# coefficients without a warning once the mean count passed about 25.

.irls_mc_data <- function(b0, n = 1500, seed = 1) {
  set.seed(seed)
  z <- rbinom(n, 1, 0.4)
  x <- rnorm(n)
  zs <- ifelse(z == 1, rbinom(n, 1, 0.85), rbinom(n, 1, 0.1))
  list(y = rpois(n, exp(b0 + 0.5 * z + 0.3 * x)), zs = zs, x = x, n = n)
}
.glm_ref <- function(X, y, family, weights = NULL) {
  unname(suppressWarnings(stats::glm.fit(
    X, y, weights = weights, family = family,
    control = stats::glm.control(epsilon = 1e-12, maxit = 100)))$coefficients)
}
Pi_irls <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)

test_that("C++ IRLS equals glm.fit on mc() designs for small and large Poisson means", {
  for (b0 in c(1, 3, 4, 6)) {
    d <- .irls_mc_data(b0)
    ref <- .glm_ref(cbind(d$zs, 1, d$x), d$y, stats::poisson())
    # lambda = 0: the "resampled" design is the observed one
    cpp <- mismeasured:::mcsimex_sim_cpp(d$y, as.integer(d$zs), cbind(1, d$x),
                                         Pi_irls, 2L, 2L, 0, 1L,
                                         rep(1, d$n), 1L)
    expect_equal(as.numeric(cpp), ref, tolerance = 1e-6,
                 info = paste("intercept", b0))
  }
})

test_that("C++ IRLS equals glm.fit with weights, grouped binomial and me() designs", {
  d <- .irls_mc_data(5, seed = 2)
  X <- cbind(d$zs, 1, d$x)
  w <- runif(d$n, 0.5, 3)
  expect_equal(
    as.numeric(mismeasured:::mcsimex_sim_cpp(d$y, as.integer(d$zs),
                                             cbind(1, d$x), Pi_irls, 2L, 2L,
                                             0, 1L, w, 1L)),
    .glm_ref(X, d$y, stats::poisson(), w), tolerance = 1e-6)

  m <- sample(1:20, d$n, TRUE)
  s <- rbinom(d$n, m, plogis(-2 + 3 * d$zs + d$x))
  expect_equal(
    as.numeric(mismeasured:::mcsimex_sim_cpp(s / m, as.integer(d$zs),
                                             cbind(1, d$x), Pi_irls, 2L, 3L,
                                             0, 1L, as.numeric(m), 1L)),
    .glm_ref(X, s / m, stats::binomial(), m), tolerance = 1e-6)

  # continuous path: lambda = 0 adds no noise
  Xc <- cbind(1, d$x)
  fit <- mismeasured:::simex_sim_cpp(d$y, Xc, 1L, matrix(0.3, d$n, 1), 2L, 0,
                                     1L, rep(1, d$n), 1L)
  expect_equal(as.numeric(fit$theta), .glm_ref(Xc, d$y, stats::poisson()),
               tolerance = 1e-6)
})

test_that("Poisson MC-SIMEX is sane at large counts and does not warn", {
  d <- .irls_mc_data(4, n = 3000)   # mean count about 70
  df <- data.frame(y = d$y, zs = factor(d$zs), x = d$x)
  expect_no_warning(
    fit <- simex(y ~ mc(zs, Pi_irls) + x, family = poisson(), data = df,
                 method = "standard", B = 20)
  )
  # truth (dummy, intercept, x) = (0.5, 4, 0.3); the old solver returned
  # about (68, -63, -0.6)
  expect_lt(max(abs(coef(fit) - c(0.5, 4, 0.3))), 0.05)
  # every simulated refit is a proper fit: attenuated towards 0, never wild
  expect_true(all(abs(fit$SIMEX.estimates[, 1]) < 0.6))
})

test_that("a refit that cannot converge is reported", {
  d <- .irls_mc_data(1, n = 50)
  y <- d$y
  y[1] <- NaN
  expect_warning(
    mismeasured:::mcsimex_sim_cpp(y, as.integer(d$zs), cbind(1, d$x), Pi_irls,
                                  2L, 2L, 0.5, 2L, rep(1, d$n), 1L),
    "did not converge in 2 of 2"
  )
})
