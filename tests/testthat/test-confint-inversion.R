# Confidence intervals that keep the class means in the range of the outcome
# (confint(type = "inversion")), percentile intervals and the Wald warning
# for an ill-conditioned Pi.

# Counts N / K * Pi[j, l] in every cell, a share mu[l] of them with y = 1;
# shift < 0 moves events of true class 1 to y = 0 (pushes its implied mean
# below 0).
.ci_data <- function(mu, shift = 0, N = 6000) {
  K <- length(mu)
  Pi <- matrix(0.08 / (K - 1), K, K)
  diag(Pi) <- 0.92
  rows <- list()
  for (l in 1:K) for (j in 1:K) {
    n <- round(N / K * Pi[j, l])
    k <- round(n * mu[l])
    rows[[length(rows) + 1L]] <- data.frame(z = j - 1, y = rep(1:0, c(k, n - k)))
  }
  d <- do.call(rbind, rows)
  if (shift != 0) {
    i <- which(d$z == 1 & d$y == 1)
    d$y[i[seq_len(round(-shift * sum(d$z == 1)))]] <- 0
  }
  d$z <- factor(d$z, levels = 0:(K - 1))
  list(d = d, Pi = Pi)
}

test_that("a bounded refit gets intervals by test inversion", {
  g <- .ci_data(c(0.3, 0.01, 0.6), shift = -0.012)
  Pi <- g$Pi
  f <- suppressWarnings(mcglm(
    y ~ mc(z, Pi), data = g$d, family = binomial(), method = "sub",
    mc_control = control_mc(on_ill = "none", on_no_root = "bound")))
  b <- f$bound$sub
  expect_true(b$mu_free[2L] < 0)
  ci <- confint(f, method = "sub")
  expect_identical(attr(ci, "type"), "inversion")
  cm <- attr(ci, "class_means")
  z <- stats::qnorm(0.975)
  se <- sqrt(diag(b$vcov_free))
  # class means: the Wald interval of the unconstrained mean cut to [0, 1]
  expect_equal(unname(cm[, 1L]), pmax(b$mu_free - z * se, 0))
  expect_equal(unname(cm[, 2L]), pmin(b$mu_free + z * se, 1))
  # the class at 0 has no lower limit; the intercept maps class 0's interval
  expect_identical(ci["gamma_1", 1L], -Inf)
  expect_true(is.finite(ci["gamma_1", 2L]))
  expect_equal(unname(ci["(Intercept)", ]), stats::qlogis(unname(cm[1L, ])))
  expect_output(print(summary(f)), "confint\\(\\) inverts a test")
})

test_that("the coefficient interval is the image of the Wald region", {
  mu <- c(0.30, 0.004, 0.6)
  V <- matrix(c(1.2e-4, 1e-5, 0, 1e-5, 9e-6, 0, 0, 0, 1.5e-4), 3L)
  r <- .mc_inversion_ci(mu, V, binomial())
  # brute force over a fine grid of (mu_0, mu_1) in the 1-df region
  crit <- stats::qchisq(0.95, 1)
  Vi <- solve(V[1:2, 1:2])
  u0 <- seq(mu[1] - 0.04, mu[1] + 0.04, length.out = 801)
  u1 <- seq(1e-7, mu[2] + 0.01, length.out = 801)
  gr <- expand.grid(u0 = u0, u1 = u1)
  d0 <- gr$u0 - mu[1]
  d1 <- gr$u1 - mu[2]
  inside <- (Vi[1, 1] * d0^2 + 2 * Vi[1, 2] * d0 * d1 + Vi[2, 2] * d1^2) <= crit
  f <- stats::qlogis(gr$u1[inside]) - stats::qlogis(gr$u0[inside])
  expect_equal(r$coef[1L, 2L], max(f), tolerance = 2e-3)
  # mu_1 = 0 is inside the region: no lower limit
  expect_identical(r$coef[1L, 1L], -Inf)
  # a region that misses the range gives NA
  r2 <- .mc_inversion_ci(c(0.3, -0.05, 0.6), V, binomial())
  expect_true(all(is.na(r2$coef[1L, ])))
  expect_true(all(is.na(r2$means[2L, ])))
  expect_true(all(is.finite(r2$coef[2:3, ])))
})

test_that("far from a bound inversion agrees with Wald", {
  g <- .ci_data(c(0.3, 0.2, 0.6))
  Pi <- g$Pi
  f <- mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(),
             method = c("sub", "cs"), mc_control = control_mc(on_ill = "none"))
  for (m in c("sub", "cs")) {
    ci <- confint(f, method = m)
    cw <- confint(f, method = m, type = "wald")
    expect_identical(attr(ci, "type"), "inversion")
    expect_null(attr(cw, "type"))
    expect_lt(max(abs(ci - cw)), 0.01)
  }
  expect_equal(confint(f, method = "sub", parm = "gamma_2"),
               confint(f, method = "sub")["gamma_2", , drop = FALSE],
               ignore_attr = TRUE)
})

test_that("intervals are NA with a warning when Pi does not fit the study", {
  g <- .ci_data(c(0.3, 0.01, 0.6), shift = -0.02)
  Pi <- g$Pi
  f <- suppressWarnings(mcglm(
    y ~ mc(z, Pi), data = g$d, family = binomial(), method = "cs",
    mc_control = control_mc(on_ill = "none", on_no_root = "bound")))
  expect_warning(ci <- confint(f, method = "cs"),
                 "No mean of class '1' in the range")
  expect_true(all(is.na(ci["gamma_1", ])))
  expect_true(all(is.finite(ci[c("gamma_2", "(Intercept)"), ])))
})

test_that("inversion needs the mc() term alone; Wald otherwise", {
  g <- .ci_data(c(0.3, 0.2, 0.6))
  g$d$x1 <- seq(-1, 1, length.out = nrow(g$d))
  Pi <- g$Pi
  # a class mean below 0: ec runs to the boundary and says so
  expect_warning(
    f <- mcglm(y ~ mc(z, Pi) + x1, data = g$d, family = binomial(),
               method = c("sub", "ec"), mc_control = control_mc(on_ill = "none")),
    "boundary of the parameter space")
  expect_identical(f$convergence$ec$status, "boundary")
  expect_null(attr(confint(f, method = "sub"), "type"))
  expect_error(confint(f, method = "sub", type = "inversion"),
               "only covariate is the mc\\(\\) term")
  expect_error(confint(f, method = "ec", type = "inversion"),
               "'sub', 'cs' and 'cs_akn' only")
  expect_error(confint(f, method = "sub", type = "percentile"),
               "needs bootstrap replicates")
})

test_that("an external audit widens the intervals of the unconstrained means", {
  g <- .ci_data(c(0.3, 0.01, 0.6), shift = -0.012)
  aud <- do.call(rbind, lapply(1:3, function(l) do.call(rbind, lapply(1:3,
    function(j) data.frame(z = rep(l - 1, round(500 * g$Pi[j, l])),
                           z_hat = j - 1)))))
  val <- validation_sample(aud$z, z_hat = aud$z_hat)
  fit <- function(v) suppressWarnings(mcglm(
    y ~ mc(z), data = g$d, family = binomial(), method = "sub",
    validation = val, mc_control = control_mc(on_ill = "none",
                                              on_no_root = "bound",
                                              variance = v)))
  fd <- fit("delta")
  fc <- fit("conditional")
  expect_equal(fd$bound$sub$mu_free, fc$bound$sub$mu_free)
  expect_true(all(diag(fd$bound$sub$vcov_free) > diag(fc$bound$sub$vcov_free)))
  cd <- confint(fd, method = "sub")
  cc <- confint(fc, method = "sub")
  expect_gt(cd["gamma_1", 2L], cc["gamma_1", 2L])
})

test_that("percentile intervals use the bootstrap replicates", {
  skip_on_cran()
  g <- .ci_data(c(0.3, 0.2, 0.6), N = 3000)
  aud <- do.call(rbind, lapply(1:3, function(l) do.call(rbind, lapply(1:3,
    function(j) data.frame(z = rep(l - 1, round(300 * g$Pi[j, l])),
                           z_hat = j - 1)))))
  val <- validation_sample(aud$z, z_hat = aud$z_hat)
  f <- suppressWarnings(mcglm(
    y ~ mc(z), data = g$d, family = binomial(), method = "sub",
    validation = val,
    mc_control = control_mc(on_ill = "none", variance = "bootstrap", B = 30,
                            seed = 3)))
  R <- f$replicates$coefficients$sub
  expect_warning(ci <- confint(f, method = "sub", type = "percentile"),
                 "30 bootstrap replicates")
  expect_identical(attr(ci, "type"), "percentile")
  expect_equal(unname(ci[, 1L]),
               unname(apply(R, 2, stats::quantile, 0.025, na.rm = TRUE)))
  expect_equal(unname(ci[, 2L]),
               unname(apply(R, 2, stats::quantile, 0.975, na.rm = TRUE)))
})

test_that("an ill-conditioned Pi points to bootstrap percentile intervals", {
  set.seed(4)
  z <- rbinom(300, 1, 0.4)
  zh <- ifelse(runif(300) < 0.9, z, 1 - z)
  est <- estimate_mc(validation_sample(z, z_hat = zh))
  dg <- diagnose_mc(est, kappa_max = 1)
  expect_true(any(grepl("confint\\(type = \"percentile\"\\)", dg$problems)))
})
