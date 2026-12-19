# --------------------------------------------------------------------------
# simex() with an estimate_mc() object: the improved method (lambda = 0)
# adds the estimation of Pi by the delta method, including the covariance
# with the main study for an internal audit.
# --------------------------------------------------------------------------

.dl_data <- function(seed = 31, n = 1500, nv = 300, design = "external",
                     pv = 0.6) {
  set.seed(seed)
  z <- rbinom(n, 1, 0.3)
  u <- rnorm(n, 0.6 * z)
  zh <- ifelse(z == 1, rbinom(n, 1, 0.8), rbinom(n, 1, 0.12))
  d <- data.frame(y = 1 + 1.5 * z + 0.5 * u + rnorm(n), z = factor(zh), u = u)
  if (design == "internal") {
    idx <- sample(n, nv)
    est <- estimate_mc(validation_sample(z = z[idx], index = idx), z_hat = zh)
  } else {
    zv <- rbinom(nv, 1, pv)
    zhv <- ifelse(zv == 1, rbinom(nv, 1, 0.8), rbinom(nv, 1, 0.12))
    est <- estimate_mc(validation_sample(zv, zhv))
  }
  list(d = d, est = est)
}

test_that("the improved method uses the delta method by default", {
  s <- .dl_data()
  est <- s$est
  fit <- simex(y ~ mc(z, est) + u, data = s$d)
  expect_identical(fit$mc.variance, "delta")
  expect_match(fit$vcov.assumption, "delta method")
  cond <- simex(y ~ mc(z, est) + u, data = s$d, mc_variance = "conditional")
  expect_equal(coef(fit), coef(cond))
  expect_equal(fit$vcov.conditional, vcov(cond))
  J <- fit$mc.jacobian
  expect_identical(dim(J), c(3L, length(est$eta)))
  # external audit: V + J V_eta J'
  expect_equal(unname(vcov(fit)),
               unname(vcov(cond) + J %*% est$vcov %*% t(J)))
  expect_true(all(diag(vcov(fit)) > diag(vcov(cond))))
  # the Jacobian is that of the coefficients as a function of Pi
  h <- 1e-4
  P <- est$Pi
  Pp <- P; Pp[2, 1] <- P[2, 1] + h; Pp[1, 1] <- P[1, 1] - h
  Pm <- P; Pm[2, 1] <- P[2, 1] - h; Pm[1, 1] <- P[1, 1] + h
  dimnames(Pp) <- dimnames(Pm) <- NULL
  fd <- (coef(simex(y ~ mc(z, Pp) + u, data = s$d)) -
           coef(simex(y ~ mc(z, Pm) + u, data = s$d))) / (2 * h)
  expect_equal(unname(J[, 1]), unname(fd), tolerance = 1e-4)
  # deterministic
  expect_identical(vcov(fit), vcov(simex(y ~ mc(z, est) + u, data = s$d)))
})

test_that("draws stay available, and delta is refused where it does not apply", {
  s <- .dl_data()
  est <- s$est
  dr <- simex(y ~ mc(z, est) + u, data = s$d, mc_variance = "draws",
              mc_draws = 20)
  expect_identical(dr$mc.variance, "draws")
  expect_match(dr$vcov.assumption, "Rubin")
  std <- simex(y ~ mc(z, est) + u, data = s$d, method = "standard", B = 10,
               mc_draws = 5)
  expect_identical(std$mc.variance, "draws")
  expect_error(simex(y ~ mc(z, est) + u, data = s$d, method = "standard",
                     B = 10, mc_variance = "delta"),
               "improved method")
  expect_error(simex(y ~ mc(z, est) + u, data = s$d, lambda = 1, B = 2,
                     mc_variance = "delta"),
               "lambda = 0")
  sim <- simex(y ~ mc(z, est) + u, data = s$d, lambda = 1, B = 2,
               mc_draws = 5)
  expect_identical(sim$mc.variance, "draws")
})

test_that("an internal audit adds its covariance with the main study", {
  s <- .dl_data(design = "internal")
  est <- s$est
  fit <- simex(y ~ mc(z, est) + u, data = s$d)
  J <- fit$mc.jacobian
  indep <- fit$vcov.conditional + J %*% est$vcov %*% t(J)
  expect_gt(max(abs(vcov(fit) - indep)), 1e-8)
  expect_equal(vcov(fit), t(vcov(fit)))
  expect_true(all(eigen(vcov(fit), symmetric = TRUE)$values > 0))
  # frequency weights equal the expanded data for the conditional part
  expect_true(all(diag(vcov(fit)) > 0))
})

test_that("delta-method standard errors are calibrated", {
  skip_on_cran()
  truth <- c(1.5, 1, 0.5)
  run <- function(design, R = 200) {
    r <- t(vapply(seq_len(R), function(i) {
      s <- .dl_data(seed = 9000 + i, design = design, nv = 400)
      est <- s$est
      f <- suppressWarnings(simex(y ~ mc(z, est) + u, data = s$d))
      c(coef(f), sqrt(diag(vcov(f))), sqrt(diag(f$vcov.conditional)))
    }, numeric(9)))
    list(ratio = colMeans(r[, 4:6]) / apply(r[, 1:3], 2, sd),
         cond = colMeans(r[, 7:9]) / apply(r[, 1:3], 2, sd),
         cover = colMeans(abs(sweep(r[, 1:3], 2, truth)) <= 1.96 * r[, 4:6]))
  }
  ext <- run("external")
  expect_true(all(ext$ratio > 0.85 & ext$ratio < 1.15))
  expect_true(all(ext$cover > 0.9))
  # treating the estimated matrix as known is far too optimistic
  expect_lt(ext$cond[1], 0.75)
  int <- run("internal")
  expect_true(all(int$ratio > 0.85 & int$ratio < 1.15))
  expect_true(all(int$cover > 0.9))
})
