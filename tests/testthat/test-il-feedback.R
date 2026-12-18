# il with the misclassification probabilities from the audit alone
# (control_mc(il_feedback = 0)), its transport score test, and the analytic
# Jacobian of the il score.

.ilf_data <- function(seed = 5, n = 1500, na = 400, acc1 = 0.85,
                      family = "gaussian") {
  set.seed(seed)
  gen_zh <- function(z, acc) ifelse(z == 1, rbinom(length(z), 1, acc),
                                    rbinom(length(z), 1, 0.10))
  z <- rbinom(n, 1, 0.4)
  x1 <- rnorm(n)
  y <- if (family == "gaussian") 2 * z + 0.5 * x1 + rnorm(n, sd = 0.5) else
    rbinom(n, 1, plogis(-0.5 + z + 0.5 * x1))
  za <- rbinom(na, 1, 0.4)
  list(d = data.frame(y, z_hat = gen_zh(z, acc1), x1),
       val = validation_sample(za, z_hat = gen_zh(za, 0.85)))
}

test_that("il_feedback = 0 takes Pi from the audit and solves ec's equation", {
  g <- .ilf_data()
  f0 <- mcglm(y ~ mc(z_hat) + x1, data = g$d, family = gaussian(),
              method = c("ec", "il"), validation = g$val,
              mc_control = control_mc(il_feedback = 0))
  expect_equal(unname(f0$nuisance$il$Pi), unname(f0$mc_estimate$Pi),
               tolerance = 1e-8)
  # psi solves the ec score at the audit's Pi and il's prevalence
  W <- .mcglm_predictive_matrix(unname(f0$nuisance$il$Pi),
                                unname(f0$nuisance$il$pi_z))
  fe <- .mcglm_fit_ec(f0$coefficients$naive, g$d$y, f0$xi_hat, f0$z_hat,
                      f0$x, 2L, gaussian(), NULL, Wi = W[f0$z_hat + 1L, ])
  expect_equal(unname(fe$coefficients), unname(coef(f0, method = "il")),
               tolerance = 1e-8)
  # the full il moves Pi towards the main study
  f1 <- mcglm(y ~ mc(z_hat) + x1, data = g$d, family = gaussian(),
              method = "il", validation = g$val)
  expect_gt(max(abs(f1$nuisance$il$Pi - f0$mc_estimate$Pi)), 1e-3)
  expect_null(f1$transport_test)
  expect_error(control_mc(il_feedback = 0.5), "must be 0 or 1")
})

test_that("the transport test reports a joint and a per-class statistic", {
  g <- .ilf_data(acc1 = 0.6)
  f <- mcglm(y ~ mc(z_hat) + x1, data = g$d, family = gaussian(),
             method = "il", validation = g$val,
             mc_control = control_mc(il_feedback = 0))
  tt <- f$transport_test
  expect_s3_class(tt, "mc_transport")
  expect_identical(tt$df, 2)
  expect_identical(nrow(tt$by_class), 2L)
  # class 1's accuracy shifted from 0.85 (audit) to 0.6 (main study)
  expect_lt(tt$p_value, 1e-4)
  expect_lt(tt$by_class$p_value[2L], 1e-4)
  expect_equal(tt$statistic,
               drop(tt$score %*% solve(tt$vcov, tt$score)), tolerance = 1e-8)
  expect_output(print(tt), "Score test of the audit's misclassification")
  expect_output(print(summary(f)), "il_feedback = 0\\): score test")
})

test_that("the transport test holds its size when Pi transports", {
  skip_on_cran()
  p <- vapply(1:60, function(r) {
    g <- .ilf_data(seed = 100 + r, n = 800, na = 300)
    f <- mcglm(y ~ mc(z_hat) + x1, data = g$d, family = gaussian(),
               method = "il", validation = g$val,
               mc_control = control_mc(il_feedback = 0))
    f$transport_test$p_value
  }, 0)
  expect_lt(mean(p < 0.05), 0.15)
  expect_gt(mean(p < 0.5), 0.3)
})

test_that("the analytic il Jacobian matches the numerical one", {
  res <- NULL
  old <- options(mismeasured.check_il_jacobian = function(x) res <<- x)
  on.exit(options(old))
  set.seed(11)
  n <- 600
  z <- sample(0:2, n, TRUE, c(0.4, 0.35, 0.25))
  x1 <- rnorm(n)
  v <- rnorm(n)
  f <- factor(sample(c("a", "b"), n, TRUE))
  Pi <- matrix(0.06, 3, 3)
  diag(Pi) <- 0.88
  dz <- function(z) vapply(z, function(l) sample.int(3, 1, prob = Pi[, l + 1]) -
                             1L, 1L)
  zh <- factor(dz(z), levels = 0:2)
  idx <- sample(n, 200)
  int <- validation_sample(z[idx], index = idx)
  za <- sample(0:2, 250, TRUE)
  ext <- validation_sample(za, z_hat = dz(za),
                           data = data.frame(v = rnorm(250),
                                             f = factor(sample(c("a", "b"),
                                                               250, TRUE))))
  check <- function(...) {
    res <<- NULL
    suppressWarnings(mcglm(..., method = "il"))
    expect_false(is.null(res))
    expect_lt(max(abs(res$analytic - res$numeric)) /
                max(1, abs(res$numeric)), 1e-6)
    if (!is.null(res$pi_rows))
      expect_lt(max(abs(res$pi_rows$analytic - res$pi_rows$numeric)) /
                  max(1, abs(res$pi_rows$numeric)), 1e-6)
  }
  eta <- -0.5 + 0.6 * z + 0.4 * x1
  d <- data.frame(yb = rbinom(n, 1, plogis(eta)), yp = rpois(n, exp(eta)),
                  yg = eta + rnorm(n), z_hat = zh, x1, v, f)
  check(yb ~ mc(z_hat) + x1, data = d, family = binomial(), validation = ext)
  check(yg ~ mc(z_hat) + x1, data = d, family = gaussian(), validation = int,
        mc_control = control_mc(il_feedback = 0))
  check(yp ~ mc(z_hat) + x1, data = d, family = poisson(), validation = ext,
        prevalence_formula = ~ f)
  check(yb ~ mc(z_hat) + x1, data = d, family = binomial(), validation = ext,
        misclass_formula = ~ v, mc_control = control_mc(il_feedback = 0))
  check(yb ~ mc(z_hat) + x1, data = d, family = binomial(), validation = ext,
        mc_control = control_mc(estimator = "eb"))
})
