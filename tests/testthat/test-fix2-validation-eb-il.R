# method = "il" with estimator = "eb": the prior's target and concentration
# are estimated from the audit and their sampling variation belongs in the
# standard errors.

.f2_eb <- function(seed = 202L, nV = 300L, n = 2000L) {
  set.seed(seed)
  Pi <- matrix(c(.8, .1, .1, .1, .8, .1, .1, .1, .8), 3, 3)
  gen <- function(n) {
    z <- sample(0:2, n, TRUE, c(.5, .3, .2))
    zh <- vapply(z, function(k) sample(0:2, 1, prob = Pi[, k + 1]), 0L)
    list(z = z, zh = zh)
  }
  a <- gen(nV)
  g <- gen(n)
  x <- rnorm(n)
  y <- 0.5 + c(0, 1, -0.8)[g$z + 1] - 0.5 * x + rnorm(n)
  list(val = validation_sample(z = a$z, z_hat = a$zh),
       df = data.frame(y = y, z = g$zh, x = x), g = g)
}

test_that("il standard errors include the estimated eb target and concentration", {
  s <- .f2_eb()
  fit <- function(ctrl, val = s$val)
    suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df, family = "gaussian",
                           method = "il", validation = val,
                           mc_control = ctrl))
  fe <- fit(control_mc(estimator = "eb"))
  sh <- fe$mc_estimate$shrinkage
  # the same prior taken as given: same estimate, rows of a fixed prior
  ff <- fit(control_mc(estimator = "eb", target = "matrix",
                       target_matrix = sh$T, concentration = sh$c))
  expect_equal(coef(fe, method = "il"), coef(ff, method = "il"),
               tolerance = 1e-6)
  se_e <- sqrt(diag(fe$nuisance$il$vcov))[1:6]
  se_f <- sqrt(diag(ff$nuisance$il$vcov))[1:6]
  # a fixed prior of concentration 1836 leaves standard errors near 0.003
  expect_true(all(se_f < 0.005))
  expect_true(all(se_e > 3 * se_f))
  expect_true(all(sqrt(diag(vcov(fe, method = "il"))) >=
                    sqrt(diag(vcov(ff, method = "il"))) - 1e-10))
  # the rows that carry it sum to zero
  r <- mismeasured:::.mc_shrink_penalty_rows(fe$mc_estimate,
                                             fe$nuisance$il$Pi)
  expect_lt(max(abs(colSums(r$v))), 1e-6 * max(abs(r$v)))
  expect_null(mismeasured:::.mc_shrink_penalty_rows(ff$mc_estimate,
                                                    ff$nuisance$il$Pi))
})

test_that("il with eb works for an internal audit and for target = 'main'", {
  s <- .f2_eb(seed = 7L)
  set.seed(8)
  idx <- sample(nrow(s$df), 300L)
  val <- validation_sample(z = s$g$z[idx], index = idx)
  for (tg in c("pooled", "main")) {
    f <- suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df,
                                family = "gaussian", method = c("sub", "il"),
                                validation = val,
                                mc_control = control_mc(estimator = "eb",
                                                        target = tg)))
    se <- sqrt(diag(f$nuisance$il$vcov))[1:6]
    expect_true(all(is.finite(se)), info = tg)
    expect_true(all(se > 0.004), info = tg)
    expect_true(all(is.finite(sqrt(diag(vcov(f, method = "il"))))), info = tg)
  }
})

test_that("il with eb has calibrated standard errors when the target holds (simulation)", {
  skip_on_cran()
  one <- function(i) {
    s <- .f2_eb(seed = 9000L + i, n = 1500L)
    f <- suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df,
                                family = "gaussian", method = "il",
                                validation = s$val,
                                mc_control = control_mc(estimator = "eb")))
    c(f$nuisance$il$eta[1:6], sqrt(diag(f$nuisance$il$vcov))[1:6])
  }
  r <- t(vapply(seq_len(120L), one, numeric(12)))
  ratio <- colMeans(r[, 7:12]) / apply(r[, 1:6], 2, sd)
  expect_true(all(ratio > 0.8 & ratio < 1.35))   # 0.13-0.20 before
})

test_that("a given target with the concentration at its bound does not report Pi as known", {
  s <- .f2_eb(seed = 1L, n = 1500L)
  Pi <- matrix(c(.8, .1, .1, .1, .8, .1, .1, .1, .8), 3, 3)
  ctl <- control_mc(estimator = "eb", target = "matrix", target_matrix = Pi)
  e <- estimate_mc(s$val, control = ctl, K = 3)
  expect_identical(e$shrinkage$c_boundary, "upper")
  expect_true(mismeasured:::.mc_shrink_at_target(e$shrinkage))
  expect_equal(unname(e$Pi), Pi, tolerance = 1e-3)
  # standard errors of the unshrunk estimate (they were zero)
  em <- estimate_mc(s$val, K = 3)
  expect_equal(unname(sqrt(diag(e$vcov))[1:6]),
               unname(sqrt(diag(em$vcov))[1:6]), tolerance = 1e-4)
  f <- suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df, family = "gaussian",
                              method = c("sub", "il"), validation = s$val,
                              mc_control = ctl))
  expect_true(all(sqrt(diag(f$nuisance$il$vcov))[1:6] > 0.01))
  # larger than with Pi known, for both methods
  ctl_c <- control_mc(estimator = "eb", target = "matrix",
                      target_matrix = Pi, variance = "conditional")
  fc <- suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df,
                               family = "gaussian", method = c("sub", "il"),
                               validation = s$val, mc_control = ctl_c))
  for (m in c("sub", "il")) {
    expect_equal(coef(f, method = m), coef(fc, method = m), tolerance = 1e-6)
    expect_gt(sqrt(diag(vcov(f, method = m)))[1],
              1.1 * sqrt(diag(vcov(fc, method = m)))[1])
  }
  # posterior draws come from the audit, not from a point mass at the target
  fp <- suppressWarnings(mcglm(
    y ~ mc(z) + x, data = s$df, family = "gaussian", method = "sub",
    validation = s$val,
    mc_control = control_mc(estimator = "eb", target = "matrix",
                            target_matrix = Pi, variance = "posterior",
                            B = 40, seed = 1)))
  expect_gt(sqrt(diag(vcov(fp, method = "sub")))[1],
            1.1 * sqrt(diag(vcov(fc, method = "sub")))[1])
  # a given concentration is still a fixed prior
  e_fix <- estimate_mc(s$val, K = 3,
                       control = control_mc(estimator = "eb",
                                            target = "matrix",
                                            target_matrix = Pi,
                                            concentration = 50))
  expect_false(mismeasured:::.mc_shrink_at_target(e_fix$shrinkage))
  expect_true(all(sqrt(diag(e_fix$vcov))[1:6] <
                    sqrt(diag(em$vcov))[1:6]))
})
