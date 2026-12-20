# sub, cs and cs_akn without a root: NA estimates and a range test of the
# class means implied by Pi.

# Saturated K = 3 data with counts N pi_l Pi_jl and y = 1 in proportion
# mu_l; `shift` lowers the share of ones in proxy class 2 (a proxy-class
# mean that Pi cannot produce).
.nr_data <- function(mu, shift = 0, N = 6000) {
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

test_that("sub, cs and cs_akn without a root give NA and a range test", {
  g <- .nr_data(c(0.3, 0.01, 0.6), shift = -0.02)
  Pi <- g$Pi
  ctl <- control_mc(on_ill = "none")
  expect_warning(expect_warning(
    f <- mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(),
               method = c("sub", "cs", "cs_akn", "ec"), mc_control = ctl),
    "'sub', 'cs', 'cs_akn' found no root.*class '1' .*below 0 beyond sampling noise"),
    "boundary of the parameter space")
  for (m in c("sub", "cs", "cs_akn")) {
    expect_true(all(is.na(coef(f, method = m))), label = m)
    expect_true(all(is.na(f$se[[m]])), label = m)
    expect_false(f$convergence[[m]]$converged, label = m)
  }
  # ec returns the boundary solution
  b <- coef(f, method = "ec")
  expect_lt(plogis(b[3] + b[1]), 1e-6)
  # the range test: the moment solution of p_j ybar_j = sum_l Pi_jl pi_l mu_l
  p <- as.numeric(prop.table(table(g$d$z)))
  pi <- solve(Pi, p)
  mu <- solve(Pi %*% diag(pi), p * tapply(g$d$y, g$d$z, mean))
  rt <- diagnose_mc(f)$range
  expect_equal(rt$mean, as.numeric(mu), tolerance = 1e-10)
  expect_equal(rt$status, c("inside", "outside", "inside"))
  expect_true(all(rt$se > 0))
  expect_match(diagnose_mc(f)$problems, "class mean of '1' outside")
  expect_error(
    mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(), method = "sub",
          mc_control = control_mc(on_ill = "none", on_no_root = "error")),
    "found no root")
})

test_that("a mean at the bound within sampling noise is reported as such", {
  g <- .nr_data(c(0.3, 0.01, 0.6), shift = -0.011, N = 3000)
  Pi <- g$Pi
  rt <- suppressWarnings(diagnose_mc(mcglm(
    y ~ mc(z, Pi), data = g$d, family = binomial(), method = "ec",
    mc_control = control_mc(on_ill = "none")))$range)
  expect_lt(rt$mean[2L], 0)
  expect_equal(rt$status[2L], "boundary")
})

test_that("interior data pass the range test without a warning", {
  g <- .nr_data(c(0.3, 0.1, 0.6))
  Pi <- g$Pi
  expect_no_warning(f <- mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(),
                               method = c("sub", "cs", "cs_akn"),
                               mc_control = control_mc(on_ill = "none")))
  expect_true(all(is.finite(coef(f, method = "sub"))))
  expect_true(all(diagnose_mc(f)$range$status == "inside"))
})

test_that("on_no_root = 'bound' holds the class means in [0, 1], close to ec", {
  g <- .nr_data(c(0.3, 0.01, 0.6), shift = -0.02)
  Pi <- g$Pi
  fit <- function(solver) mcglm(
    y ~ mc(z, Pi), data = g$d, family = binomial(),
    method = c("sub", "cs", "cs_akn", "ec"),
    mc_control = control_mc(on_ill = "none", on_no_root = "bound",
                            bound_solver = solver))
  expect_warning(expect_warning(f <- fit("lbfgsb"),
                 "'sub', 'cs', 'cs_akn' were refitted with the class means held in \\[0, 1\\] \\('1' at 0\\)"),
                 "boundary of the parameter space")
  means <- function(f, m) {
    b <- coef(f, method = m)
    plogis(c(b[3], b[3] + b[1:2]))
  }
  for (m in c("sub", "cs", "cs_akn")) {
    cv <- f$convergence[[m]]
    expect_true(cv$converged, label = m)
    expect_identical(cv$status, "boundary")
    expect_identical(cv$at_bound, c("1" = 0))
    expect_lt(means(f, m)[2L], 1e-11)
    expect_lt(max(abs(means(f, m) - means(f, "ec"))), 0.01)
    expect_true(is.na(f$se[[m]][1L]))
    expect_true(all(is.finite(f$se[[m]][2:3])))
  }
  expect_output(print(summary(f)),
                "Class mean held at a bound \\(on_no_root = \"bound\"\\): '1' at 0")
  skip_if_not_installed("quadprog")
  f2 <- suppressWarnings(fit("quadprog"))
  expect_identical(f2$convergence$cs$solver, "quadprog")
  for (m in c("sub", "cs", "cs_akn"))
    expect_equal(coef(f2, method = m), coef(f, method = m), tolerance = 1e-8)
})

test_that("the bounded fit reproduces an interior root and its sandwich", {
  g <- .nr_data(c(0.3, 0.1, 0.6))
  Pi <- g$Pi
  zh <- as.integer(g$d$z) - 1L
  x <- matrix(1, nrow(g$d), 1L)
  xi <- .mcglm_build_xi_hat(zh, x, 3L)
  p <- as.numeric(prop.table(table(zh)))
  Wi <- .mcglm_known_Wi(zh, 3L, Pi = Pi, pi_z = solve(Pi, p))
  sf <- .mcglm_fit_sub(c(0, 0, 0), g$d$y, xi, x, 3L, binomial(), Wi)
  bf <- .mcglm_bound_fit(sf$rows, x, 3L, binomial(), g$d$y)
  expect_true(bf$ok)
  expect_true(all(is.na(bf$at)))
  expect_equal(bf$coefficients, sf$coefficients, tolerance = 1e-8)
  expect_equal(bf$jac(bf$vcov_mu),
               .mcglm_vcov_sub(sf$coefficients, g$d$y, xi, x, 3L, binomial(),
                               Wi), tolerance = 1e-6)
  # with a covariate the rows are not linear in the class means
  expect_false(.mcglm_bound_fit(sf$rows, cbind(1, rnorm(nrow(x))), 3L,
                                binomial(), g$d$y)$ok)
})

test_that("on_no_root = 'bound' with an external audit and with covariates", {
  g <- .nr_data(c(0.3, 0.01, 0.6), shift = -0.02)
  # an audit with the counts 500 Pi_jl in every true class l
  aud <- do.call(rbind, lapply(1:3, function(l) do.call(rbind, lapply(1:3,
    function(j) data.frame(z = rep(l - 1, round(500 * g$Pi[j, l])),
                           z_hat = j - 1)))))
  val <- validation_sample(aud$z, z_hat = aud$z_hat)
  expect_warning(
    f <- mcglm(y ~ mc(z), data = g$d, family = binomial(),
               method = c("sub", "cs"), validation = val,
               mc_control = control_mc(on_ill = "none",
                                       on_no_root = "bound")),
    "were refitted")
  for (m in c("sub", "cs")) {
    expect_identical(f$convergence[[m]]$status, "boundary")
    expect_true(all(is.finite(f$se[[m]][2:3])))
    expect_true(is.na(f$se[[m]][1L]))
  }
  # the delta-method SEs exceed the conditional ones (Pi is estimated)
  fc <- suppressWarnings(mcglm(
    y ~ mc(z), data = g$d, family = binomial(), method = "sub",
    validation = val,
    mc_control = control_mc(on_ill = "none", on_no_root = "bound",
                            variance = "conditional")))
  expect_true(all(f$se$sub[2:3] > fc$se$sub[2:3]))
  expect_equal(coef(fc, method = "sub"), coef(f, method = "sub"))

  # with a covariate and the audit: the stacked SEs exceed the conditional
  set.seed(2)
  g$d$x1 <- rnorm(nrow(g$d))
  fx <- suppressWarnings(mcglm(
    y ~ mc(z) + x1, data = g$d, family = binomial(), method = "sub",
    validation = val,
    mc_control = control_mc(on_ill = "none", on_no_root = "bound")))
  fxc <- suppressWarnings(mcglm(
    y ~ mc(z) + x1, data = g$d, family = binomial(), method = "sub",
    validation = val,
    mc_control = control_mc(on_ill = "none", on_no_root = "bound",
                            variance = "conditional")))
  expect_identical(fx$convergence$sub$status, "boundary")
  expect_equal(coef(fxc, method = "sub"), coef(fx, method = "sub"))
  expect_true(is.na(fx$se$sub[1L]))
  expect_true(all(fx$se$sub[2:3] > fxc$se$sub[2:3]))
})

test_that("on_no_root = 'bound' with covariates holds the class on every row", {
  g <- .nr_data(c(0.3, 0.01, 0.6), shift = -0.02)
  set.seed(2)
  g$d$x1 <- rnorm(nrow(g$d))
  Pi <- g$Pi
  ctl <- control_mc(on_ill = "none", on_no_root = "bound")
  expect_warning(expect_warning(
    f <- mcglm(y ~ mc(z, Pi) + x1, data = g$d, family = binomial(),
               method = c("sub", "cs", "cs_akn", "ec"), mc_control = ctl),
    "were refitted with the class means held in \\[0, 1\\] \\('1' at 0\\)"),
    "boundary of the parameter space")
  b_ec <- coef(f, method = "ec")
  for (m in c("sub", "cs", "cs_akn")) {
    cv <- f$convergence[[m]]
    expect_true(cv$converged, label = m)
    expect_identical(cv$status, "boundary")
    expect_identical(cv$solver, "gmm")
    b <- coef(f, method = m)
    # class 1 at 0 on every row
    expect_lt(max(plogis(b[1] + b[3] + b[4] * g$d$x1)), 1e-11)
    se <- f$se[[m]]
    expect_true(is.na(se[1L]))
    expect_true(all(is.finite(se[-1L])))
    # close to ec's boundary solution
    expect_true(all(abs(b[-1] - b_ec[-1]) < 0.5 * se[-1]), label = m)
  }
  # Poisson: the lower bound 0 under the log link
  expect_warning(
    fp <- mcglm(y ~ mc(z, Pi) + x1, data = g$d, family = poisson(),
                method = "sub", mc_control = ctl),
    "held in \\[0, Inf\\) \\('1' at 0\\)")
  bp <- coef(fp, method = "sub")
  expect_lt(max(exp(bp[1] + bp[3] + bp[4] * g$d$x1)), 1e-11)
  # the reference class at the bound: NA with the reason
  lv <- c("1", "0", "2")
  g$d$z <- factor(g$d$z, levels = lv)
  Pi <- g$Pi[c(2, 1, 3), c(2, 1, 3)]
  expect_warning(
    fr <- mcglm(y ~ mc(z, Pi) + x1, data = g$d, family = binomial(),
                method = "sub", mc_control = ctl),
    "the reference class .* is at a bound; relevel it")
  expect_true(all(is.na(coef(fr, method = "sub"))))
})

test_that("the range test adds the audit's uncertainty with a prevalence model", {
  g <- .nr_data(c(0.3, 0.1, 0.6))
  g$d$f <- factor(rep(c("a", "b"), length.out = nrow(g$d)))
  aud <- do.call(rbind, lapply(1:3, function(l) do.call(rbind, lapply(1:3,
    function(j) data.frame(z = rep(l - 1, round(300 * g$Pi[j, l])),
                           z_hat = j - 1)))))
  aud$f <- factor(rep(c("a", "b"), length.out = nrow(aud)))
  val <- validation_sample(aud$z, z_hat = aud$z_hat, data = aud["f"])
  f <- mcglm(y ~ mc(z), data = g$d, family = binomial(), method = "ec",
             validation = val, prevalence_formula = ~ f,
             mc_control = control_mc(prevalence = "em"))
  expect_true(isTRUE(f$mc_estimate$rowwise))
  rt <- diagnose_mc(f)$range
  zh <- as.integer(g$d$z) - 1L
  rt0 <- .mc_range_test(g$d$y, zh, 3L, unname(f$mc_estimate$Pi),
                        unname(f$mc_estimate$pi), binomial())
  expect_equal(rt$mean, rt0$mean)
  # joint with the main study: the prevalence model is fitted to the same
  # proxies, so the standard error is not the known-Pi one plus a term
  # (it can be smaller, as for a ratio estimator)
  expect_true(all(abs(rt$se / rt0$se - 1) > 0.02))
  expect_true(all(rt$se > 0.5 * rt0$se & rt$se < 2 * rt0$se))
})
