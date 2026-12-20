# --------------------------------------------------------------------------
# Defects found by the literature audit of 0.8.0 (its simulation studies);
# each test names its issue.
# --------------------------------------------------------------------------

test_that("a misclass_formula variable missing from prevalence_formula warns (#32)", {
  set.seed(7)
  n <- 4000
  v <- rbinom(n, 1, 0.5)
  z <- rbinom(n, 1, ifelse(v == 1, 0.7, 0.2))
  zh <- ifelse(z == 1, 1L - rbinom(n, 1, ifelse(v == 1, 0.05, 0.25)),
               rbinom(n, 1, ifelse(v == 1, 0.30, 0.05)))
  d <- data.frame(y = 1 + 2 * z + rnorm(n), zh = factor(zh, 0:1),
                  v = factor(v))
  idx <- sort(sample(n, 1000))
  vs <- validation_sample(z[idx], index = idx)
  fit <- function(...) mcglm(y ~ mc(zh), data = d, family = "gaussian",
                             validation = vs, ...)
  expect_warning(
    fit(method = c("sub", "ec", "il", "cs_akn"), misclass_formula = ~ v),
    "misclass_formula uses 'v' but prevalence_formula does not: method\\(s\\) sub, ec, il ")
  # both formulas, neither, or only cs_akn (which does not use the prevalence)
  expect_no_warning(fit(method = c("sub", "ec", "cs_akn"),
                        misclass_formula = ~ v, prevalence_formula = ~ v))
  expect_no_warning(fit(method = c("sub", "ec")))
  expect_no_warning(fit(method = "cs_akn", misclass_formula = ~ v))
  # the models of an estimate_mc() object are checked too
  est <- estimate_mc(vs, z_hat = zh, data = d, misclass_formula = ~ v)
  expect_warning(mcglm(y ~ mc(zh), data = d, family = "gaussian",
                       method = "sub", validation = est),
                 "prevalence_formula")
  # several missing variables are all named
  d$w <- factor(rbinom(n, 1, 0.5))
  expect_warning(fit(method = "sub", misclass_formula = ~ v + w),
                 "uses 'v', 'w' but .* ignores them and are biased if the true category depends on them")
})

test_that("il accepts a root that nleqslv stops at on its step criterion (#35)", {
  # an external audit of 150 with an error cell that no unit shows
  Pi <- matrix(c(0.93, 0.04, 0.03, 0.03, 0.92, 0.05, 0.02, 0.04, 0.94), 3, 3)
  draw <- function(z) vapply(z, function(l)
    sample.int(3, 1, prob = Pi[, l + 1]) - 1L, 1L)
  set.seed(1)
  n <- 2000
  z <- sample(0:2, n, TRUE, c(0.5, 0.3, 0.2))
  x1 <- rnorm(n)
  y <- rpois(n, exp(0.1 + c(0, 0.6, -0.5)[z + 1] + 0.3 * x1))
  d <- data.frame(y, z_hat = factor(draw(z), 0:2), x1)
  za <- sample(0:2, 150, TRUE)
  zha <- draw(za)
  tab <- table(factor(zha, 0:2), factor(za, 0:2))
  expect_true(any(tab[row(tab) != col(tab)] == 0))
  expect_no_warning(
    f <- mcglm(y ~ mc(z_hat) + x1, data = d, family = poisson(), method = "il",
               validation = list(z = za, z_hat = zha)))
  cv <- f$convergence$il
  expect_true(cv$converged)
  expect_gt(cv$termcd, 2)              # nleqslv's own code is still reported
  expect_true(all(is.finite(f$se$il)))
})

test_that("il still reports a fit that stops away from a root (#35)", {
  # weak proxy (sensitivity = specificity = 0.6), audit of 100: nleqslv
  # stops with termcd 4 and max |score| / N about 7e-5
  set.seed(41)
  n <- 1000
  m <- 100
  z <- rnorm(n)
  X <- rbinom(n, 1, plogis(1 + 0.5 * z))
  y <- rbinom(n, 1, plogis(log(1.2) + log(2) * X + log(1.2) * z))
  u <- runif(n)
  zv <- rnorm(m)
  Xv <- rbinom(m, 1, plogis(1 + 0.5 * zv))
  uv <- runif(m)
  proxy <- function(X, u) as.integer(ifelse(X == 1, u < 0.6, u < 0.4))
  d <- data.frame(y = y, xs = proxy(X, u), zc = z)
  val <- validation_sample(z = Xv, z_hat = proxy(Xv, uv),
                           data = data.frame(zc = zv))
  expect_warning(
    f <- mcglm(y ~ mc(xs) + zc, data = d, family = binomial(), method = "il",
               validation = val, prevalence_formula = ~ zc),
    "IL solver did not converge \\(termcd = 4, max \\|score\\| / N = ")
  expect_false(f$convergence$il$converged)
})

test_that("the constant-prevalence EM ends exactly on the boundary (#33)", {
  cnt <- matrix(c(85, 10, 5, 8, 80, 12, 4, 11, 85), 3, 3)  # [z_hat, z]
  val <- validation_sample(rep(rep(0:2, each = 3), as.vector(cnt)),
                           z_hat = rep(rep(0:2, 3), as.vector(cnt)))
  expect_warning(
    est <- estimate_mc(val, z_hat = rep(0:2, c(542, 380, 78)),
                       control = control_mc(prevalence = "em")),
    "prevalence on the boundary")
  expect_true(est$prevalence$em$converged)
  expect_true(est$prevalence$boundary)
  expect_identical(unname(est$pi[3]), 0)
  # the exact MLE on the face {0, 1}
  Pi <- unname(est$Pi)
  p <- c(542, 380, 78) / 1000
  score <- function(t)
    sum(p * (Pi[, 1] - Pi[, 2]) / (Pi[, 1] * t + Pi[, 2] * (1 - t)))
  t0 <- uniroot(score, c(0.01, 0.99), tol = 1e-14)$root
  expect_equal(unname(est$pi[1:2]), c(t0, 1 - t0), tolerance = 1e-8)

  # Pi^{-1} p slightly negative: EM alone is slow here
  P3 <- matrix(c(0.8, 0.15, 0.05, 0.1, 0.8, 0.1, 0.05, 0.15, 0.8), 3, 3)
  for (neg in c(5e-4, 2e-3, 1e-2)) {
    p3 <- drop(P3 %*% c(0.6 + neg, 0.4, -neg))
    em <- mismeasured:::.mc_prevalence_em(p3, P3)
    expect_true(em$converged)
    expect_true(em$boundary)
    expect_identical(em$pi[3], 0)
    g <- colSums(p3 * P3 / drop(P3 %*% em$pi))   # KKT: 1 on the support
    expect_equal(g[1:2], c(1, 1), tolerance = 1e-8)
    expect_lte(g[3], 1 + 1e-8)
  }
  # estimate_mc() says when the EM stops at em_maxit (em_tol = 0 cannot be met)
  expect_warning(
    est0 <- estimate_mc(val, z_hat = rep(0:2, c(500, 300, 200)),
                        control = control_mc(prevalence = "em", em_maxit = 3,
                                             em_tol = 0)),
    "prevalence EM did not converge in 3 iterations")
  expect_false(est0$prevalence$em$converged)
  # an interior solution is still Pi^{-1} p
  p_in <- drop(P3 %*% c(0.5, 0.3, 0.2))
  em <- mismeasured:::.mc_prevalence_em(p_in, P3)
  expect_true(em$converged)
  expect_false(em$boundary)
  expect_equal(em$pi, c(0.5, 0.3, 0.2), tolerance = 1e-10)
})

.collect_warnings <- function(expr) {
  w <- character()
  value <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = w)
}

test_that("ec on the boundary of the parameter space is not reported as converged (#31)", {
  set.seed(4210010)
  n <- 1000
  m <- 100
  z <- rnorm(n)
  X <- rbinom(n, 1, plogis(1 + 0.5 * z))
  y <- rbinom(n, 1, plogis(log(1.2) + log(2) * X + log(1.2) * z))
  u <- runif(n)
  zv <- rnorm(m)
  Xv <- rbinom(m, 1, plogis(1 + 0.5 * zv))
  uv <- runif(m)
  proxy <- function(X, u) as.integer(ifelse(X == 1, u < 0.6, u < 0.4))
  d <- data.frame(y = y, xs = proxy(X, u), zc = z)
  val <- validation_sample(z = Xv, z_hat = proxy(Xv, uv),
                           data = data.frame(zc = zv))
  res <- .collect_warnings(
    mcglm(y ~ mc(xs) + zc, data = d, family = binomial(),
          method = c("sub", "ec"), validation = val,
          prevalence_formula = ~ zc))
  f <- res$value
  # one warning, and none from the warm start
  expect_length(res$warnings, 1L)
  expect_match(res$warnings, "^ec: the solution is on the boundary")
  expect_false(f$convergence$ec$converged)
  expect_identical(f$convergence$ec$status, "boundary")
  expect_gt(abs(coef(f, method = "ec")[1]), 15)
  expect_true(all(is.na(f$se$ec)))
  expect_true(f$convergence$sub$converged)
  expect_true(all(is.finite(f$se$sub)))
})
