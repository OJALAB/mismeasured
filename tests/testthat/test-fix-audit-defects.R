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

