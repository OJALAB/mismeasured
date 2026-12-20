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

