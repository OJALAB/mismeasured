# Regression tests for the design of an internal audit in the regression
# equations: which equation beta_equation = "auto" picks for each method,
# cs_akn with a proxy-stratified audit, outcome-dependent strata, and
# il with control_mc(il_feedback = 0).

.fvd_data <- function(n, seed, family = "binomial") {
  set.seed(seed)
  z <- rbinom(n, 1L, 0.15)
  zh <- ifelse(z == 1L, rbinom(n, 1L, 0.8), rbinom(n, 1L, 0.1))
  x1 <- rnorm(n)
  eta <- z - 0.5 + 0.7 * x1
  y <- if (family == "binomial") rbinom(n, 1L, plogis(eta)) else
    eta + rnorm(n, sd = 0.8)
  data.frame(y = y, zh = zh, x1 = x1, z = z)
}

# internal audit with a fixed number of rows per proxy class
.fvd_proxy_audit <- function(d, n_h) {
  idx <- sort(unlist(lapply(0:1, function(j)
    sample(which(d$zh == j), n_h[j + 1L]))))
  validation_sample(d$z[idx], index = idx, strata = "z_hat")
}

test_that("beta_equation = 'auto' follows the method and the design", {
  vb <- function(strata_type = "none", user_weights = FALSE)
    list(type = "internal", strata_type = strata_type,
         user_weights = user_weights,
         strata = if (strata_type == "none") NULL else factor(1))
  pick <- mismeasured:::.mcglm_beta_equation
  # simple random audit: the unweighted equation for every method
  expect_identical(pick("auto", vb(), "proxy"), "yi")
  expect_identical(pick("auto", vb(), "srs"), "yi")
  # proxy strata: fine for sub / ec, not for cs_akn
  expect_identical(pick("auto", vb("z_hat"), "proxy"), "yi")
  expect_identical(pick("auto", vb("z_hat"), "srs"), "weighted")
  # user strata or weights may depend on the response
  expect_identical(pick("auto", vb("user"), "proxy"), "weighted")
  expect_identical(pick("auto", vb("user"), "srs"), "weighted")
  expect_identical(pick("auto", vb(user_weights = TRUE), "proxy"), "weighted")
  # explicit choices are kept
  for (b in c("yi", "weighted", "none"))
    expect_identical(pick(b, vb("user", TRUE), "srs"), b)
})

test_that("cs_akn uses the weighted equation with a proxy-stratified audit", {
  d <- .fvd_data(20000L, 4101L)
  v <- .fvd_proxy_audit(d, c(1500L, 1500L))
  fit <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial",
               method = c("sub", "ec", "cs_akn"), validation = v)
  expect_identical(fit$nuisance$sub$beta_equation, "yi")
  expect_identical(fit$nuisance$ec$beta_equation, "yi")
  expect_identical(fit$nuisance$cs_akn$beta_equation, "weighted")
  g <- coef(fit, method = "cs_akn")[["gamma"]]
  se <- fit$se$cs_akn[["gamma"]]
  expect_lt(abs(g - 1), 2.5 * se)            # truth: gamma = 1
  # the unweighted equation is biased upwards here and warns
  expect_warning(
    fy <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial",
                method = "cs_akn", validation = v,
                mc_control = control_mc(beta_equation = "yi")),
    "inconsistent for an internal audit stratified by the proxy")
  expect_identical(fy$nuisance$cs_akn$beta_equation, "yi")
  expect_gt(coef(fy, method = "cs_akn")[["gamma"]], g + 0.05)
  # a simple random audit keeps the unweighted equation, without a warning
  idx <- sort(sample.int(nrow(d), 1000L))
  expect_no_warning(
    fs <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial",
                method = "cs_akn",
                validation = validation_sample(d$z[idx], index = idx)))
  expect_identical(fs$nuisance$cs_akn$beta_equation, "yi")
})

test_that("cs_akn is consistent under a proxy-stratified audit (Monte Carlo)", {
  skip_on_cran()
  res <- vapply(1:60, function(r) {
    d <- .fvd_data(4000L, 4200L + r)
    v <- .fvd_proxy_audit(d, c(400L, 400L))
    f <- suppressWarnings(mcglm(y ~ mc(zh) + x1, data = d,
                                family = "binomial", method = "cs_akn",
                                validation = v))
    c(coef(f, method = "cs_akn")[["gamma"]], f$se$cs_akn[["gamma"]])
  }, numeric(2))
  est <- res[1L, ]
  # the unweighted equation gave a mean near 1.44 in this design
  expect_lt(abs(mean(est) - 1), 4 * stats::sd(est) / sqrt(length(est)))
  expect_gt(mean(abs(est - 1) < 1.96 * res[2L, ]), 0.85)
})

test_that("strata that depend on the outcome get the weighted equation", {
  set.seed(4301L)
  n <- 6000L
  z <- rbinom(n, 1L, 0.4)
  zh <- ifelse(z == 1L, rbinom(n, 1L, 0.8), rbinom(n, 1L, 0.1))
  x1 <- rnorm(n)
  d <- data.frame(y = rbinom(n, 1L, plogis(z - 3.2 + 0.7 * x1)), zh, x1, z)
  idx <- sort(c(sample(which(d$y == 0), 300L), sample(which(d$y == 1), 300L)))
  v <- validation_sample(d$z[idx], index = idx,
                         strata = paste0("y", d$y[idx]),
                         N_strata = c(y0 = sum(d$y == 0), y1 = sum(d$y == 1)))
  fit <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial",
               method = c("sub", "ec", "cs_akn"), validation = v)
  for (m in c("sub", "ec", "cs_akn"))
    expect_identical(fit$nuisance[[m]]$beta_equation, "weighted")
  fw <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial",
              method = "sub", validation = v,
              mc_control = control_mc(beta_equation = "weighted"))
  expect_equal(coef(fit, method = "sub"), coef(fw, method = "sub"))
  # "yi" stays available; for sub it is biased upwards under this design
  fy <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial",
              method = "sub", validation = v,
              mc_control = control_mc(beta_equation = "yi"))
  expect_identical(fy$nuisance$sub$beta_equation, "yi")
  expect_gt(coef(fy, method = "sub")[["gamma"]],
            coef(fit, method = "sub")[["gamma"]])
})

test_that("il_feedback = 0 weights an internal audit by its design", {
  d <- .fvd_data(8000L, 4401L, family = "gaussian")
  v <- .fvd_proxy_audit(d, c(400L, 800L))
  chk <- NULL
  op <- options(mismeasured.check_il_jacobian = function(x) chk <<- x)
  on.exit(options(op))
  f0 <- mcglm(y ~ mc(zh) + x1, data = d, family = "gaussian",
              method = "il", validation = v,
              mc_control = control_mc(il_feedback = 0))
  options(op)
  # Pi is the design-weighted estimate of the audit, not its raw shares
  expect_equal(unname(f0$nuisance$il$Pi), unname(f0$mc_estimate$Pi),
               tolerance = 1e-6)
  raw <- prop.table(table(d$zh[v$index], v$z), 2L)
  expect_gt(max(abs(unname(f0$nuisance$il$Pi) - unclass(unname(raw)))), 0.05)
  expect_lt(max(abs(unname(f0$nuisance$il$Pi) -
                      matrix(c(0.9, 0.1, 0.2, 0.8), 2L))), 0.05)
  # the full likelihood needs no weights; the two fits agree
  f1 <- mcglm(y ~ mc(zh) + x1, data = d, family = "gaussian",
              method = "il", validation = v)
  expect_lt(max(abs(coef(f0) - coef(f1)) / f1$se$il), 1)
  # the transport test no longer rejects a Pi that transports by design
  expect_gt(f0$transport_test$p_value, 0.01)
  # analytic Jacobians of the weighted equations and of the left-out scores
  rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  expect_lt(rel(chk$analytic, chk$numeric), 1e-5)
  expect_lt(rel(chk$pi_rows$analytic, chk$pi_rows$numeric), 1e-5)
})

test_that("il_feedback = 0 with design weights: K = 3 and a misclassification model", {
  skip_on_cran()
  set.seed(4501L)
  n <- 6000L
  Pi <- matrix(c(0.85, 0.1, 0.05, 0.1, 0.8, 0.1, 0.05, 0.15, 0.8), 3L)
  z <- sample.int(3L, n, TRUE, c(0.5, 0.3, 0.2)) - 1L
  zh <- vapply(z, function(l) sample.int(3L, 1L, prob = Pi[, l + 1L]), 1L) - 1L
  x1 <- rnorm(n)
  g <- rbinom(n, 1L, 0.5)
  d <- data.frame(y = c(0, 1, -0.8)[z + 1L] + 0.7 * x1 + rnorm(n, sd = 0.8),
                  zh = zh, x1 = x1, g = g)
  idx <- sort(unlist(lapply(0:2, function(j)
    sample(which(zh == j), c(150L, 400L, 300L)[j + 1L]))))
  v <- validation_sample(z[idx], index = idx, strata = "z_hat")
  chk <- NULL
  op <- options(mismeasured.check_il_jacobian = function(x) chk <<- x)
  on.exit(options(op))
  rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  f0 <- mcglm(y ~ mc(zh) + x1, data = d, family = "gaussian", method = "il",
              validation = v, mc_control = control_mc(il_feedback = 0))
  expect_equal(unname(f0$nuisance$il$Pi), unname(f0$mc_estimate$Pi),
               tolerance = 1e-6)
  expect_lt(max(abs(unname(f0$nuisance$il$Pi) - Pi)), 0.06)
  expect_gt(f0$transport_test$p_value, 0.01)
  expect_lt(rel(chk$analytic, chk$numeric), 1e-5)
  expect_lt(rel(chk$pi_rows$analytic, chk$pi_rows$numeric), 1e-5)
  fm <- suppressWarnings(
    mcglm(y ~ mc(zh) + x1, data = d, family = "gaussian", method = "il",
          validation = v, misclass_formula = ~ g,
          mc_control = control_mc(il_feedback = 0)))
  expect_equal(unname(fm$nuisance$il$Pi), unname(fm$mc_estimate$Pi),
               tolerance = 1e-5)
  expect_lt(rel(chk$analytic, chk$numeric), 1e-5)
  expect_lt(rel(chk$pi_rows$analytic, chk$pi_rows$numeric), 1e-5)
})
