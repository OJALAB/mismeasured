# Bootstrap and posterior replicates (issues #29 and #30): frequency
# weights count as units, cbind() responses, replicates without a root,
# the 1e-12 floor of a bounded refit, percentile intervals.

.b29_data <- function() {
  set.seed(5)
  n <- 2000; nv <- 300; lv <- c("a", "b")
  z <- rbinom(n, 1, .4); x <- rbinom(n, 1, .5)
  zh <- ifelse(runif(n) < ifelse(z == 1, .85, .90), z, 1 - z)
  y <- rbinom(n, 1, plogis(-1 + z + .5 * x))
  dat <- data.frame(y, x, zh = factor(lv[zh + 1], lv))
  zv <- rbinom(nv, 1, .4)
  zhv <- ifelse(runif(nv) < ifelse(zv == 1, .85, .90), zv, 1 - zv)
  vs <- validation_sample(z = factor(lv[zv + 1], lv),
                          z_hat = factor(lv[zhv + 1], lv))
  agg <- aggregate(list(w = rep(1, n)),
                   by = list(y = dat$y, x = dat$x, zh = dat$zh), FUN = sum)
  grp <- aggregate(list(s = dat$y, f = 1 - dat$y),
                   by = list(x = dat$x, zh = dat$zh), FUN = sum)
  grp$t <- grp$s + grp$f
  grp$p <- grp$s / grp$t
  list(dat = dat, vs = vs, agg = agg, grp = grp)
}

test_that("bootstrap SEs do not depend on the layout of the data (#29)", {
  skip_on_cran()
  g <- .b29_data()
  se <- function(f) sqrt(diag(vcov(f, method = "sub")))
  for (bt in c("frw", "resample")) {
    ctl <- control_mc(variance = "bootstrap", B = 100, seed = 1, bootstrap = bt)
    fit <- function(formula, data, ...)
      mcglm(formula, data = data, family = "binomial", validation = g$vs,
            method = "sub", mc_control = ctl, ...)
    unit <- fit(y ~ mc(zh) + x, g$dat)
    agg  <- fit(y ~ mc(zh) + x, g$agg, weights = g$agg$w)
    prop <- fit(p ~ mc(zh) + x, g$grp, weights = g$grp$t)
    cbnd <- fit(cbind(s, f) ~ mc(zh) + x, g$grp)
    # 0.8.0: 1.67 instead of 0.144 for aggregated rows; cbind() stopped
    for (f in list(agg, prop, cbnd)) {
      r <- se(f) / se(unit)
      expect_true(all(r > 0.75 & r < 1.33), info = bt)
    }
    expect_equal(se(prop), se(cbnd))
    # unit weights draw as no weights do
    expect_equal(se(fit(y ~ mc(zh) + x, g$dat, weights = rep(1, nrow(g$dat)))),
                 se(unit))
  }
})

test_that("a replicate's class held at a bound has an infinite coefficient (#30)", {
  lv <- c("a", "b", "c")
  fl <- qlogis(1e-12)
  # class 'b' held at 0: gamma_1 is -Inf, the others are kept
  psi <- c(gamma_1 = fl - 0.5, gamma_2 = 1, "(Intercept)" = 0.5)
  out <- .mc_replicate_at_bound(psi, c(b = 0), lv, 3L, binomial())
  expect_identical(unname(out), c(-Inf, 1, 0.5))
  # class 'c' held at 1
  out <- .mc_replicate_at_bound(psi, c(c = 1), lv, 3L, binomial())
  expect_identical(unname(out[2]), Inf)
  # the reference class held at 0: the intercept is -Inf, the contrasts of
  # the free classes +Inf, that of a class held at the same bound unknown
  psi <- c(gamma_1 = 0, gamma_2 = 28, "(Intercept)" = fl)
  out <- .mc_replicate_at_bound(psi, c(a = 0, b = 0), lv, 3L, binomial())
  expect_identical(unname(out), c(NA, Inf, -Inf))
  # Gamma, inverse link: a class mean held at 0 sends its coefficient to +Inf
  psi <- c(gamma_1 = 1e12 - 2, gamma_2 = 0.1, "(Intercept)" = 2)
  out <- .mc_replicate_at_bound(psi, c(b = 0), lv, 3L, Gamma())
  expect_identical(unname(out), c(Inf, 0.1, 2))
})

.b30_data <- function() {
  # study B3 of the literature audit: K = 3, class mean 1 = 0.01, N = 6000,
  # external audit of 300 units per class
  Pi <- matrix(c(.92, .04, .04, .04, .92, .04, .04, .04, .92), 3, 3)
  set.seed(7)
  N <- 6000; m <- 300; mu <- c(0.3, 0.01, 0.6)
  z <- sample(0:2, N, TRUE, rep(1 / 3, 3))
  zh <- vapply(z, function(l) sample.int(3, 1, prob = Pi[, l + 1]) - 1L, 1L)
  y <- rbinom(N, 1, mu[z + 1])
  za <- rep(0:2, each = m)
  zha <- vapply(za, function(l) sample.int(3, 1, prob = Pi[, l + 1]) - 1L, 1L)
  list(d = data.frame(y = y, z = factor(zh, levels = 0:2)),
       val = validation_sample(factor(za, levels = 0:2),
                               z_hat = factor(zha, levels = 0:2)))
}

test_that("replicates without a root are reported and kept (#30)", {
  skip_on_cran()
  g <- .b30_data()
  fit <- function(...) mcglm(y ~ mc(z), data = g$d, family = binomial(),
                             method = "sub", validation = g$val,
                             mc_control = control_mc(on_ill = "none", ...))
  fd <- fit()
  for (onr in c("warn", "bound")) {
    expect_warning(
      fb <- fit(variance = "bootstrap", B = 100, seed = 1, on_no_root = onr),
      "'sub' has no root in 10 of 100 replicates")
    expect_identical(fb$replicates$no_root, c(sub = 10L))
    R <- fb$replicates$coefficients$sub
    expect_identical(sum(R[, "gamma_1"] == -Inf), 10L)
    expect_true(all(is.finite(R[, -1L])))           # no 1e-12 floor
    expect_true(is.na(fb$se$sub[["gamma_1"]]))
    expect_true(all(is.finite(fb$se$sub[-1L])))
    expect_warning(pc <- confint(fb, method = "sub", type = "percentile"),
                   "100 bootstrap replicates")
    expect_identical(pc["gamma_1", 1L], -Inf)
    expect_true(all(is.finite(pc[-1L, ])))
    # inversion with the bootstrap covariance of the class means: 0.8.0
    # took it from the coefficients' and gave [0, 0.176] for class 1
    hi_b <- attr(confint(fb, method = "sub"), "class_means")["1", 2L]
    hi_d <- attr(confint(fd, method = "sub"), "class_means")["1", 2L]
    expect_gt(hi_b / hi_d, 0.8)
    expect_lt(hi_b / hi_d, 1.25)
  }
  # a replicate with an unknown coefficient counts as beyond either limit
  fb$replicates$coefficients$sub[1:5, ] <- NA_real_
  pc2 <- suppressWarnings(confint(fb, method = "sub", type = "percentile"))
  Rn <- fb$replicates$coefficients$sub
  expect_equal(pc2["gamma_2", 1L], quantile(replace(Rn[, 2L], 1:5, -Inf),
                                            0.025, names = FALSE))
  expect_equal(pc2["gamma_2", 2L], quantile(replace(Rn[, 2L], 1:5, Inf),
                                            0.975, names = FALSE))
})

test_that("percentile intervals refuse posterior draws (#30)", {
  skip_on_cran()
  g <- .b30_data()
  fp <- suppressWarnings(mcglm(
    y ~ mc(z), data = g$d, family = binomial(), method = "sub",
    validation = g$val,
    mc_control = control_mc(on_ill = "none", variance = "posterior", B = 30,
                            seed = 1)))
  expect_error(confint(fp, method = "sub", type = "percentile"),
               "posterior draws .* carry only the uncertainty")
  expect_true(all(is.finite(confint(fp, method = "sub", type = "wald")[-1L, ])))
})

test_that("a held class whose link is finite leaves the replicate as is (#30)", {
  psi <- c(gamma_1 = 0.2, gamma_2 = 1, "(Intercept)" = 0.5)
  # a level that is not a class of the model
  expect_identical(.mc_replicate_at_bound(psi, c(zz = 0), c("a", "b", "c"),
                                          3L, binomial()), psi)
})

test_that("Rubin's rule needs the conditional covariance of every draw (#30)", {
  skip_on_cran()
  g <- .b30_data()
  # the draws refit with known probabilities; without their sandwich there
  # is no mean conditional covariance
  local_mocked_bindings(.mcglm_vcov_sub = function(...) NULL)
  fp <- suppressWarnings(mcglm(
    y ~ mc(z), data = g$d, family = binomial(), method = "sub",
    validation = g$val,
    mc_control = control_mc(on_ill = "none", variance = "posterior", B = 5,
                            seed = 1)))
  expect_true(all(is.na(vcov(fp, method = "sub"))))
})

test_that("replicates without class means give no inversion covariance (#30)", {
  skip_on_cran()
  g <- .b30_data()
  # replicates whose class means are unavailable: a held one keeps its
  # unconstrained means, the others are NA rows
  fb <- with_mocked_bindings(
    suppressWarnings(mcglm(
      y ~ mc(z), data = g$d, family = binomial(), method = "sub",
      validation = g$val,
      mc_control = control_mc(on_ill = "none", variance = "bootstrap",
                              B = 40, seed = 1))),
    .mcglm_inversion_input = function(...) list(ok = FALSE, reason = "mock"))
  M <- fb$replicates$class_means$sub
  held <- fb$replicates$coefficients$sub[, "gamma_1"] == -Inf
  expect_true(any(held))
  expect_true(all(is.finite(M[held, ])))
  expect_true(all(is.na(M[!held, ])))
  expect_true(all(is.na(fb$replicates$vcov_means$sub)))
  expect_error(confint(fb, method = "sub", type = "inversion"),
               "bootstrap covariance of the unconstrained class means")
  # a percentile limit between a replicate beyond it (NA) and one at +Inf
  fb$replicates$coefficients$sub[, "gamma_2"] <- c(NA, rep(Inf, 39))
  pc <- suppressWarnings(confint(fb, method = "sub", type = "percentile"))
  expect_identical(unname(pc["gamma_2", ]), c(-Inf, Inf))
})

test_that("a fit held at the bound takes the replicates' class-mean covariance (#30)", {
  skip_on_cran()
  Pi <- matrix(c(.92, .04, .04, .04, .92, .04, .04, .04, .92), 3, 3)
  set.seed(2)
  N <- 3000; m <- 200; mu <- c(0.3, 0, 0.6)
  z <- sample(0:2, N, TRUE, rep(1 / 3, 3))
  zh <- vapply(z, function(l) sample.int(3, 1, prob = Pi[, l + 1]) - 1L, 1L)
  y <- rbinom(N, 1, mu[z + 1])
  za <- rep(0:2, each = m)
  zha <- vapply(za, function(l) sample.int(3, 1, prob = Pi[, l + 1]) - 1L, 1L)
  d <- data.frame(y = y, z = factor(zh, levels = 0:2))
  val <- validation_sample(factor(za, levels = 0:2),
                           z_hat = factor(zha, levels = 0:2))
  fb <- suppressWarnings(mcglm(
    y ~ mc(z), data = d, family = binomial(), method = "sub",
    validation = val,
    mc_control = control_mc(on_ill = "none", on_no_root = "bound",
                            variance = "bootstrap", B = 40, seed = 1)))
  expect_false(is.null(fb$bound$sub))
  ii <- .mcglm_inversion_input(fb, "sub")
  expect_true(ii$ok)
  expect_identical(ii$mu, fb$bound$sub$mu_free)
  expect_identical(ii$V, fb$replicates$vcov_means$sub)
  cm <- attr(confint(fb, method = "sub", type = "inversion"), "class_means")
  expect_equal(cm["1", 1L], 0)
})
