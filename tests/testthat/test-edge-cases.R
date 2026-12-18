# Error messages, fallbacks and printing that the method tests do not reach:
# the bounded refit when it cannot apply, intervals and diagnostics in their
# less common forms, and the checks of the bootstrap and prevalence options.

# Saturated K = 3 data with counts N pi_l Pi_jl and y = 1 in proportion
# mu_l; shift[j] < 0 moves a share of the events of proxy class j to y = 0
# (pushes the implied mean of class j below 0).
.ec_data <- function(mu, shift = c(0, 0, 0), N = 6000) {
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
  for (j in which(shift != 0)) {
    i <- which(d$z == j - 1 & d$y == 1)
    d$y[i[seq_len(round(-shift[j] * sum(d$z == j - 1)))]] <- 0
  }
  d$z <- factor(d$z, levels = 0:(K - 1))
  list(d = d, Pi = Pi)
}

.ec_bound <- control_mc(on_ill = "none", on_no_root = "bound")

test_that("the bounded refit with covariates holds a class at the upper bound", {
  g <- .ec_data(c(0.3, 0.01, 0.6), shift = c(0, -0.02, 0))
  g$d$y <- 1 - g$d$y        # class '1' now implied above 1
  set.seed(2)
  g$d$x1 <- rnorm(nrow(g$d))
  Pi <- g$Pi
  expect_warning(
    f <- mcglm(y ~ mc(z, Pi) + x1, data = g$d, family = binomial(),
               method = "sub", mc_control = .ec_bound),
    "held in \\[0, 1\\] \\('1' at 1\\)")
  b <- coef(f, method = "sub")
  expect_gt(min(plogis(b[1] + b[3] + b[4] * g$d$x1)), 1 - 1e-11)
})

test_that("frequency weights in the bounded refits equal repeated rows", {
  g <- .ec_data(c(0.3, 0.01, 0.6), shift = c(0, -0.02, 0), N = 3000)
  aud <- do.call(rbind, lapply(1:3, function(l) do.call(rbind, lapply(1:3,
    function(j) data.frame(z = rep(l - 1, round(500 * g$Pi[j, l])),
                           z_hat = j - 1)))))
  val <- validation_sample(aud$z, z_hat = aud$z_hat)
  set.seed(7)
  g$d$x1 <- rnorm(nrow(g$d))
  dd <- rbind(g$d, g$d)
  for (fm in list(y ~ mc(z), y ~ mc(z) + x1)) {
    fw <- suppressWarnings(mcglm(fm, data = g$d, family = binomial(),
                                 method = "sub", validation = val,
                                 weights = rep(2, nrow(g$d)),
                                 mc_control = .ec_bound))
    fd <- suppressWarnings(mcglm(fm, data = dd, family = binomial(),
                                 method = "sub", validation = val,
                                 mc_control = .ec_bound))
    expect_identical(fw$convergence$sub$status, "boundary")
    expect_equal(coef(fw, method = "sub")[-1L], coef(fd, method = "sub")[-1L],
                 tolerance = 1e-6)
  }
})

test_that("the bounded refit with covariates says why it does not apply", {
  g <- .ec_data(c(0.3, 0.01, 0.6), shift = c(0, -0.02, 0))
  y <- g$d$y
  zh <- as.integer(g$d$z) - 1L
  x <- cbind(1, seq(-1, 1, length.out = length(y)))
  rt <- .mc_range_test(y, zh, 3L, g$Pi, rep(1 / 3, 3), binomial())
  zero <- function(psi) matrix(0, length(y), 4L)
  fit <- function(...) .mcglm_bound_fit_cov(zero, x, 3L, y = y,
                                            start = numeric(4), ...)
  expect_match(fit(family = gaussian(), rt = rt)$reason, "has no bound")
  expect_match(fit(family = binomial(), rt = NULL)$reason,
               "could not be computed")
  rt_in <- rt
  rt_in$mean <- c(0.3, 0.2, 0.6)
  expect_match(fit(family = binomial(), rt = rt_in)$reason,
               "places no class mean beyond")
  expect_match(fit(family = binomial(), rt = rt)$reason, "singular")
})

test_that("the bounded linear fit says why it does not apply", {
  set.seed(3)
  n <- 3000
  zh <- sample(1:3, n, TRUE)
  E <- diag(3)[zh, ]
  M <- matrix(c(0.9, 0.05, 0.05, 0.1, 0.8, 0.1, 0.05, 0.05, 0.9), 3)
  # proxy-class means M mu0 with class 0 below 0
  mu0 <- c(-0.05, 0.3, 0.6)
  y <- drop(M %*% mu0)[zh] + rnorm(n, 0, 0.1)
  x <- matrix(1, n, 1)
  mu_of <- function(psi, fam) fam$linkinv(c(psi[3], psi[3] + psi[1:2]))
  lin_rows <- function(fam) function(psi)
    E * (y - drop(M %*% mu_of(psi, fam))[zh])

  bf <- .mcglm_bound_fit(lin_rows(binomial()), x, 3L, binomial(), y)
  expect_true(bf$ok)
  expect_equal(bf$mu_free, mu0, tolerance = 0.02)
  expect_identical(bf$at[1L], "lower")
  # the reference class at the bound: no covariance of the coefficients
  expect_true(all(is.na(bf$jac(bf$vcov_mu))))
  expect_identical(.mcglm_bound_label(list(at = rep(NA_character_, 3)),
                                      c("a", "b", "c")),
                   "no class at a bound")

  # a mean bounded below only, from a reference point at the mean of y or 1
  bp <- .mcglm_bound_fit(lin_rows(poisson()), x, 3L, poisson(), y)
  expect_true(bp$ok)
  expect_equal(bp$mu_free, mu0, tolerance = 0.02)
  y0 <- y
  y <- y - mean(y) - 1
  expect_true(.mcglm_bound_fit(lin_rows(poisson()), x, 3L, poisson(), y)$ok)
  y <- y0

  expect_match(.mcglm_bound_fit(lin_rows(gaussian()), x, 3L, gaussian(),
                                y)$reason, "has no bound")
  sq <- function(psi) E * (y - mu_of(psi, binomial())[zh]^2)
  expect_match(.mcglm_bound_fit(sq, x, 3L, binomial(), y)$reason,
               "not linear in the class means")
  two <- function(psi) E * (y - drop(M[, 1:2] %*% mu_of(psi, binomial())[1:2])[zh])
  expect_match(.mcglm_bound_fit(two, x, 3L, binomial(), y)$reason,
               "not identified")
  expect_equal(.mc_mean_range(gaussian()), c(-Inf, Inf))
  skip_if_not_installed("MASS")
  expect_equal(.mc_mean_range(MASS::negative.binomial(2)), c(0, Inf))
})

test_that("two classes beyond the range: diagnostics, summary and intervals", {
  g <- .ec_data(c(0.3, 0.01, 0.01), shift = c(0, -0.02, -0.02))
  Pi <- g$Pi
  expect_warning(
    f <- mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(),
               method = "sub", mc_control = .ec_bound),
    "'1' at 0, '2' at 0")
  dg <- diagnose_mc(f)
  expect_match(dg$problems, "class means of '1', '2' outside the range",
               all = FALSE)
  expect_output(print(dg), "class means implied by Pi")
  expect_output(print(summary(f)),
                "Class means held at a bound .*'1' at 0, '2' at 0.*them")
  expect_warning(ci <- confint(f, method = "sub", type = "inversion"),
                 "No mean of classes '1', '2'.*them")
  expect_true(all(is.na(ci[1:2, ])))

  g1 <- .ec_data(c(0.3, 0.01, 0.6), shift = c(0, -0.02, 0))
  Pi <- g1$Pi
  f1 <- suppressWarnings(mcglm(y ~ mc(z, Pi), data = g1$d,
                               family = binomial(), method = "sub",
                               mc_control = .ec_bound))
  expect_output(print(summary(f1)), "Class mean held at a bound .*it")
  expect_warning(confint(f1, method = "sub", type = "inversion"),
                 "No mean of class '1' .* it are NA")
})

test_that("a proxy without factor levels names the classes by their codes", {
  g <- .ec_data(c(0.3, 0.01, 0.6), shift = c(0, -0.02, 0))
  g$d$z <- as.integer(g$d$z) - 1L
  Pi <- g$Pi
  expect_warning(
    f <- mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(),
               method = "sub", mc_control = .ec_bound),
    "\\('1' at 0\\)")
  expect_identical(names(f$convergence$sub$at_bound), "1")
})

test_that("confint() of mcglm fits says when an interval type is unavailable", {
  g <- .ec_data(c(0.3, 0.1, 0.6))
  Pi <- g$Pi
  fg <- mcglm(y ~ mc(z, Pi), data = g$d, family = gaussian(), method = "sub")
  expect_error(confint(fg, method = "sub", type = "inversion"),
               "the mean of this family has no bound")
  fm <- fg
  fm$is_multinomial <- TRUE
  expect_error(confint(fm, method = "sub", type = "inversion"),
               "multinomial")

  g0 <- .ec_data(c(0.3, 0.01, 0.6), shift = c(0, -0.02, 0))
  Pi <- g0$Pi
  fn <- suppressWarnings(mcglm(y ~ mc(z, Pi), data = g0$d,
                               family = binomial(), method = "sub",
                               mc_control = control_mc(on_ill = "none")))
  expect_error(confint(fn, method = "sub", type = "inversion"),
               "has no estimate or covariance")
  fb <- suppressWarnings(mcglm(y ~ mc(z, Pi), data = g0$d,
                               family = binomial(), method = "sub",
                               mc_control = .ec_bound))
  fb$bound$sub$vcov_free[] <- NA_real_
  expect_error(confint(fb, method = "sub", type = "inversion"),
               "covariance of the unconstrained class means")

  fp <- fg
  fp$replicates <- list(coefficients = list(sub = matrix(NA_real_, 4, 3)))
  expect_error(confint(fp, method = "sub", type = "percentile"),
               "Fewer than 2 bootstrap replicates")
  fv <- fg
  fv$vcov <- NULL
  expect_error(confint(fv, method = "sub", type = "wald"),
               "No variance available")
})

test_that("the range test without Pi uses the per-observation rates", {
  set.seed(4)
  n <- 2000
  z <- rbinom(n, 1, 0.4)
  zh <- ifelse(z == 1, rbinom(n, 1, 0.85), rbinom(n, 1, 0.1))
  y <- rbinom(n, 1, ifelse(z == 1, 0.6, 0.2))
  rt <- .mcglm_range_test(y, zh, 2L, binomial(), NULL, NULL, NULL, NULL,
                          p01 = rep(0.1, n), p10 = rep(0.15, n))
  rt2 <- .mcglm_range_test(y, zh, 2L, binomial(), rep(2, n), NULL, NULL,
                           NULL, p01 = rep(0.1, n), p10 = rep(0.15, n))
  expect_equal(rt$mean, rt2$mean)
  expect_equal(rt$mean, c(0.2, 0.6), tolerance = 0.06)
  expect_null(.mcglm_range_test(y, zh, 2L, binomial(), NULL, NULL, NULL,
                                NULL, p01 = rep(0.1, n), p10 = NULL))
})

# K = 2 main study and an external audit
.ec_audit <- function(seed = 5L, n = 600L, nv = 300L) {
  set.seed(seed)
  z <- rbinom(n, 1, 0.4)
  zh <- ifelse(z == 1, rbinom(n, 1, 0.85), rbinom(n, 1, 0.1))
  f <- factor(sample(c("u", "v"), n, TRUE))
  d <- data.frame(y = rbinom(n, 1, plogis(-1 + z)), z = zh, f = f,
                  x1 = rnorm(n))
  za <- rbinom(nv, 1, 0.4)
  zha <- ifelse(za == 1, rbinom(nv, 1, 0.85), rbinom(nv, 1, 0.1))
  fa <- factor(sample(c("u", "v"), nv, TRUE))
  list(d = d, za = za, zha = zha, fa = fa, w = runif(nv, 1, 3),
       s = factor(sample(c("p", "q"), nv, TRUE)))
}

test_that("diagnose_mc() passes its thresholds on for mcglm fits", {
  a <- .ec_audit()
  val <- validation_sample(a$za, z_hat = a$zha)
  f <- suppressWarnings(mcglm(y ~ mc(z), data = a$d, method = "sub",
                              validation = val))
  d0 <- diagnose_mc(f)
  d1 <- diagnose_mc(f, kappa_max = 1.0001, sigma_min = 0.999,
                    min_class_n = 1e6)
  expect_gt(length(d1$problems), length(d0$problems))
})

test_that("an audit-only prevalence model gets its main-study cells from the data", {
  a <- .ec_audit()
  # ~ f + g with three of the four (f, g) cells in the audit: saturated there
  set.seed(6)
  g_of <- function(f) factor(ifelse(f == "v", "p", sample(c("p", "q"),
                                                          length(f), TRUE)),
                             levels = c("p", "q"))
  val <- validation_sample(a$za, z_hat = a$zha,
                           data = data.frame(f = a$fa, g = g_of(a$fa)))
  est <- estimate_mc(val, prevalence_formula = ~ f + g)
  d <- a$d
  d$g <- g_of(d$f)
  f <- suppressWarnings(mcglm(y ~ mc(z), data = d, method = "sub",
                              validation = est))
  expect_true(all(is.finite(coef(f, method = "sub"))))
  d$g[which(d$f == "v")[1:5]] <- "q"
  expect_error(suppressWarnings(mcglm(y ~ mc(z), data = d, method = "sub",
                                      validation = est)),
               "the main study has cell\\(s\\) .* without validation units")
})

test_that("a prevalence model without an MLE and no large coefficient", {
  V <- cbind("(Intercept)" = 1, x = c(0, 1, 2))
  alpha <- matrix(c(-8, -6), 1L)   # P(class 1) at x = 2: about 1e-9
  expect_identical(.mc_prev_no_mle(alpha, V, levels = c("a", "b")),
                   "some rows")
})

test_that("frequency weights and a prior in the prevalence intervals", {
  a <- .ec_audit()
  val <- validation_sample(a$za, z_hat = a$zha, weights = a$w,
                           data = data.frame(f = a$fa))
  dd <- rbind(a$d, a$d)
  for (src in c("em", "validation")) {
    ctl <- control_mc(prevalence = src, on_ill = "none")
    e2 <- suppressWarnings(estimate_mc(val, z_hat = a$d$z, data = a$d,
                                       main_weights = rep(2, nrow(a$d)),
                                       control = ctl))
    ed <- suppressWarnings(estimate_mc(val, z_hat = dd$z, data = dd,
                                       control = ctl))
    expect_equal(confint(e2), confint(ed), tolerance = 1e-6, label = src)
  }
  ep <- suppressWarnings(estimate_mc(
    val, z_hat = a$d$z, data = a$d, misclass_formula = ~ f,
    control = control_mc(prevalence = "em", misclass_prior = 1,
                         on_ill = "none")))
  expect_false(is.null(ep$meat_prior))
  expect_true(all(is.finite(confint(ep))))
  ez <- ep
  ez$z_hat <- integer(0)
  expect_error(confint(ez), "need the main-study proxies")
})

test_that("a prevalence prior in the cell EM", {
  a <- .ec_audit()
  val <- validation_sample(a$za, z_hat = a$zha, weights = a$w)
  e0 <- suppressWarnings(estimate_mc(val, z_hat = a$d$z, data = a$d,
                                     prevalence_formula = ~ f,
                                     control = control_mc(prevalence = "em")))
  e1 <- suppressWarnings(estimate_mc(val, z_hat = a$d$z, data = a$d,
                                     prevalence_formula = ~ f,
                                     control = control_mc(prevalence = "em",
                                                          prevalence_prior = 50)))
  p0 <- matrix(e0$map(e0$eta)$alpha, 2L)
  p1 <- matrix(e1$map(e1$eta)$alpha, 2L)
  # the prior pulls the two cells towards each other
  expect_lt(abs(diff(p1[2, ])), abs(diff(p0[2, ])))
})

test_that("target = 'main' needs the main-study proxies and uses its weights", {
  a <- .ec_audit()
  val <- validation_sample(a$za, z_hat = a$zha)
  ctl <- control_mc(estimator = "eb", target = "main")
  expect_error(estimate_mc(val, control = ctl), "needs the main-study proxies")
  e1 <- estimate_mc(val, z_hat = a$d$z, control = ctl)
  e2 <- estimate_mc(val, z_hat = a$d$z, main_weights = rep(3, nrow(a$d)),
                    control = ctl)
  expect_equal(e1$Pi, e2$Pi)
})

test_that("fractional random weights: strata, frequency weights, internal audits", {
  skip_on_cran()
  a <- .ec_audit()
  ctl <- control_mc(variance = "bootstrap", B = 3, seed = 1,
                    bootstrap = "frw", on_ill = "none")
  fit <- function(val, ...) suppressWarnings(mcglm(
    y ~ mc(z) + x1, data = a$d, method = "sub", validation = val,
    mc_control = ctl, ...))
  for (st in list(NULL, "z_hat", a$s)) {
    val <- validation_sample(a$za, z_hat = a$zha, weights = a$w, strata = st)
    expect_true(all(is.finite(fit(val)$se$sub)))
  }
  val <- validation_sample(a$za, z_hat = a$zha)
  expect_true(all(is.finite(fit(val, weights = rep(2, nrow(a$d)))$se$sub)))
  idx <- 1:200
  vi <- validation_sample(rbinom(200, 1, 0.4), index = idx,
                          weights = runif(200, 1, 2))
  expect_error(fit(vi), "does not support an internal audit with design weights")
})
