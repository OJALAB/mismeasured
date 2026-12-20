# Input checks, print methods and less common branches of the
# validation-sample code (estimate_mc(), validation_sample(), mcglm()).

.ic_data <- function(n = 400L, nv = 150L, seed = 1L, K = 2L) {
  set.seed(seed)
  x1 <- rnorm(n)
  if (K == 2L) {
    z <- rbinom(n, 1L, 0.4)
    zh <- ifelse(z == 1L, 1L - rbinom(n, 1L, 0.15), rbinom(n, 1L, 0.1))
  } else {
    z <- sample(0:2, n, TRUE)
    zh <- ifelse(runif(n) < 0.85, z, (z + sample(1:2, n, TRUE)) %% 3L)
  }
  y <- rpois(n, exp(-0.2 + 0.6 * (z > 0) + 0.4 * x1))
  idx <- seq_len(nv)
  list(df = data.frame(y = y, zh = zh, x1 = x1), z = z, zh = zh, idx = idx,
       val = validation_sample(z[idx], index = idx))
}

# ---- control_mc() and validation_sample() --------------------------------

test_that("control_mc() rejects invalid settings", {
  expect_error(control_mc(concentration = "x"), "concentration")
  expect_error(control_mc(concentration = -1), "concentration")
  expect_error(control_mc(B = 1), "B must be")
  expect_error(control_mc(kappa_max = -1), "non-negative")
  expect_error(control_mc(em_tol = NA_real_), "non-negative")
})

test_that("validation_sample() rejects malformed input", {
  expect_error(validation_sample(c(0, 1, 1), z_hat = c(0.5, 1, 1)),
               "one category label")
  expect_error(validation_sample(c(0, 1, 1), c(0, 1, 1), N = -5),
               "N must be")
  expect_error(validation_sample(c(0, 1, 1), c(0, 1, 1),
                                 data = data.frame(x = 1:2)), "one row")
  v <- validation_sample(factor(c("a", "b", "a")),
                         factor(c("b", "a", "a"), levels = c("b", "a")))
  expect_identical(v$label_order, c("a", "b"))
})

test_that("category labels and codes are checked when binding", {
  ext <- validation_sample(c("a", "b", "a", "b"), c("a", "b", "b", "b"))
  expect_error(estimate_mc(ext, levels = c("a", "a")), "distinct")
  expect_error(estimate_mc(ext, K = 3), "does not match")
  expect_error(estimate_mc(ext, z_hat = c("a", "c"), levels = c("a", "b")),
               "not among the categories")
  # character main-study proxies give the categories
  est <- estimate_mc(ext, z_hat = c("b", "a", "a"),
                     control = control_mc(on_ill = "none",
                                          prevalence = "em"))
  expect_identical(est$levels, c("a", "b"))
  neg <- validation_sample(c(-1, 0, 1), c(0, 0, 1))
  expect_error(estimate_mc(neg), "0, ..., K-1")
  num <- validation_sample(c(0, 1, 1, 0), c(0, 1, 1, 1))
  expect_identical(estimate_mc(num, K = 2,
                               control = control_mc(on_ill = "none"))$K, 2L)
})

test_that("binding checks the design of the validation sample", {
  d <- .ic_data()
  expect_error(estimate_mc(d$val), "needs the main-study proxies")
  wv <- validation_sample(d$z[d$idx], index = d$idx, weights = rep(2, 150))
  expect_error(estimate_mc(wv, z_hat = d$zh, main_weights = rep(2, 400)),
               "cannot be combined")
  st <- validation_sample(d$z[d$idx], d$zh[d$idx], strata = "z_hat",
                          N_strata = c(`0` = 300))
  expect_error(estimate_mc(st), "must name every stratum")
})

# ---- estimate_mc() --------------------------------------------------------

test_that("estimate_mc() rejects invalid arguments", {
  d <- .ic_data()
  expect_error(estimate_mc(d$val, z_hat = d$zh, control = list()),
               "control_mc")
  expect_error(mismeasured:::.estimate_mc_codes(d$val, c(d$zh[-1], 5L),
                                                c("0", "1")), "coded 0")
  expect_error(estimate_mc(d$val, z_hat = d$zh, main_weights = -1),
               "main_weights")
  expect_error(estimate_mc(d$val, z_hat = d$zh, data = d$df[1:10, ],
                           prevalence_formula = ~ x1), "one row")
})

test_that("misclass_formula: too few units for the coefficients", {
  d <- .ic_data(n = 400L, nv = 150L)
  idx <- c(which(d$z == 0)[1:140], which(d$z == 1 & d$zh == 0)[1],
           which(d$z == 1 & d$zh == 1)[1:2])
  v <- validation_sample(d$z[idx], index = idx)
  expect_error(estimate_mc(v, z_hat = d$zh, data = d$df,
                           misclass_formula = ~ x1 + I(x1^2) + I(x1^3)),
               "for 4 coefficients")
})

test_that("misclass_formula warns about separation", {
  set.seed(3)
  n <- 600
  x1 <- rnorm(n)
  z <- rbinom(n, 1, 0.5)
  zh <- ifelse(z == 0, as.integer(x1 > 1), 1L)
  zh[z == 1][1:30] <- 0L
  df <- data.frame(x1 = x1, zh = zh)
  v <- validation_sample(z, index = seq_len(n))
  msgs <- character()
  withCallingHandlers(
    estimate_mc(v, z_hat = zh, data = df, misclass_formula = ~ x1),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("separation", msgs)))
  expect_true(any(grepl("did not converge", msgs)))
})

test_that("a prevalence model can be combined with shrinkage of Pi", {
  d <- .ic_data()
  e0 <- estimate_mc(d$val, z_hat = d$zh, data = d$df,
                    prevalence_formula = ~ x1)
  e1 <- estimate_mc(d$val, z_hat = d$zh, data = d$df,
                    prevalence_formula = ~ x1,
                    control = control_mc(estimator = "eb"))
  expect_false(is.null(e1$shrinkage))
  expect_equal(unname(e1$eta[3:4]), unname(e0$eta[3:4]), tolerance = 1e-6)
  expect_output(print(e1), "Shrinkage: eb")
})

test_that("Horvitz-Thompson prevalence and singleton strata (external)", {
  d <- .ic_data()
  ext <- validation_sample(d$z[d$idx], d$zh[d$idx], estimator = "ht",
                           N = 1000)
  est <- estimate_mc(ext, control = control_mc(on_ill = "none"))
  expect_true(all(is.finite(est$vcov)))
  expect_output(print(est), "Horvitz-Thompson")
  s <- rep(c("a", "b"), c(149, 1))
  st <- validation_sample(d$z[d$idx], d$zh[d$idx], strata = s,
                          N_strata = c(a = 900, b = 10))
  est2 <- estimate_mc(st, control = control_mc(on_ill = "none"))
  expect_true(all(is.finite(est2$vcov)))
})

test_that("print.mc_estimate reports design weights and diagnostics", {
  d <- .ic_data()
  wv <- validation_sample(d$z[1:30], index = 1:30, weights = rep(4, 30))
  est <- estimate_mc(wv, z_hat = d$zh, control = control_mc(on_ill = "none",
                                                            min_class_n = 50))
  expect_output(print(est), "design weights")
  expect_output(print(est), "Diagnostics: true categor")
})

# ---- diagnose_mc(), suggest_merge(), merge_levels() ------------------------

test_that("diagnose_mc() handles degenerate estimates", {
  expect_error(diagnose_mc(1), "needs an object")
  d <- .ic_data()
  est <- estimate_mc(d$val, z_hat = d$zh)
  est$Pi <- matrix(c(1, 0, 1, 0), 2L)   # singular: equal columns
  est$levels <- NULL
  est$prevalence$boundary <- TRUE
  dg <- diagnose_mc(est, min_class_n = 1e6)
  expect_identical(dg$kappa, Inf)
  expect_match(paste(dg$problems, collapse = "; "), "categories '0', '1'")
  expect_match(paste(dg$problems, collapse = "; "), "boundary")
  expect_named(dg$n_class, c("0", "1"))
  expect_warning(mismeasured:::.mc_on_ill(dg, "regularize"), "boundary")
})

test_that("suggest_merge() edge cases and printing", {
  expect_error(suggest_merge(1), "needs an object")
  set.seed(1501)
  lev <- c("a", "b", "c", "d")
  Pi <- matrix(c(0.90, 0.04, 0.03, 0.03, 0.04, 0.47, 0.45, 0.04,
                 0.04, 0.45, 0.47, 0.04, 0.03, 0.03, 0.04, 0.90), 4L)
  z <- sample.int(4L, 600, TRUE) - 1L
  zh <- vapply(z, function(k) sample.int(4L, 1L, prob = Pi[, k + 1L]) - 1L, 0L)
  est <- estimate_mc(validation_sample(lev[z + 1L], lev[zh + 1L]),
                     control = control_mc(on_ill = "none"))
  # no two categories share a group: nothing to merge
  none <- suggest_merge(est, groups = 1:4)
  expect_identical(nrow(none$steps), 1L)
  # merges within groups leave b and c confused
  sg <- suggest_merge(est, groups = c(1, 1, 2, 2), max_merges = 2)
  expect_output(print(sg), "within groups")
  expect_output(print(suggest_merge(est, max_merges = 0)),
                "still flag a problem")
  # down to two categories
  s2 <- suggest_merge(est, max_merges = 2, alpha = 0)
  expect_identical(tail(s2$steps$K, 1), 2L)
  expect_identical(
    mismeasured:::.mc_conditioning(matrix(c(1, 0, 1, 0), 2L))$kappa, Inf)
  expect_identical(mismeasured:::.mc_homogeneity_p(c(5, 0), c(3, 0)), 1)
})

test_that("merge_levels() recodes factors and labelled validation samples", {
  v <- validation_sample(factor(c("a", "b", "c")), factor(c("a", "c", "c")))
  m <- c(a = "a", b = "b+c", c = "b+c")
  mv <- merge_levels(v, m)
  expect_identical(mv$label_order, c("a", "b+c"))
  f <- merge_levels(factor(c("c", "a"), levels = c("c", "b", "a")), m)
  expect_identical(levels(f), c("b+c", "a"))
})

test_that("shrinkage targets: a supplied matrix and grouped log-linear fits", {
  d <- .ic_data(K = 3L, n = 600L, nv = 200L)
  T0 <- matrix(c(0.8, 0.1, 0.1, 0.1, 0.8, 0.1, 0.1, 0.1, 0.8), 3L)
  em <- estimate_mc(d$val, z_hat = d$zh,
                    control = control_mc(estimator = "eb", target = "matrix",
                                         target_matrix = T0))
  expect_equal(em$shrinkage$T, T0)
  el <- estimate_mc(d$val, z_hat = d$zh,
                    control = control_mc(estimator = "eb",
                                         target = "loglinear",
                                         groups = c(1, 1, 2)))
  expect_equal(colSums(el$shrinkage$T), rep(1, 3))
  expect_error(estimate_mc(d$val, z_hat = d$zh,
                           control = control_mc(estimator = "eb",
                                                target = "groups",
                                                groups = c(1, 2))),
               "each of the K categories")
})

# ---- prevalence and covariate-check helpers ------------------------------

test_that("prevalence and covariate-check helpers handle degenerate input", {
  Pi <- matrix(0.5, 2, 2)
  expect_equal(sum(mismeasured:::.mc_prevalence_em(c(0.5, 0.5), Pi)$pi), 1)
  Pi2 <- matrix(c(0.9, 0.1, 0.2, 0.8), 2)
  expect_equal(mismeasured:::.mc_prevalence_em(c(0.95, 0.05), Pi2)$pi[2], 0,
               tolerance = 1e-4)
  z <- rep(0:1, 20)
  expect_null(mismeasured:::.mc_independence_test(z, matrix(1, 40, 1), 2L))
  set.seed(5)
  it <- mismeasured:::.mc_independence_test(z, cbind(1, rnorm(40)), 2L)
  expect_true(it$p.value > 0 && it$p.value <= 1)
  expect_null(mismeasured:::.mc_test_columns(cbind(1, rep(2, 40))))
  expect_null(mismeasured:::.mc_misclass_test(z, z, matrix(1, 40, 1), 2L))
  # x constant within the true class 0
  x <- ifelse(z == 0, 1, rnorm(40))
  zh <- ifelse(runif(40) < 0.3, 1 - z, z)
  mt <- mismeasured:::.mc_misclass_test(z, zh, cbind(x), 2L)
  expect_identical(mt$note[1], "covariates constant within the class")
})

test_that("K = 3: the misclassification check suggests misclass_formula", {
  set.seed(7)
  n <- 3000
  x1 <- rnorm(n)
  z <- sample(0:2, n, TRUE)
  err <- runif(n) < plogis(-2 + 1.5 * x1)
  zh <- ifelse(err, (z + 1L) %% 3L, z)
  df <- data.frame(y = rpois(n, exp(0.3 * z + 0.2 * x1)), zh = factor(zh),
                   x1 = x1)
  idx <- 1:900
  expect_warning(
    mcglm(y ~ mc(zh) + x1, data = df, method = "cs_akn",
          validation = validation_sample(as.character(z[idx]), index = idx)),
    "consider misclass_formula = ~ x1")
})

# ---- mcglm() --------------------------------------------------------------

test_that("mcglm() argument checks with per-observation rates and validation", {
  d <- .ic_data()
  expect_error(mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub",
                     validation = d$val, mc_control = list()), "control_mc")
  d3 <- .ic_data(K = 3L)
  expect_error(mcglm(d3$df$y, z_hat = d3$zh, x = cbind(1, d3$df$x1),
                     method = "cs", p01 = rep(0.1, 400)), "K = 2 only")
  expect_error(mcglm(d3$df$y, z_hat = d3$zh, x = cbind(1, d3$df$x1),
                     method = "cs"), "supply Pi and pi_z")
  yc <- sample(0:2, 400, TRUE)
  expect_error(mcglm(yc, z_hat = d$zh, x = cbind(1, d$df$x1),
                     family = "multinomial", method = "naive",
                     p01 = rep(0.1, 400), p10 = 0.1, pi_z = 0.4),
               "Per-observation p01, p10 or pi_z are not supported for family")
  expect_error(mcglm(yc, z_hat = d$zh, x = cbind(1, d$df$x1),
                     family = "multinomial", method = "onestep",
                     fix_omega = TRUE, validation = d$val),
               "not supported for family = 'multinomial'")
  expect_error(mcglm(d$df$y, z_hat = d$zh, x = cbind(1, d$df$x1),
                     family = "gaussian", method = "onestep",
                     fix_omega = TRUE, homoskedastic = FALSE,
                     validation = d$val),
               "homoskedastic = TRUE")
  expect_error(mcglm(d$df$y + 0.5, z_hat = d$zh, x = cbind(1, d$df$x1),
                     method = "ec", p01 = 0.1, p10 = 0.15, pi_z = 0.4),
               "count response")
})

test_that("an estimate_mc() object must belong to the fitted data", {
  d <- .ic_data()
  est <- estimate_mc(d$val, z_hat = d$zh, data = d$df,
                     prevalence_formula = ~ x1)
  expect_error(mcglm(y ~ mc(zh) + x1, data = d$df[1:300, ], method = "sub",
                     validation = est), "covariates for 400 main-study rows")
  ext <- validation_sample(d$z[d$idx], d$zh[d$idx], data = d$df[d$idx, ])
  e2 <- estimate_mc(ext, z_hat = d$zh[1:300], data = d$df[1:300, ],
                    prevalence_formula = ~ x1)
  expect_error(mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub",
                     validation = e2), "but the model has 400")
  e3 <- estimate_mc(d$val, z_hat = d$zh, main_weights = rep(2, 400))
  expect_error(mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub",
                     validation = e3), "different main-study weights")
  d3 <- .ic_data(K = 3L)
  e4 <- estimate_mc(d3$val, z_hat = d3$zh, control = control_mc(on_ill = "none"))
  expect_error(mcglm(d$df$y, z_hat = d$zh, x = cbind(1, d$df$x1),
                     method = "sub", validation = e4), "K = 3")
})

test_that("printing a frequency-weighted fit shows the weight total", {
  d <- .ic_data()
  f <- mcglm(y ~ mc(zh) + x1, data = d$df, method = c("naive", "bca"),
             p01 = 0.1, p10 = 0.15, pi_z = 0.4, weights = rep(2, 400))
  expect_output(print(f), "frequency weights sum to 800")
})

test_that("iterated bca/bcm propagate the estimated probabilities", {
  d <- .ic_data(n = 800L, nv = 300L)
  f <- mcglm(y ~ mc(zh) + x1, data = d$df, method = c("bca", "bcm"),
             iterate = TRUE, validation = d$val,
             mc_control = control_mc(covariate_check = "none"))
  expect_true(all(is.finite(unlist(f$se))))
})

# ---- replicate variances -------------------------------------------------

test_that("bootstrap: matrix interface, frequency weights and no seed", {
  d <- .ic_data()
  f <- mcglm(d$df$y, z_hat = d$zh, x = cbind(1, d$df$x1),
             method = c("naive", "sub"), weights = rep(1:2, 200),
             validation = d$val,
             mc_control = control_mc(variance = "bootstrap", B = 5,
                                     covariate_check = "none"))
  expect_true(all(is.finite(f$se$sub)))
  s <- c(rep("a", 75), rep("b", 75))
  vs <- validation_sample(d$z[d$idx], index = d$idx, strata = s,
                          weights = rep(2, 150))
  f2 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = c("naive", "sub"),
              validation = vs,
              mc_control = control_mc(variance = "bootstrap", B = 4))
  expect_true(all(is.finite(f2$se$sub)))
})

test_that("posterior variance: errors, em prevalence, shrinkage and K = 3", {
  d <- .ic_data()
  ext <- validation_sample(d$z[d$idx], d$zh[d$idx], data = d$df[d$idx, ])
  expect_error(mcglm(y ~ mc(zh) + x1, data = d$df, method = "sub",
                     validation = ext, misclass_formula = ~ x1,
                     prevalence_formula = ~ x1,
                     mc_control = control_mc(variance = "posterior")),
               "constant misclassification")
  post <- function(...) control_mc(variance = "posterior", B = 5, seed = 1,
                                   ...)
  f1 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = c("naive", "sub"),
              validation = ext, mc_control = post(prevalence = "em"))
  expect_true(all(is.finite(f1$se$sub)))
  f2 <- mcglm(y ~ mc(zh) + x1, data = d$df, method = c("naive", "sub"),
              validation = ext, mc_control = post(estimator = "eb"))
  expect_true(all(is.finite(f2$se$sub)))
  d3 <- .ic_data(K = 3L, n = 600L, nv = 300L)
  e3 <- validation_sample(d3$z[d3$idx], d3$zh[d3$idx])
  d3$df$zh <- factor(d3$df$zh)
  f3 <- suppressWarnings(
    mcglm(y ~ mc(zh) + x1, data = d3$df, method = c("naive", "sub"),
          validation = e3, mc_control = post()))
  expect_true(all(is.finite(f3$se$sub)))
})
