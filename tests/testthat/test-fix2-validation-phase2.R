# Two-phase variance of internal audits in the regression stacks, the
# Poisson-sampling declaration of an external Horvitz-Thompson audit, and
# the null fit of the transport test with an unseen error type.

.f2_bin <- function(n = 1500L, seed = 101L) {
  set.seed(seed)
  x <- rnorm(n)
  z <- rbinom(n, 1, 0.3)
  zh <- ifelse(z == 1, rbinom(n, 1, 0.8), rbinom(n, 1, 0.1))
  y <- 0.5 + z - 0.5 * x + rnorm(n)
  idx <- c(sample(which(zh == 0), 250L), sample(which(zh == 1), 250L))
  list(df = data.frame(y = y, z = zh, x = x), z = z, zh = zh, idx = idx)
}

test_that("il_feedback = 0 gives the audit's Pi with estimate_mc()'s two-phase standard errors", {
  s <- .f2_bin()
  val <- validation_sample(z = s$z[s$idx], index = s$idx, strata = "z_hat")
  fit <- suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df, family = "gaussian",
                                method = "il", validation = val,
                                mc_control = control_mc(il_feedback = 0)))
  est <- estimate_mc(val, z_hat = s$zh)
  nu <- fit$nuisance$il
  expect_equal(unname(nu$eta[1:2]), unname(est$eta[1:2]), tolerance = 1e-6)
  # the unit-level meat gave 0.0138 and 0.0373 here (0.0122 and 0.0350)
  expect_equal(unname(sqrt(diag(nu$vcov))[1:2]),
               unname(sqrt(diag(est$vcov))[1:2]), tolerance = 1e-3)
})

test_that("stacked sandwiches of an internal stratified audit use the two-phase meat", {
  s <- .f2_bin()
  val_s <- validation_sample(z = s$z[s$idx], index = s$idx, strata = "z_hat")
  # the same design weights given as unit-level inclusion probabilities
  # keep the unit-level (Poisson-sampling) meat
  d <- ifelse(s$zh[s$idx] == 0, sum(s$zh == 0), sum(s$zh == 1)) / 250
  val_w <- validation_sample(z = s$z[s$idx], index = s$idx, weights = d)
  m <- c("bca", "cs", "cs_akn", "sub", "ec")
  ctl <- control_mc(beta_equation = "weighted")
  fs <- suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df, family = "gaussian",
                               method = m, validation = val_s,
                               mc_control = ctl))
  fw <- suppressWarnings(mcglm(y ~ mc(z) + x, data = s$df, family = "gaussian",
                               method = m, validation = val_w,
                               mc_control = ctl))
  for (k in m) {
    expect_equal(coef(fs, method = k), coef(fw, method = k), tolerance = 1e-8)
    r <- sqrt(diag(vcov(fs, method = k))) / sqrt(diag(vcov(fw, method = k)))
    expect_true(all(r <= 1 + 1e-8), info = k)
    expect_true(all(r > 0.9), info = k)
  }
  # the corrected score of cs_akn has a non-zero mean in the proxy strata
  r <- sqrt(diag(vcov(fs, method = "cs_akn"))) /
    sqrt(diag(vcov(fw, method = "cs_akn")))
  expect_lt(min(r), 0.999)
})

test_that("an internal simple random audit keeps calibrated standard errors (simulation)", {
  skip_on_cran()
  one <- function(i) {
    set.seed(8000 + i)
    n <- 800L
    x <- rnorm(n)
    z <- rbinom(n, 1, 0.3)
    zh <- ifelse(z == 1, rbinom(n, 1, 0.8), rbinom(n, 1, 0.1))
    y <- 0.5 + z - 0.5 * x + rnorm(n)
    idx <- c(sample(which(zh == 0), 150L), sample(which(zh == 1), 150L))
    val <- validation_sample(z = z[idx], index = idx, strata = "z_hat")
    f <- suppressWarnings(mcglm(y ~ mc(z) + x,
                                data = data.frame(y = y, z = zh, x = x),
                                family = "gaussian", method = c("cs", "sub"),
                                validation = val))
    c(coef(f, method = "cs")[1], coef(f, method = "sub")[1],
      sqrt(diag(vcov(f, method = "cs")))[1],
      sqrt(diag(vcov(f, method = "sub")))[1])
  }
  r <- t(vapply(seq_len(150L), one, numeric(4)))
  ratio <- colMeans(r[, 3:4]) / apply(r[, 1:2], 2, sd)
  expect_true(all(ratio > 0.85 & ratio < 1.2))
})

test_that("validation_sample(sampling = 'poisson') gives the Poisson-sampling HT variance", {
  set.seed(303)
  N <- 5000L
  zf <- rbinom(N, 1, 0.3)
  zhf <- ifelse(zf == 1, rbinom(N, 1, 0.8), rbinom(N, 1, 0.1))
  pr <- ifelse(zhf == 0, 0.03, 0.10)
  s <- which(runif(N) < pr)
  d <- 1 / pr[s]
  vp <- validation_sample(zf[s], zhf[s], weights = d, estimator = "ht", N = N,
                          sampling = "poisson")
  vf <- validation_sample(zf[s], zhf[s], weights = d, estimator = "ht", N = N)
  expect_output(print(vp), "Poisson sampling")
  ep <- estimate_mc(vp, K = 2)
  ef <- estimate_mc(vf, K = 2)
  expect_equal(ep$eta, ef$eta)
  pih <- sum(d * zf[s]) / N
  expect_equal(unname(ep$eta[3]), pih)
  # N independent frame units: 1(drawn) d z - pi each
  se_hand <- sqrt((sum((d * zf[s] - pih)^2) + (N - length(s)) * pih^2)) / N
  expect_equal(unname(sqrt(diag(ep$vcov))[3]), se_hand, tolerance = 1e-6)
  expect_gt(sqrt(diag(ep$vcov))[3], 1.1 * sqrt(diag(ef$vcov))[3])
  # ratios are unaffected: Pi, and everything under Hajek
  expect_equal(diag(ep$vcov)[1:2], diag(ef$vcov)[1:2])
  hp <- estimate_mc(validation_sample(zf[s], zhf[s], weights = d,
                                      sampling = "poisson"), K = 2)
  hf <- estimate_mc(validation_sample(zf[s], zhf[s], weights = d), K = 2)
  expect_equal(hp$vcov, hf$vcov)
  # the score of the estimate is zero and the stacked sandwiches accept it
  expect_lt(max(abs(ep$score(ep$eta))), 1e-8)
  n <- 1000L
  x <- rnorm(n)
  z <- rbinom(n, 1, 0.3)
  zh <- ifelse(z == 1, rbinom(n, 1, 0.8), rbinom(n, 1, 0.1))
  df <- data.frame(y = 0.5 + z - 0.5 * x + rnorm(n), z = zh, x = x)
  fp <- mcglm(y ~ mc(z) + x, data = df, family = "gaussian",
              method = c("sub", "cs"), validation = vp)
  ff <- mcglm(y ~ mc(z) + x, data = df, family = "gaussian",
              method = c("sub", "cs"), validation = vf)
  expect_equal(coef(fp, method = "sub"), coef(ff, method = "sub"))
  expect_true(all(diag(vcov(fp, method = "sub")) >=
                    diag(vcov(ff, method = "sub")) - 1e-12))
  expect_true(all(is.finite(diag(vcov(fp, method = "cs")))))
})

test_that("sampling = 'poisson' is checked", {
  z <- c(0, 1, 0, 1, 1, 0)
  expect_error(validation_sample(z, index = 1:6, weights = rep(2, 6),
                                 sampling = "poisson"), "external")
  expect_error(validation_sample(z, z, sampling = "poisson"), "design weights")
  expect_error(validation_sample(z, z, weights = rep(2, 6), estimator = "ht",
                                 sampling = "poisson"), "frame size")
  expect_error(validation_sample(z, z, weights = rep(2, 6),
                                 strata = rep(c("a", "b"), 3),
                                 sampling = "poisson"), "no strata")
  expect_identical(validation_sample(z, z)$sampling, "fixed")
})

test_that("the transport test finds its null fit when the audit missed an error type", {
  Pi <- matrix(c(.93, .05, .02, .04, .93, .03, .02, .06, .92), 3, 3)
  gen <- function(n) {
    z <- sample(0:2, n, TRUE, c(.4, .35, .25))
    zh <- vapply(z, function(k) sample(0:2, 1, prob = Pi[, k + 1]), 0L)
    list(z = z, zh = zh)
  }
  set.seed(39)
  a <- gen(300)
  m <- gen(2000)
  x <- rnorm(2000)
  y <- 0.5 + c(0, 1.5, -1.2)[m$z + 1] - 0.5 * x + rnorm(2000)
  expect_true(any(table(factor(a$zh, 0:2), factor(a$z, 0:2)) == 0))
  fit <- suppressWarnings(mcglm(
    y ~ mc(z) + x, data = data.frame(y = y, z = m$zh, x = x),
    family = "gaussian", method = "il",
    validation = validation_sample(z = a$z, z_hat = a$zh),
    mc_control = control_mc(il_feedback = 0)))
  # the restricted fit sits at Pi = 0 for that type; the joint fit used to
  # fail from there and the test fell back on the restricted fit
  expect_identical(fit$transport_test$evaluated, "null")
  expect_gt(fit$transport_test$p_value, 0.05)
})

test_that("posterior draws of an HT prevalence are centred on it and follow the declared design", {
  set.seed(31)
  N <- 20000L
  zf <- rbinom(N, 1, 0.3)
  zhf <- ifelse(zf == 1, rbinom(N, 1, 0.8), rbinom(N, 1, 0.1))
  pr <- ifelse(zhf == 0, 0.01, 0.04)
  s <- which(runif(N) < pr)
  d <- 1 / pr[s]
  draws <- function(e) {
    set.seed(1)
    t(replicate(600, mismeasured:::.mc_posterior_draw(e, list(K = 2))$pi))
  }
  for (smp in c("fixed", "poisson")) {
    e <- estimate_mc(validation_sample(zf[s], zhf[s], weights = d,
                                       estimator = "ht", N = N,
                                       sampling = smp), K = 2)
    dr <- draws(e)
    se <- sqrt(diag(e$vcov))[3]
    expect_equal(rowSums(dr), rep(1, nrow(dr)))
    # centred on the HT estimate (the draws were Hajek ratios, 0.5-0.7
    # standard errors away), with its standard error
    expect_lt(abs(mean(dr[, 2]) - e$pi[2]), 0.15 * se)
    expect_equal(sd(dr[, 2]), unname(se), tolerance = 0.1)
  }
  # Hajek: ratio draws as before
  e <- estimate_mc(validation_sample(zf[s], zhf[s], weights = d), K = 2)
  dr <- draws(e)
  expect_equal(sd(dr[, 2]), unname(sqrt(diag(e$vcov))[3]), tolerance = 0.1)
})

test_that("bootstrap replicates of a Poisson-sampled audit have a random size", {
  set.seed(32)
  N <- 20000L
  zf <- rbinom(N, 1, 0.3)
  zhf <- ifelse(zf == 1, rbinom(N, 1, 0.8), rbinom(N, 1, 0.1))
  pr <- ifelse(zhf == 0, 0.01, 0.04)
  s <- which(runif(N) < pr)
  d <- 1 / pr[s]
  vp <- validation_sample(zf[s], zhf[s], weights = d, estimator = "ht", N = N,
                          sampling = "poisson")
  vf <- validation_sample(zf[s], zhf[s], weights = d, estimator = "ht", N = N)
  set.seed(2)
  np <- replicate(50, mismeasured:::.mc_resample_validation(vp, NULL)$n)
  nf <- replicate(50, mismeasured:::.mc_resample_validation(vf, NULL)$n)
  expect_true(all(nf == vf$n))
  expect_gt(sd(np), 5)
  expect_identical(mismeasured:::.mc_resample_validation(vp, NULL)$sampling,
                   "poisson")
  e <- estimate_mc(vp, K = 2)
  set.seed(3)
  bt <- replicate(300, estimate_mc(
    mismeasured:::.mc_resample_validation(vp, NULL), K = 2)$eta[3])
  fw <- replicate(300, estimate_mc(
    mismeasured:::.mc_frw_validation(vp, e$validation), K = 2)$eta[3])
  se <- unname(sqrt(diag(e$vcov))[3])
  expect_equal(sd(bt), se, tolerance = 0.15)
  expect_equal(sd(fw), se, tolerance = 0.15)
})
