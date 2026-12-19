# --------------------------------------------------------------------------
# bca/bcm standard errors at fixed misclassification probabilities.
#
# The default variance used to be the drifting-regime sandwich (the naive
# A^{-1} C A^{-1}), which is too small unless the error rates are a few
# percent, and vcov_corrected = TRUE left out the dependence of the
# estimated information on the naive estimate. Both are now the sandwich of
# the estimating equations of bca/bcm stacked with the naive score.
# --------------------------------------------------------------------------

.bcv_sim <- function(n, K = 2, family = "poisson", seed = 1) {
  set.seed(seed)
  if (K == 2) {
    Pi <- matrix(c(.85, .15, .20, .80), 2, 2)
    pz <- c(.7, .3)
    gam <- c(0, 1)
  } else {
    Pi <- matrix(c(.80, .15, .05, .10, .75, .15, .08, .12, .80), 3, 3)
    pz <- c(.5, .3, .2)
    gam <- c(0, .7, -.6)
  }
  z <- sample(0:(K - 1), n, TRUE, pz)
  zh <- vapply(z, function(k) sample(0:(K - 1), 1, prob = Pi[, k + 1]), 0L)
  x1 <- rnorm(n)
  eta <- gam[z + 1] + 0.3 + 0.5 * x1
  y <- switch(family, poisson = rpois(n, exp(eta)),
              binomial = rbinom(n, 1, plogis(eta - 0.8)),
              gaussian = rnorm(n, eta))
  list(y = y, z_hat = zh, x = cbind(1, x1), Pi = Pi,
       pi_z = if (K == 2) pz[2] else pz, K = K)
}

# Independent stacked M-estimation sandwich in (psi_naive, psi_bc): rows
# coded here from the definitions, Jacobian by central differences of their
# column means.
.bcv_stacked <- function(d, fam, type, fit, iterate = FALSE) {
  ns <- asNamespace("mismeasured")
  K <- d$K
  xi <- ns$.mcglm_build_xi_hat(d$z_hat, d$x, K)
  p <- ncol(xi)
  Pi <- d$Pi
  pz <- if (K == 2) c(1 - d$pi_z, d$pi_z) else d$pi_z
  drift <- function(b) ns$.mcglm_compute_m_multi(b, d$x, K, fam$linkinv, Pi,
                                                 pz)
  rows <- function(th) {
    bn <- th[1:p]
    b <- th[p + 1:p]
    dd <- b - bn
    u <- xi * (d$y - fam$linkinv(drop(xi %*% bn)))
    Id <- xi * (fam$mu.eta(drop(xi %*% bn)) * drop(xi %*% dd))
    h <- if (type == "bca") {
      Id + drift(if (iterate) b else bn)
    } else {
      e <- 1e-5
      Id + (drift(bn + e * dd) - drift(bn - e * dd)) / (2 * e) -
        (u - drift(bn))
    }
    cbind(u, h)
  }
  th <- c(unname(fit$coefficients$naive), unname(fit$coefficients[[type]]))
  n <- length(d$y)
  J <- vapply(seq_along(th), function(k) {
    e <- replace(numeric(length(th)), k, 1e-5)
    (colMeans(rows(th + e)) - colMeans(rows(th - e))) / 2e-5
  }, numeric(length(th)))
  Ji <- solve(J)
  V <- Ji %*% (crossprod(rows(th)) / n) %*% t(Ji) / n
  list(V = V[p + 1:p, p + 1:p], zero = max(abs(colMeans(rows(th)))))
}

test_that("vcov_corrected = TRUE is the default of mcglm() and mclm()", {
  expect_true(formals(mcglm)$vcov_corrected)
  expect_true(formals(mclm)$vcov_corrected)
})

test_that("bca/bcm vcov equals an independent stacked sandwich (K = 2, 3)", {
  for (K in 2:3) for (f in c("poisson", "binomial")) {
    d <- .bcv_sim(3000, K = K, family = f, seed = 10 + K)
    fam <- get(f)()
    fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = f,
                 method = c("naive", "bca", "bcm"), Pi = d$Pi, pi_z = d$pi_z)
    for (type in c("bca", "bcm")) {
      ref <- .bcv_stacked(d, fam, type, fit)
      expect_lt(ref$zero, 1e-6)
      expect_equal(unname(fit$vcov[[type]]), ref$V, tolerance = 1e-4,
                   info = paste(f, K, type))
    }
  }
})

test_that("the default bca/bcm SE exceeds the drifting-regime SE at fixed rates", {
  d <- .bcv_sim(3000, K = 2, family = "poisson", seed = 3)
  a <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
             method = c("naive", "bca", "bcm"), Pi = d$Pi, pi_z = d$pi_z)
  b <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
             method = c("naive", "bca", "bcm"), Pi = d$Pi, pi_z = d$pi_z,
             vcov_corrected = FALSE)
  expect_equal(a$coefficients, b$coefficients)
  # drifting regime: the naive sandwich at the naive estimate
  expect_equal(b$vcov$bca, b$vcov$naive)
  expect_equal(b$vcov$bcm, b$vcov$naive)
  expect_gt(a$se$bcm[["gamma"]], 1.2 * b$se$bcm[["gamma"]])
  expect_gt(a$se$bca[["gamma"]], 1.1 * b$se$bca[["gamma"]])
})

test_that("iterated bcm is cs, with the cs sandwich; iterated bca is stacked", {
  d <- .bcv_sim(3000, K = 3, family = "poisson", seed = 5)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
               method = c("naive", "bca", "bcm", "cs"), Pi = d$Pi,
               pi_z = d$pi_z, iterate = TRUE)
  expect_equal(fit$coefficients$bcm, fit$coefficients$cs, tolerance = 1e-6)
  expect_equal(fit$vcov$bcm, fit$vcov$cs, tolerance = 1e-6)
  expect_true(fit$convergence$bca$converged)
  expect_true(fit$convergence$bcm$converged)
  ref <- .bcv_stacked(d, poisson(), "bca", fit, iterate = TRUE)
  expect_lt(ref$zero, 1e-6)
  expect_equal(unname(fit$vcov$bca), ref$V, tolerance = 1e-4)

  # identity link: the bca fixed point is the cs root
  g <- .bcv_sim(2000, K = 2, family = "gaussian", seed = 6)
  fg <- mcglm(g$y, z_hat = g$z_hat, x = g$x, family = "gaussian",
              method = c("naive", "bca", "bcm", "cs"), Pi = g$Pi,
              pi_z = g$pi_z, iterate = TRUE)
  expect_equal(fg$coefficients$bca, fg$coefficients$cs, tolerance = 1e-6)
  expect_equal(fg$se$bca, fg$se$cs, tolerance = 1e-3)
})

test_that("one-step fits record no bca/bcm convergence entry", {
  d <- .bcv_sim(500, K = 2, family = "poisson", seed = 7)
  fit <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
               method = c("naive", "bca", "bcm"), Pi = d$Pi, pi_z = d$pi_z)
  expect_null(fit$convergence$bca)
  expect_null(fit$convergence$bcm)
})

test_that("frequency weights equal expanded data for the bca/bcm variance", {
  d <- .bcv_sim(400, K = 2, family = "poisson", seed = 8)
  w <- rep(1:2, length.out = 400)
  idx <- rep(seq_len(400), w)
  for (it in c(FALSE, TRUE)) {
    fw <- mcglm(d$y, z_hat = d$z_hat, x = d$x, family = "poisson",
                method = c("naive", "bca", "bcm"), Pi = d$Pi, pi_z = d$pi_z,
                weights = w, iterate = it)
    fl <- mcglm(d$y[idx], z_hat = d$z_hat[idx], x = d$x[idx, ],
                family = "poisson", method = c("naive", "bca", "bcm"),
                Pi = d$Pi, pi_z = d$pi_z, iterate = it)
    expect_equal(fw$vcov$bca, fl$vcov$bca, tolerance = 1e-8)
    expect_equal(fw$vcov$bcm, fl$vcov$bcm, tolerance = 1e-8)
  }
})

test_that("an iterated bcm without a root is NA with a warning, not a diverged value", {
  set.seed(1)
  n <- 150
  z <- rbinom(n, 1, 0.5)
  zh <- ifelse(z == 1, rbinom(n, 1, 0.7), rbinom(n, 1, 0.3))
  y <- rbinom(n, 1, ifelse(z == 1, 0.97, 0.03))
  call <- function(...)
    mcglm(y, z_hat = zh, x = matrix(1, n, 1), family = "binomial",
          method = c("naive", "bca", "bcm", "cs"), p01 = 0.3, p10 = 0.3,
          pi_z = 0.5, iterate = TRUE, ...)
  w <- character()
  fit <- withCallingHandlers(call(), warning = function(e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart("muffleWarning")
  })
  expect_true(anyNA(fit$coefficients$cs))
  expect_true(all(is.na(fit$coefficients$bcm)))
  expect_true(all(is.na(fit$vcov$bcm)))
  expect_false(fit$convergence$bcm$converged)
  expect_true(any(grepl("iteration of 'bcm'.*did not converge", w)))
  # the one-step corrections are still returned
  one <- suppressWarnings(mcglm(y, z_hat = zh, x = matrix(1, n, 1),
                                family = "binomial",
                                method = c("naive", "bca", "bcm"),
                                p01 = 0.3, p10 = 0.3, pi_z = 0.5))
  expect_true(all(is.finite(one$coefficients$bcm)))
  expect_error(suppressWarnings(
    call(mc_control = control_mc(on_no_root = "error"))),
    "no root|did not converge")
})

test_that("bca/bcm standard errors are calibrated at fixed rates (Monte Carlo)", {
  skip_on_cran()
  set.seed(2026)
  R <- 150
  n <- 1500
  Pi <- matrix(c(.85, .15, .20, .80), 2, 2)
  res <- vapply(seq_len(R), function(i) {
    z <- rbinom(n, 1, 0.3)
    zh <- ifelse(z == 1, rbinom(n, 1, .80), rbinom(n, 1, .15))
    x1 <- rnorm(n)
    y <- rpois(n, exp(z - 0.5 + 0.7 * x1))
    a <- mcglm(y, z_hat = zh, x = cbind(1, x1), family = "poisson",
               method = c("naive", "bca", "bcm"), Pi = Pi, pi_z = 0.3)
    b <- .mcglm_vcov_naive(unname(a$coefficients$naive), y, a$xi_hat,
                           "poisson")
    c(a$coefficients$bca[1], a$coefficients$bcm[1], a$se$bca[1], a$se$bcm[1],
      sqrt(b[1, 1]))
  }, numeric(5))
  ratio <- function(se, est) mean(res[se, ]) / sd(res[est, ])
  expect_gt(ratio(3, 1), 0.85)
  expect_lt(ratio(3, 1), 1.15)
  expect_gt(ratio(4, 2), 0.85)
  expect_lt(ratio(4, 2), 1.15)
  # the drifting-regime SE is too small here
  expect_lt(ratio(5, 2), 0.85)
})
