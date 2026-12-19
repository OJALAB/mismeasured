# Covariance of the empirical-Bayes estimate of Pi: the target and the
# concentration are estimated from the audit and enter the influence
# function (they used to be held fixed, which sent the standard errors to
# zero as the estimate approached its target).

.fx_draw <- function(nv, Pi, pi0, seed) {
  set.seed(seed)
  K <- nrow(Pi)
  z <- sample.int(K, nv, TRUE, pi0) - 1L
  zh <- vapply(z, function(k) sample.int(K, 1L, prob = Pi[, k + 1L]) - 1L, 0L)
  list(z = z, zh = zh)
}
.fx_sym <- function(K = 3L, acc = 0.8) {
  Pi <- matrix((1 - acc) / (K - 1L), K, K)
  diag(Pi) <- acc
  Pi
}

test_that("eb standard errors do not collapse at the concentration's bound", {
  # the truth is the pooled target: the concentration runs to its bound and
  # the estimate equals the target, whose sampling error is that of the
  # pooled accuracy
  d <- .fx_draw(300L, .fx_sym(), c(0.5, 0.3, 0.2), 1L)
  est <- estimate_mc(validation_sample(d$z, d$zh),
                     control = control_mc(estimator = "eb", on_ill = "none"))
  skip_if(est$shrinkage$c_boundary != "upper", "concentration not at its bound")
  expect_equal(est$shrinkage$c, 1e6)
  a <- mean(d$z == d$zh)                       # pooled accuracy
  se_a <- sqrt(a * (1 - a) / 300)
  se <- sqrt(diag(est$vcov))[est$blocks$Pi]
  # off-diagonal cells (1 - a) / 2, diagonal cells a
  expect_equal(unname(se[c("Pi[1,0]", "Pi[2,0]", "Pi[2,1]", "Pi[1,2]")]),
               rep(se_a / 2, 4L), tolerance = 1e-3)
  expect_equal(unname(se[c("Pi[1,1]", "Pi[2,2]")]), rep(se_a, 2L),
               tolerance = 1e-3)
  # the fixed-target, fixed-concentration formula gave about 0.002
  expect_gt(min(se), 0.01)
})

test_that("the eb covariance is the delta method of the whole estimator", {
  # brute force: re-estimate (target and concentration included) on
  # perturbed tables of counts and combine with the multinomial covariance
  Pi <- matrix(c(0.90, 0.07, 0.03, 0.20, 0.65, 0.15, 0.05, 0.25, 0.70), 3L)
  d <- .fx_draw(300L, Pi, c(0.5, 0.3, 0.2), 11L)
  ctrl <- control_mc(estimator = "eb", on_ill = "none")
  est <- estimate_mc(validation_sample(d$z, d$zh), control = ctrl)
  expect_identical(est$shrinkage$c_boundary, "none")
  K <- 3L
  C <- matrix(tabulate(d$zh + 1L + K * d$z, nbins = K * K), K, K)
  eb <- function(Cm) {
    sh <- mismeasured:::.mc_shrink_setup(Cm, ctrl)
    as.numeric(((Cm + sh$c * sh$T) /
                  rep(colSums(Cm) + sh$c, each = K))[-1L, ])
  }
  expect_equal(eb(C), unname(est$eta[est$blocks$Pi]), tolerance = 1e-8)
  J <- vapply(seq_len(K * K), function(k) {
    h <- 1e-3
    Cp <- Cm <- C
    Cp[k] <- C[k] + h
    Cm[k] <- C[k] - h
    (eb(Cp) - eb(Cm)) / (2 * h)
  }, numeric(K * (K - 1L)))
  p <- as.numeric(C) / sum(C)
  V_brute <- J %*% (sum(C) * (diag(p) - tcrossprod(p))) %*% t(J)
  V <- unname(est$vcov[est$blocks$Pi, est$blocks$Pi])
  expect_equal(V, V_brute, tolerance = 1e-3)
  # larger than with the target and the concentration held fixed
  fixed <- estimate_mc(validation_sample(d$z, d$zh),
                       control = control_mc(estimator = "eb", on_ill = "none",
                                            target = "matrix",
                                            target_matrix = est$shrinkage$T,
                                            concentration = est$shrinkage$c))
  expect_equal(unname(fixed$eta), unname(est$eta), tolerance = 1e-8)
  expect_true(all(diag(V) > diag(fixed$vcov)[fixed$blocks$Pi]))
})

test_that("a fixed target and concentration keep the fixed-shrinkage covariance", {
  d <- .fx_draw(200L, .fx_sym(), c(0.5, 0.3, 0.2), 2L)
  Tm <- .fx_sym(acc = 0.7)
  est <- estimate_mc(validation_sample(d$z, d$zh),
                     control = control_mc(estimator = "eb", target = "matrix",
                                          target_matrix = Tm,
                                          concentration = 15, on_ill = "none"))
  expect_identical(est$shrinkage$c_boundary, "fixed")
  # the penalised estimating equations as they are (nothing is estimated):
  # rows 1(z = 0){1(zh = 1) - Pi[1,0]}, bread n_0 + c
  n_l <- tabulate(d$z + 1L, 3L)
  cnt <- tabulate(d$zh[d$z == 0L] + 1L, 3L)
  pe <- unname(est$Pi[2L, 1L])
  expect_equal(unname(est$vcov["Pi[1,0]", "Pi[1,0]"]),
               (cnt[2L] * (1 - pe)^2 + (n_l[1L] - cnt[2L]) * pe^2) /
                 (n_l[1L] + 15)^2, tolerance = 1e-6)
  # close to the conditional formula n_l p (1 - p) / (n_l + c)^2
  p <- cnt[2L] / n_l[1L]
  expect_equal(unname(sqrt(est$vcov["Pi[1,0]", "Pi[1,0]"])),
               sqrt(n_l[1L] * p * (1 - p)) / (n_l[1L] + 15), tolerance = 5e-3)
})

test_that("the concentration ignores cells without prior mass and is polished", {
  C <- matrix(c(40, 5, 0, 6, 30, 4, 0, 7, 35), 3L)
  Tm <- matrix(c(0.9, 0.1, 0, 0.1, 0.8, 0.1, 0, 0.1, 0.9), 3L)
  cc <- mismeasured:::.mc_shrink_concentration(C, Tm, detail = TRUE)
  expect_true(is.finite(cc$c) && cc$c > 0)
  if (cc$boundary == "none")
    expect_lt(abs(mismeasured:::.mc_shrink_score(C, Tm, log(cc$c))), 1e-6)
  # a positive count where the target is zero no longer breaks the search
  C2 <- C
  C2[3, 1] <- 2
  expect_true(is.finite(mismeasured:::.mc_shrink_concentration(C2, Tm)))
})

test_that("on_ill = 'regularize' and target = 'main' inherit the covariance", {
  d <- .fx_draw(60L, .fx_sym(4L, 0.75), rep(0.25, 4L), 8L)
  m <- .fx_draw(800L, .fx_sym(4L, 0.75), c(0.4, 0.3, 0.2, 0.1), 9L)
  est <- suppressWarnings(estimate_mc(
    validation_sample(d$z, d$zh), z_hat = m$zh,
    control = control_mc(on_ill = "regularize", min_class_n = 30)))
  expect_identical(est$shrinkage$estimator, "eb")
  expect_true(all(is.finite(est$vcov)))
  est_m <- estimate_mc(validation_sample(d$z, d$zh), z_hat = m$zh,
                       control = control_mc(estimator = "eb", target = "main",
                                            on_ill = "none"))
  r <- est_m$rows(est_m$eta)
  expect_identical(dim(r$m), c(800L, length(est_m$eta)))   # main-study rows
  expect_true(all(is.finite(est_m$vcov)))
  expect_true(all(diag(est_m$vcov)[est_m$blocks$Pi] > 1e-6))
  # the score and its Jacobian are unchanged: zero at the estimate
  expect_lt(max(abs(est_m$score(est_m$eta))), 1e-6)
})

test_that("eb standard errors are calibrated (Monte Carlo)", {
  skip_on_cran()
  Pi <- .fx_sym()
  res <- vapply(seq_len(150L), function(r) {
    d <- .fx_draw(300L, Pi, c(0.5, 0.3, 0.2), 500L + r)
    e <- estimate_mc(validation_sample(d$z, d$zh),
                     control = control_mc(estimator = "eb", on_ill = "none"))
    i <- e$blocks$Pi
    c(e$eta[i], sqrt(diag(e$vcov))[i])
  }, numeric(12L))
  ratio <- rowMeans(res[7:12, ]) / apply(res[1:6, ], 1L, sd)
  expect_true(all(ratio > 0.8 & ratio < 1.3))      # was 0.12 - 0.18
  cover <- rowMeans(abs(res[1:6, ] - as.numeric(Pi[-1L, ])) <=
                      1.96 * res[7:12, ])
  expect_true(all(cover > 0.88))                   # was 0.17 - 0.22
})

test_that("eb uncertainty reaches the regression standard errors", {
  skip_on_cran()
  d <- .fx_draw(300L, .fx_sym(), c(0.5, 0.3, 0.2), 21L)
  m <- .fx_draw(3000L, .fx_sym(), c(0.5, 0.3, 0.2), 22L)
  y <- 1 + c(0, 1, 2)[m$z + 1L] + rnorm(3000L)
  df <- data.frame(y = y, zh = factor(m$zh))
  val <- validation_sample(factor(d$z), factor(d$zh))
  fit <- function(e) mcglm(y ~ mc(zh), data = df, family = gaussian(),
                           method = "sub", validation = val,
                           mc_control = control_mc(estimator = e,
                                                   on_ill = "none"))
  f_eb <- fit("eb")
  f_ml <- fit("mle")
  skip_if(f_eb$mc_estimate$shrinkage$c_boundary != "upper")
  se_eb <- sqrt(diag(vcov(f_eb, method = "sub")))
  se_ml <- sqrt(diag(vcov(f_ml, method = "sub")))
  # shrinking to an estimated target cannot remove most of the audit's
  # uncertainty (the fixed-target formula gave about half of the mle's)
  expect_true(all(se_eb > 0.6 * se_ml))
  f_cond <- mcglm(y ~ mc(zh), data = df, family = gaussian(), method = "sub",
                  validation = val,
                  mc_control = control_mc(estimator = "eb", on_ill = "none",
                                          variance = "conditional"))
  expect_true(all(se_eb > sqrt(diag(vcov(f_cond, method = "sub")))))
})
