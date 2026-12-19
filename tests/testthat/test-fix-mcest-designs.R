# merge_levels() on proxy-stratified audits, the second-phase meat of
# internal audits, the joint covariance of the range test, intervals of
# zero cells and Dirichlet estimates, and the independence-test df.

.fd_Pi4 <- matrix(c(0.75, 0.20, 0.01, 0.04, 0.05, 0.55, 0.35, 0.05,
                    0.05, 0.30, 0.60, 0.05, 0.05, 0.05, 0.05, 0.85), 4L)
.fd_draw <- function(n, Pi, pi0) {
  K <- nrow(Pi)
  z <- sample.int(K, n, TRUE, pi0) - 1L
  zh <- vapply(z, function(k) sample.int(K, 1L, prob = Pi[, k + 1L]) - 1L, 0L)
  list(z = z, zh = zh)
}

test_that("merge_levels() keeps the sampling fractions of a z_hat-stratified audit", {
  set.seed(5)
  lev <- c("a", "b", "c", "d")
  m <- .fd_draw(6000L, .fd_Pi4, c(0.55, 0.25, 0.05, 0.15))
  nh <- c(100L, 20L, 200L, 100L)            # unequal sampling fractions
  i <- unlist(lapply(0:3, function(j) {
    w <- which(m$zh == j)
    w[sample.int(length(w), nh[j + 1L])]
  }))
  zf <- factor(lev[m$z + 1L], levels = lev)
  zhf <- factor(lev[m$zh + 1L], levels = lev)
  map <- c(b = "b+c", c = "b+c")
  cl <- list(1L, 2:3, 4L)
  ctrl <- control_mc(on_ill = "none")

  # external audit
  val <- validation_sample(zf[i], zhf[i], strata = "z_hat",
                           N_strata = stats::setNames(as.numeric(table(zhf)),
                                                      lev))
  e0 <- estimate_mc(val, control = ctrl)
  vm <- merge_levels(val, map)
  expect_identical(vm$strata_type, "user")
  expect_identical(vm$strata, as.character(zhf[i]))     # the audit's strata
  expect_identical(vm$N_strata, val$N_strata)
  e1 <- estimate_mc(vm, control = ctrl)
  col <- mismeasured:::.mc_collapse(unname(e0$Pi), unname(e0$pi), cl)
  expect_equal(unname(e1$Pi), col$Pi, tolerance = 1e-12)
  expect_equal(unname(e1$pi), col$pi, tolerance = 1e-12)

  # internal audit: needs the unmerged main-study proxies
  vi <- validation_sample(zf[i], index = i, strata = "z_hat")
  expect_error(merge_levels(vi, map), "unmerged main-study proxies")
  e0i <- estimate_mc(vi, z_hat = zhf, control = ctrl)
  vmi <- merge_levels(vi, map, z_hat = zhf)
  e1i <- estimate_mc(vmi, z_hat = merge_levels(zhf, map), control = ctrl)
  coli <- mismeasured:::.mc_collapse(unname(e0i$Pi), unname(e0i$pi), cl)
  expect_equal(unname(e1i$Pi), coli$Pi, tolerance = 1e-12)
  expect_equal(unname(e1i$pi), coli$pi, tolerance = 1e-12)
  # the old recomputation at the merged stratum was off by several points
  old <- validation_sample(as.character(vmi$z), index = i, strata = "z_hat")
  e_old <- estimate_mc(old, z_hat = merge_levels(zhf, map), control = ctrl)
  expect_gt(max(abs(unname(e_old$pi) - coli$pi)), 0.02)
  expect_error(merge_levels(vi, map, z_hat = zhf[1:10]), "validation\\$index")

  # a mapping that merges nothing keeps the design as it is
  same <- merge_levels(val, c(a = "A"))
  expect_identical(same$strata_type, "z_hat")
  expect_identical(names(same$N_strata), c("A", "b", "c", "d"))
})

test_that("internal audits stratified on the proxy use the stratified meat", {
  set.seed(31)
  N <- 5000L
  z <- rbinom(N, 1L, 0.4)
  zh <- ifelse(z == 1L, rbinom(N, 1L, 0.95), rbinom(N, 1L, 0.05))
  nh <- 150L
  i <- unlist(lapply(0:1, function(j) {
    w <- which(zh == j)
    w[sample.int(length(w), nh)]
  }))
  est <- estimate_mc(validation_sample(z[i], index = i, strata = "z_hat"),
                     z_hat = zh, control = control_mc(on_ill = "none"))
  # textbook two-phase variance of the stratified prevalence estimate:
  # phase 2 (within strata, without replacement) plus phase 1
  Nh <- as.numeric(table(zh))
  ph <- tapply(z[i], zh[i], mean)
  pi_hat <- sum(Nh * ph) / N
  expect_equal(unname(est$pi[2L]), pi_hat, tolerance = 1e-10)
  v2 <- sum((Nh / N)^2 * (1 - nh / Nh) * ph * (1 - ph) / nh)
  v1 <- (sum(Nh * ph * (1 - ph)) / N + sum(Nh * (ph - pi_hat)^2) / N) / N
  expect_equal(unname(sqrt(est$vcov["pi[1]", "pi[1]"])), sqrt(v1 + v2),
               tolerance = 0.02)
  # the unit-level meat (kept for user weights: Poisson sampling) is larger
  d <- (Nh / nh)[zh[i] + 1L]
  est_w <- estimate_mc(validation_sample(z[i], index = i, weights = d),
                       z_hat = zh, control = control_mc(on_ill = "none"))
  expect_equal(unname(est_w$pi), unname(est$pi), tolerance = 1e-10)
  expect_gt(est_w$vcov["pi[1]", "pi[1]"], 2 * est$vcov["pi[1]", "pi[1]"])
})

test_that("internal simple random subsamples: HT and Hajek agree", {
  set.seed(1)
  N <- 3000L
  z <- rbinom(N, 1L, 0.3)
  zh <- ifelse(z == 1L, rbinom(N, 1L, 0.85), rbinom(N, 1L, 0.1))
  i <- sample(N, 400L)
  h <- estimate_mc(validation_sample(z[i], index = i), z_hat = zh)
  t <- estimate_mc(validation_sample(z[i], index = i, estimator = "ht"),
                   z_hat = zh)
  expect_equal(unname(t$pi), unname(h$pi), tolerance = 1e-12)
  # N / n weights: the HT share is the sample share (was 5-20% larger SE)
  expect_equal(sqrt(t$vcov["pi[1]", "pi[1]"]), sqrt(h$vcov["pi[1]", "pi[1]"]),
               tolerance = 1e-6)
  expect_equal(unname(sqrt(h$vcov["pi[1]", "pi[1]"])),
               sqrt(h$pi[[2L]] * (1 - h$pi[[2L]]) / 400), tolerance = 1e-8)
})

test_that("the second-phase correction leaves zero-mean strata alone", {
  vb <- list(user_weights = FALSE, strata = NULL, n = 4L, d = rep(5, 4L),
             w_v = rep(1, 4L))
  G <- cbind(c(1, -1, 2, -2), c(0.5, 0.5, -0.5, -0.5))
  B <- crossprod(G)
  expect_equal(mismeasured:::.mc_meat_phase2(B, G, vb), B)
  G2 <- G + 1
  B2 <- crossprod(G2)
  out <- mismeasured:::.mc_meat_phase2(B2, G2, vb)
  expect_equal(out, B2 - (1 - 1 / 5) * 4 * tcrossprod(c(1, 1)))
  vb$user_weights <- TRUE                 # unit-level probabilities: kept
  expect_equal(mismeasured:::.mc_meat_phase2(B2, G2, vb), B2)
})

test_that("the range test includes the covariance with the estimate", {
  set.seed(11)
  K <- 3L
  Pi <- matrix(c(0.8, 0.15, 0.05, 0.1, 0.75, 0.15, 0.05, 0.2, 0.75), 3L)
  m <- .fd_draw(3000L, Pi, c(0.5, 0.3, 0.2))
  y <- rbinom(3000L, 1L, c(0.2, 0.5, 0.8)[m$z + 1L])
  v <- .fd_draw(400L, Pi, c(0.5, 0.3, 0.2))
  rt <- mismeasured:::.mc_range_test
  # external audit, prevalence from the audit: independent, the sum as before
  e1 <- estimate_mc(validation_sample(v$z, v$zh))
  r1 <- rt(y, m$zh, K, unname(e1$Pi), unname(e1$pi), binomial(), est = e1)
  r0 <- rt(y, m$zh, K, unname(e1$Pi), unname(e1$pi), binomial())
  J <- mismeasured:::.mc_num_jacobian(function(e) {
    p <- e1$map(e)
    solve(p$Pi %*% diag(p$pi), colSums(outer(m$zh, 0:2, "==") * y) / 3000)
  }, unname(e1$eta))
  expect_equal(r1$se, sqrt(r0$se^2 + diag(J %*% e1$vcov %*% t(J))),
               tolerance = 1e-6)
  # prevalence = "em" uses the main study's proxies: the sum overstates
  e2 <- estimate_mc(validation_sample(v$z, v$zh), z_hat = m$zh,
                    control = control_mc(prevalence = "em"))
  r2 <- rt(y, m$zh, K, unname(e2$Pi), unname(e2$pi), binomial(), est = e2)
  J2 <- mismeasured:::.mc_num_jacobian(function(e) {
    p <- e2$map(e)
    solve(p$Pi %*% diag(p$pi), colSums(outer(m$zh, 0:2, "==") * y) / 3000)
  }, unname(e2$eta))
  r0b <- rt(y, m$zh, K, unname(e2$Pi), unname(e2$pi), binomial())
  se_sum <- sqrt(r0b$se^2 + diag(J2 %*% e2$vcov %*% t(J2)))
  expect_true(all(r2$se < se_sum))
  expect_true(all(r2$se > 0))
})

test_that("the range-test standard errors are calibrated with em prevalence", {
  skip_on_cran()
  K <- 3L
  Pi <- matrix(c(0.8, 0.15, 0.05, 0.1, 0.75, 0.15, 0.05, 0.2, 0.75), 3L)
  mu <- c(0.2, 0.5, 0.8)
  set.seed(12)
  res <- vapply(seq_len(200L), function(r) {
    m <- .fd_draw(3000L, Pi, c(0.5, 0.3, 0.2))
    y <- rbinom(3000L, 1L, mu[m$z + 1L])
    i <- sample(3000L, 400L)
    e <- estimate_mc(validation_sample(m$z[i], index = i), z_hat = m$zh,
                     control = control_mc(prevalence = "em"))
    o <- mismeasured:::.mc_range_test(y, m$zh, K, unname(e$Pi), unname(e$pi),
                                      binomial(), est = e)
    c(o$mean, o$se)
  }, numeric(6L))
  ratio <- rowMeans(res[4:6, ]) / apply(res[1:3, ], 1L, sd)
  expect_true(all(ratio > 0.85 & ratio < 1.2))     # was 1.1 - 2.3
})

test_that("a zero cell of Pi gets an interval, not a point", {
  z <- rep(0:1, c(50L, 50L))
  zh <- c(rep(0L, 50L), rep(0:1, c(10L, 40L)))
  e <- estimate_mc(validation_sample(z, zh), control = control_mc(on_ill = "none"))
  ci <- confint(e)
  expect_equal(unname(ci["Pi[1,0]", 1L]), 0)
  expect_equal(unname(ci["Pi[1,0]", 2L]), 1 - 0.025^(1 / 50))  # Clopper-Pearson
  # interior cells keep their Wald interval
  expect_equal(unname(ci["Pi[1,1]", ]),
               0.8 + c(-1, 1) * qnorm(0.975) * sqrt(0.8 * 0.2 / 50),
               tolerance = 1e-6)
})

test_that("dirichlet intervals are the Beta posterior's and cover small cells", {
  z <- rep(0:2, c(60L, 60L, 60L))
  zh <- c(rep(0L, 60L), rep(c(0L, 1L, 2L), c(6L, 50L, 4L)),
          rep(c(1L, 2L), c(9L, 51L)))
  e <- suppressWarnings(estimate_mc(
    validation_sample(z, zh),
    control = control_mc(estimator = "dirichlet", alpha = 0.5, on_ill = "none")))
  ci <- confint(e)
  # cell (1, 0): no audited unit; the Wald interval sat above 0.003
  expect_equal(unname(ci["Pi[1,0]", ]),
               qbeta(c(0.025, 0.975), 0.5, 60 + 2 * 0.5), tolerance = 1e-10)
  expect_lt(ci["Pi[1,0]", 1L], 0.003)
  expect_gt(ci["Pi[1,0]", 2L], 0.003)
  expect_equal(unname(ci["Pi[2,1]", ]),
               qbeta(c(0.025, 0.975), 4 + 0.5, 56 + 2 * 0.5), tolerance = 1e-10)
})

test_that("the independence test counts linearly independent columns", {
  set.seed(8)
  x <- cbind(a = rnorm(300L), b = rnorm(300L))
  x <- cbind(x, c = x[, 1L] + x[, 2L], one = 1)
  z <- sample(0:2, 300L, TRUE)
  r <- mismeasured:::.mc_independence_test(z, x, 3L)
  expect_equal(r$df, 4)                       # (K - 1) * 2, was 6
  r2 <- mismeasured:::.mc_independence_test(z, x[, 1:2], 3L)
  expect_equal(r$statistic, r2$statistic, tolerance = 1e-4)
  expect_null(mismeasured:::.mc_independence_test(z, x[, "one", drop = FALSE],
                                                  3L))
})
