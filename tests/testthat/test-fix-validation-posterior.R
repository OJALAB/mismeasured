# Regression tests for control_mc(variance = "posterior"): the draws follow
# the design of a weighted or stratified external audit, and a fit with
# only delta-method methods (il) works.

.fvp_audit <- function(n, seed) {
  set.seed(seed)
  z <- rbinom(n, 1L, 0.4)
  zh <- ifelse(z == 1L, rbinom(n, 1L, 0.8), rbinom(n, 1L, 0.1))
  data.frame(z = z, zh = zh)
}

# standard deviations of B posterior draws of (Pi[1,0], Pi[1,1], pi[1])
.fvp_draw_sd <- function(est, B = 3000L) {
  dr <- vapply(seq_len(B), function(b) {
    pr <- mismeasured:::.mc_posterior_draw(est, list())
    c(pr$Pi[2L, 1L], pr$Pi[2L, 2L], pr$pi[2L])
  }, numeric(3))
  apply(dr, 1L, stats::sd)
}

test_that("posterior draws of a simple random audit are Dirichlet draws", {
  e <- .fvp_audit(300L, 5101L)
  est <- estimate_mc(validation_sample(e$z, e$zh))
  set.seed(1)
  pr <- mismeasured:::.mc_posterior_draw(est, list())
  C <- unclass(table(e$zh, e$z))
  set.seed(1)
  Pi <- vapply(1:2, function(l)
    mismeasured:::.mc_rdirichlet(C[, l] + 0.5), numeric(2))
  pi <- mismeasured:::.mc_rdirichlet(colSums(C) + 0.5)
  expect_equal(pr$Pi, Pi)
  expect_equal(pr$pi, pi)
})

test_that("posterior draws follow unequal design weights", {
  e <- .fvp_audit(400L, 5102L)
  w <- sample(c(1, 10), 400L, TRUE)        # unrelated to (z, z_hat)
  est <- estimate_mc(validation_sample(e$z, e$zh, weights = w))
  set.seed(2)
  sd_draw <- .fvp_draw_sd(est)
  se <- sqrt(diag(est$vcov))[c("Pi[1,0]", "Pi[1,1]", "pi[1]")]
  # the design effect of these weights is about 1.7; counts normalised to
  # the audit size gave a spread of about sqrt(1 / 1.7) = 0.77 of the
  # design-based standard errors
  expect_gt(min(sd_draw / se), 0.88)
  expect_lt(max(sd_draw / se), 1.15)
})

test_that("posterior draws follow a proxy-stratified audit", {
  set.seed(5103L)
  fr <- .fvp_audit(20000L, 5103L)
  idx <- c(sample(which(fr$zh == 0), 80L), sample(which(fr$zh == 1), 320L))
  e <- fr[idx, ]
  est <- estimate_mc(validation_sample(
    e$z, e$zh, strata = "z_hat",
    N_strata = c("0" = sum(fr$zh == 0), "1" = sum(fr$zh == 1))))
  set.seed(3)
  sd_draw <- .fvp_draw_sd(est)
  se <- sqrt(diag(est$vcov))[c("Pi[1,0]", "Pi[1,1]", "pi[1]")]
  expect_gt(min(sd_draw / se), 0.85)
  expect_lt(max(sd_draw / se), 1.2)
})

test_that("variance = 'posterior' matches the delta method for a weighted audit", {
  skip_on_cran()
  set.seed(5104L)
  n <- 4000L
  z <- rbinom(n, 1L, 0.4)
  d <- data.frame(zh = ifelse(z == 1L, rbinom(n, 1L, 0.8), rbinom(n, 1L, 0.1)),
                  x1 = rnorm(n))
  d$y <- rbinom(n, 1L, plogis(z - 0.5 + 0.7 * d$x1))
  e <- .fvp_audit(400L, 5105L)
  v <- validation_sample(e$z, e$zh, weights = sample(c(1, 10), 400L, TRUE))
  fd <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial", method = "sub",
              validation = v)
  fp <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial", method = "sub",
              validation = v,
              mc_control = control_mc(variance = "posterior", B = 300L,
                                      seed = 11L))
  ratio <- fp$se$sub[["gamma"]] / fd$se$sub[["gamma"]]
  expect_gt(ratio, 0.85)
  expect_lt(ratio, 1.3)
})

test_that("variance = 'posterior' works when only il is fitted", {
  set.seed(5106L)
  n <- 1500L
  z <- rbinom(n, 1L, 0.4)
  d <- data.frame(zh = ifelse(z == 1L, rbinom(n, 1L, 0.8), rbinom(n, 1L, 0.1)),
                  x1 = rnorm(n))
  d$y <- rbinom(n, 1L, plogis(z - 0.5 + 0.7 * d$x1))
  e <- .fvp_audit(300L, 5107L)
  v <- validation_sample(e$z, e$zh)
  fd <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial", method = "il",
              validation = v)
  fp <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial", method = "il",
              validation = v,
              mc_control = control_mc(variance = "posterior", B = 10L,
                                      seed = 1L))
  # il keeps its delta-method covariance; nothing is drawn
  expect_equal(fp$vcov$il, fd$vcov$il)
  expect_identical(fp$replicates$delta_kept, "il")
  expect_identical(fp$replicates$B, 0L)
  # with another corrected method il still keeps the delta method
  fb <- mcglm(y ~ mc(zh) + x1, data = d, family = "binomial",
              method = c("sub", "il"), validation = v,
              mc_control = control_mc(variance = "posterior", B = 10L,
                                      seed = 1L))
  expect_equal(fb$vcov$il, fd$vcov$il)
  expect_identical(fb$replicates$delta_kept, "il")
  expect_true(all(is.finite(fb$se$sub)))
})
