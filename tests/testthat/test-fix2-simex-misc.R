# --------------------------------------------------------------------------
# lambda = "optimal" for K > 2; build.mc.matrix() returns a matrix that is
# column-stochastic and passes check.mc.matrix().
# --------------------------------------------------------------------------

test_that("lambda = 'optimal' covers more than two categories", {
  set.seed(4)
  n <- 600
  Pi <- matrix(c(.85, .10, .05, .10, .80, .10, .05, .15, .80), 3, 3)
  z <- sample(1:3, n, TRUE, c(.5, .3, .2))
  zh <- vapply(z, function(k) sample(1:3, 1, prob = Pi[, k]), 1L)
  u <- rnorm(n, 0.3 * z)
  d <- data.frame(y = c(0, 1, -1)[z] + 1 + 0.5 * u + rnorm(n),
                  z = factor(zh), u = u)
  fit <- simex(y ~ mc(z, Pi) + u, data = d, lambda = "optimal")
  expect_equal(fit$lambda[-1], 0)
  expect_equal(coef(fit), coef(simex(y ~ mc(z, Pi) + u, data = d)))
  # the criterion (largest singular value of the correction matrix) grows
  # with the added misclassification, and reduces to |c(lambda)| for K = 2
  pv <- c(.5, .3, .2)
  crit <- vapply(c(0, 0.5, 1, 2), function(l)
    max(svd(mismeasured:::.compute_k_correction(Pi, pv, l)[[1]]$C)$d),
    numeric(1))
  expect_true(all(diff(crit) > 0))
  expect_equal(mismeasured:::.find_optimal_lambda(Pi, pv), 0)
  P2 <- matrix(c(.9, .1, .3, .7), 2)
  expect_equal(mismeasured:::.find_optimal_lambda(P2, 0.3), 0)
  expect_equal(mismeasured:::.find_optimal_lambda(P2, c(0.7, 0.3)), 0)
  expect_equal(
    max(svd(mismeasured:::.compute_k_correction(P2, c(.7, .3), 0.5)[[1]]$C)$d),
    abs(mismeasured:::.compute_c_lambda(P2, 0.3, 0.5)))
})

test_that("build.mc.matrix() returns a stochastic matrix that passes the check", {
  Pi <- matrix(c(0.989, 0.01, 0.001, 0.17, 0.829, 0.001, 0.001, 0.18, 0.819),
               nrow = 3)
  expect_false(check.mc.matrix(list(Pi)))
  for (m in c("series", "log", "jlt")) for (dc in c(FALSE, TRUE)) {
    B <- build.mc.matrix(Pi, method = m, diag.cor = dc)
    expect_true(check.mc.matrix(list(B)), info = paste(m, dc))
    expect_equal(colSums(B), rep(1, 3), tolerance = 1e-12,
                 info = paste(m, dc))
    expect_true(all(B >= 0))
    expect_lt(max(abs(B - Pi)), 0.02)
    # fractional powers are probabilities
    expect_gte(min(mismeasured:::.mat_power_r(B, 0.5)), -1e-10)
  }
  # the default used to return columns summing to 1.008 and fail the check
  B <- build.mc.matrix(Pi)
  expect_lt(abs(sum(B[, 3]) - 1), 1e-12)
  # dimnames are kept
  dimnames(Pi) <- list(c("a", "b", "c"), c("a", "b", "c"))
  expect_identical(dimnames(build.mc.matrix(Pi)), dimnames(Pi))
})

test_that("random invalid matrices are repaired into valid ones", {
  set.seed(3)
  done <- 0L
  for (i in 1:120) {
    K <- sample(3:5, 1)
    M <- matrix(runif(K * K, 0, .25), K, K)
    diag(M) <- 0
    diag(M) <- 1 - colSums(M)
    if (check.mc.matrix(list(M))) next
    B <- tryCatch(build.mc.matrix(M), error = function(e)
      build.mc.matrix(M, method = "jlt"))
    done <- done + 1L
    expect_true(check.mc.matrix(list(B)))
    expect_equal(colSums(B), rep(1, K), tolerance = 1e-12)
  }
  expect_gt(done, 20L)
})

test_that("check.mc.matrix() still separates valid from invalid matrices", {
  P1 <- matrix(c(0.9, 0.1, 0.2, 0.8), 2)
  P2 <- matrix(c(0.4, 0.6, 0.6, 0.4), 2)
  expect_identical(check.mc.matrix(list(P1, P2)), c(TRUE, FALSE))
  expect_true(check.mc.matrix(list(diag(3))))
  # a clearly negative generator entry is not valid
  T3 <- matrix(c(.8, .2, 0, 0, .9, .1, 0, 0, 1), 3)
  expect_false(check.mc.matrix(list(T3)))
  # an embeddable matrix: exp of a generator with non-negative off-diagonals
  G <- matrix(c(-.3, .2, .1, .05, -.15, .1, .2, .1, -.3), 3)
  ev <- eigen(G)
  E <- Re(ev$vectors %*% diag(exp(ev$values)) %*% solve(ev$vectors))
  expect_true(check.mc.matrix(list(E)))
  expect_true(check.mc.matrix(list(E), tol = .Machine$double.eps))
})
