# sub, cs and cs_akn without a root: NA estimates and a range test of the
# class means implied by Pi.

# Saturated K = 3 data with counts N pi_l Pi_jl and y = 1 in proportion
# mu_l; `shift` lowers the share of ones in proxy class 2 (a proxy-class
# mean that Pi cannot produce).
.nr_data <- function(mu, shift = 0, N = 6000) {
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
  if (shift != 0) {
    i <- which(d$z == 1 & d$y == 1)
    d$y[i[seq_len(round(-shift * sum(d$z == 1)))]] <- 0
  }
  d$z <- factor(d$z, levels = 0:(K - 1))
  list(d = d, Pi = Pi)
}

test_that("sub, cs and cs_akn without a root give NA and a range test", {
  g <- .nr_data(c(0.3, 0.01, 0.6), shift = -0.02)
  Pi <- g$Pi
  ctl <- control_mc(on_ill = "none")
  expect_warning(
    f <- mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(),
               method = c("sub", "cs", "cs_akn", "ec"), mc_control = ctl),
    "'sub', 'cs', 'cs_akn' found no root.*class '1' .*below 0 beyond sampling noise")
  for (m in c("sub", "cs", "cs_akn")) {
    expect_true(all(is.na(coef(f, method = m))), label = m)
    expect_true(all(is.na(f$se[[m]])), label = m)
    expect_false(f$convergence[[m]]$converged, label = m)
  }
  # ec returns the boundary solution
  b <- coef(f, method = "ec")
  expect_lt(plogis(b[3] + b[1]), 1e-6)
  # the range test: the moment solution of p_j ybar_j = sum_l Pi_jl pi_l mu_l
  p <- as.numeric(prop.table(table(g$d$z)))
  pi <- solve(Pi, p)
  mu <- solve(Pi %*% diag(pi), p * tapply(g$d$y, g$d$z, mean))
  rt <- diagnose_mc(f)$range
  expect_equal(rt$mean, as.numeric(mu), tolerance = 1e-10)
  expect_equal(rt$status, c("inside", "outside", "inside"))
  expect_true(all(rt$se > 0))
  expect_match(diagnose_mc(f)$problems, "class mean of '1' outside")
  expect_error(
    mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(), method = "sub",
          mc_control = control_mc(on_ill = "none", on_no_root = "error")),
    "found no root")
})

test_that("a mean at the bound within sampling noise is reported as such", {
  g <- .nr_data(c(0.3, 0.01, 0.6), shift = -0.011, N = 3000)
  Pi <- g$Pi
  rt <- suppressWarnings(diagnose_mc(mcglm(
    y ~ mc(z, Pi), data = g$d, family = binomial(), method = "ec",
    mc_control = control_mc(on_ill = "none")))$range)
  expect_lt(rt$mean[2L], 0)
  expect_equal(rt$status[2L], "boundary")
})

test_that("interior data pass the range test without a warning", {
  g <- .nr_data(c(0.3, 0.1, 0.6))
  Pi <- g$Pi
  expect_no_warning(f <- mcglm(y ~ mc(z, Pi), data = g$d, family = binomial(),
                               method = c("sub", "cs", "cs_akn"),
                               mc_control = control_mc(on_ill = "none")))
  expect_true(all(is.finite(coef(f, method = "sub"))))
  expect_true(all(diagnose_mc(f)$range$status == "inside"))
})
