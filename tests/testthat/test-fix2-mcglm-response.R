# --------------------------------------------------------------------------
# The left-hand side of an mcglm() formula may be an expression evaluated in
# the data, as in glm(): it used to stop with "Response variable ... not
# found in data".
# --------------------------------------------------------------------------

.resp_Pi <- matrix(c(.9, .1, .15, .85), 2, 2)

test_that("a transformed response equals the precomputed column", {
  set.seed(9)
  n <- 600
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .85), rbinom(n, 1, .1))
  x <- rnorm(n)
  d <- data.frame(w = exp(1 + .5 * z + .3 * x + rnorm(n, sd = .5)), zh, x)
  d$lw <- log(d$w)
  m <- c("naive", "bca", "sub", "cs")
  f1 <- mcglm(log(w) ~ mc(zh, .resp_Pi) + x, d, gaussian(), method = m)
  f2 <- mcglm(lw ~ mc(zh, .resp_Pi) + x, d, gaussian(), method = m)
  for (k in m) {
    expect_equal(coef(f1, k), coef(f2, k))
    expect_equal(unname(vcov(f1, k)), unname(vcov(f2, k)))
  }
  expect_identical(deparse(formula(f1)[[2L]]), "log(w)")
  expect_equal(unname(predict(f1, newdata = d[1:5, ])),
               unname(predict(f2, newdata = d[1:5, ])))
  # rows with a missing transformed response are dropped
  d$w[c(3, 40)] <- NA
  d$lw <- log(d$w)
  g1 <- mcglm(log(w) ~ mc(zh, .resp_Pi) + x, d, gaussian(), method = "sub")
  g2 <- mcglm(lw ~ mc(zh, .resp_Pi) + x, d, gaussian(), method = "sub")
  expect_equal(coef(g1), coef(g2))
  expect_equal(g1$n, n - 2)
})

test_that("I(successes / trials) with weights equals cbind()", {
  set.seed(3)
  G <- 150
  z <- rbinom(G, 1, 0.4)
  zh <- ifelse(z == 1, rbinom(G, 1, 0.85), rbinom(G, 1, 0.1))
  x <- rnorm(G)
  tot <- sample(5:20, G, TRUE)
  s <- rbinom(G, tot, plogis(-0.5 + 0.9 * z + 0.4 * x))
  d <- data.frame(s, tot, zh, x)
  m <- c("naive", "sub", "ec")
  a <- mcglm(cbind(s, tot - s) ~ mc(zh, .resp_Pi) + x, d, binomial(),
             method = m)
  b <- mcglm(I(s / tot) ~ mc(zh, .resp_Pi) + x, d, binomial(), method = m,
             weights = tot)
  for (k in m) {
    expect_equal(unname(coef(a, k)), unname(coef(b, k)))
    expect_equal(unname(vcov(a, k)), unname(vcov(b, k)))
  }
})

test_that("a response that cannot be evaluated is still an error", {
  d <- data.frame(y = rnorm(20), zh = rbinom(20, 1, .5), x = rnorm(20))
  expect_error(mcglm(log(nope) ~ mc(zh, .resp_Pi) + x, d, gaussian()),
               "not found in data")
  expect_error(mcglm(nope ~ mc(zh, .resp_Pi) + x, d, gaussian()),
               "not found in data")
})
