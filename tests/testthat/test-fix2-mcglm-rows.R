# --------------------------------------------------------------------------
# Rows of an mcglm() fit: cbind(successes, failures) responses, and missing
# values in the proxy or the covariates (dropped as in glm()).
# --------------------------------------------------------------------------

.rows_Pi2 <- matrix(c(.9, .1, .15, .85), 2, 2)

.rows_binom <- function(N = 1500, seed = 4) {
  set.seed(seed)
  z <- rbinom(N, 1, .4)
  zh <- ifelse(z == 1, rbinom(N, 1, .85), rbinom(N, 1, .1))
  x1 <- sample(0:4, N, TRUE) / 2
  y <- rbinom(N, 1, plogis(-.5 + .9 * z + .4 * x1))
  long <- data.frame(y = y, zh = zh, x1 = x1)
  g <- stats::aggregate(cbind(s = y, f = 1 - y) ~ zh + x1, long, sum)
  g$m <- g$s + g$f
  g$p <- g$s / g$m
  list(long = long, g = g)
}

test_that("a cbind(successes, failures) response is fitted as its 0/1 rows", {
  skip_if_not_installed("RTMB")
  s <- .rows_binom()
  meth <- c("naive", "bca", "bcm", "cs", "cs_akn", "sub", "ec", "il",
            "onestep")
  f_cb <- mcglm(cbind(s, f) ~ mc(zh, .rows_Pi2) + x1, s$g, "binomial",
                method = meth, pi_z = .4)
  f_pr <- mcglm(p ~ mc(zh, .rows_Pi2) + x1, s$g, "binomial", method = meth,
                pi_z = .4, weights = s$g$m)
  f_lg <- mcglm(y ~ mc(zh, .rows_Pi2) + x1, s$long, "binomial",
                method = meth, pi_z = .4)
  # the same fit as the proportion with weights = trials, and as the long
  # 0/1 data, for every method
  expect_identical(f_cb$coefficients, f_pr$coefficients)
  expect_identical(f_cb$se, f_pr$se)
  for (m in meth) {
    expect_equal(coef(f_cb, m), coef(f_lg, m), tolerance = 1e-6, info = m)
    expect_equal(f_cb$se[[m]], f_lg$se[[m]], tolerance = 1e-6, info = m)
  }
  # bookkeeping: the formula as given, one fitted value per data row
  expect_identical(formula(f_cb), cbind(s, f) ~ mc(zh, .rows_Pi2) + x1,
                   ignore_formula_env = TRUE)
  expect_identical(f_cb$trials$n, nrow(s$g))
  gl <- stats::glm(cbind(s, f) ~ zh + x1, stats::binomial(), s$g)
  expect_equal(unname(fitted(f_cb, "naive")), unname(fitted(gl)),
               tolerance = 1e-8)
  expect_equal(unname(residuals(f_cb, "naive", type = "deviance")),
               unname(residuals(gl, "deviance")), tolerance = 1e-6)
  expect_output(print(f_cb), "grouped binomial response: 10 rows")
  expect_length(predict(f_cb, newdata = data.frame(zh = 1, x1 = 1)), 1L)
})

test_that("frequency weights multiply the counts of a cbind() response", {
  s <- .rows_binom()
  g <- s$g
  g$w <- rep(1:3, length.out = nrow(g))
  meth <- c("naive", "cs", "sub", "ec")
  fw <- mcglm(cbind(s, f) ~ mc(zh, .rows_Pi2) + x1, g, "binomial",
              method = meth, pi_z = .4, weights = g$w)
  fe <- mcglm(cbind(s, f) ~ mc(zh, .rows_Pi2) + x1,
              g[rep(seq_len(nrow(g)), g$w), ], "binomial", method = meth,
              pi_z = .4)
  for (m in meth) {
    expect_equal(coef(fw, m), coef(fe, m), tolerance = 1e-8, info = m)
    expect_equal(fw$se[[m]], fe$se[[m]], tolerance = 1e-8, info = m)
  }
})

test_that("cbind() responses: missing counts, empty rows and bad input", {
  s <- .rows_binom()
  g <- s$g
  g$s[2] <- NA
  g$s[5] <- 0
  g$f[5] <- 0                    # a row without trials
  f <- mcglm(cbind(s, f) ~ mc(zh, .rows_Pi2) + x1, g, "binomial",
             method = c("naive", "cs"), pi_z = .4)
  f0 <- mcglm(cbind(s, f) ~ mc(zh, .rows_Pi2) + x1, g[-c(2, 5), ],
              "binomial", method = c("naive", "cs"), pi_z = .4)
  expect_identical(f$coefficients, f0$coefficients)
  expect_identical(f$se, f0$se)
  expect_identical(as.integer(f$na.action), 2L)
  # one value per kept data row; the row without trials has none
  expect_length(fitted(f), nrow(g) - 1L)
  expect_identical(unname(which(is.na(fitted(f)))), 4L)

  expect_error(mcglm(cbind(s, f) ~ mc(zh, .rows_Pi2) + x1, s$g, "poisson",
                     method = "naive"), "needs family = binomial")
  bad <- s$g
  bad$s[1] <- 1.5
  expect_error(mcglm(cbind(s, f) ~ mc(zh, .rows_Pi2) + x1, bad, "binomial",
                     method = "naive"), "non-negative whole numbers")
  expect_error(mcglm(cbind(s, f, m) ~ mc(zh, .rows_Pi2) + x1, s$g,
                     "binomial", method = "naive"), "two numeric columns")
})

.rows_k3 <- function(n = 900, seed = 31) {
  set.seed(seed)
  lv <- c("low", "mid", "high")
  Pi <- matrix(c(.8, .15, .05, .1, .8, .1, .05, .15, .8), 3, 3,
               dimnames = list(lv, lv))
  z <- sample(1:3, n, TRUE, c(.5, .3, .2))
  zh <- vapply(z, function(k) sample(1:3, 1, prob = Pi[, k]), 0L)
  x1 <- rnorm(n)
  f1 <- factor(sample(c("a", "b"), n, TRUE))
  y <- rpois(n, exp(c(0, .7, 1.2)[z] + .2 + .3 * x1 + .2 * (f1 == "b")))
  d <- data.frame(y = y, z = factor(lv[zh], levels = lv), x1 = x1, f1 = f1,
                  w = rep(1:2, length.out = n))
  d$y[c(3, 77)] <- NA
  d$z[c(10, 77, 500)] <- NA
  d$x1[c(20, 600)] <- NA
  d$f1[30] <- NA
  list(d = d, Pi = Pi, miss = c(3L, 10L, 20L, 30L, 77L, 500L, 600L),
       z_true = factor(lv[z], levels = lv))
}

test_that("rows with a missing proxy or covariate are dropped, as in glm()", {
  skip_if_not_installed("RTMB")
  s <- .rows_k3()
  d <- s$d
  miss <- s$miss
  meth <- c("naive", "bca", "bcm", "cs", "cs_akn", "sub", "ec", "il",
            "onestep")
  expect_no_message(
    f <- mcglm(y ~ mc(z, s$Pi) + x1 + f1, d, "poisson", method = meth,
               weights = d$w))
  f0 <- mcglm(y ~ mc(z, s$Pi) + x1 + f1, d[-miss, ], "poisson",
              method = meth, weights = d$w[-miss])
  expect_identical(f$coefficients, f0$coefficients)
  expect_identical(f$se, f0$se)
  expect_identical(f$n, nrow(d) - length(miss))
  expect_identical(as.integer(f$na.action), miss)
  expect_identical(attr(f$na.action, "missing"),
                   c(response = 2L, proxy = 3L, covariates = 3L))
  for (m in meth) expect_true(all(is.finite(f$se[[m]])), info = m)
  expect_output(print(f), paste0("7 row\\(s\\) dropped: missing values ",
                                 "\\(response: 2, mc\\(\\) variable: 3, ",
                                 "covariates: 3\\)"))
  expect_output(print(summary(f)), "7 row\\(s\\) dropped: missing values")
  # the naive fit is glm()'s on the same data
  gl <- stats::glm(y ~ z + x1 + f1, stats::poisson(), d, weights = w)
  expect_equal(unname(coef(f, "naive")), unname(coef(gl))[c(2, 3, 1, 4, 5)],
               tolerance = 1e-6)
  expect_identical(length(fitted(f)), length(fitted(gl)))

  # matrix interface: the same fit, and a message with the counts
  zc <- as.integer(d$z) - 1L
  X <- cbind(1, d$x1, d$f1 == "b")
  expect_message(
    g <- mcglm(d$y, z_hat = zc, x = X, family = "poisson", method = meth,
               Pi = unname(s$Pi), weights = d$w),
    paste0("7 row\\(s\\) with missing values \\(response: 2, z_hat: 3, ",
           "x: 3\\) were dropped \\(n = 893\\)"))
  expect_equal(unname(unlist(g$coefficients)), unname(unlist(f$coefficients)),
               tolerance = 1e-10)
  expect_equal(unname(unlist(g$se)), unname(unlist(f$se)), tolerance = 1e-10)

  # options(na.action = "na.fail") is honoured
  op <- options(na.action = "na.fail")
  on.exit(options(op))
  expect_error(mcglm(y ~ mc(z, s$Pi) + x1 + f1, d, "poisson",
                     method = "naive"),
               "7 row\\(s\\) have missing values .*na.fail")
  expect_error(mcglm(d$y, z_hat = zc, x = X, family = "poisson",
                     method = "naive"), "z_hat: 3.*na.fail")
})

test_that("only a missing proxy: the wording names it, and K is kept", {
  s <- .rows_k3()
  d <- s$d[-s$miss, ]
  d$z[c(4, 9)] <- NA
  f <- mcglm(y ~ mc(z, s$Pi) + x1, d, "poisson", method = c("naive", "cs"))
  f0 <- mcglm(y ~ mc(z, s$Pi) + x1, d[-c(4, 9), ], "poisson",
              method = c("naive", "cs"))
  expect_identical(f$coefficients, f0$coefficients)
  expect_output(print(f), "2 row\\(s\\) dropped: missing values \\(mc\\(\\) variable: 2\\)")
})

test_that("an internal validation sample follows rows dropped for the proxy or covariates", {
  s <- .rows_k3()
  d <- s$d
  n <- nrow(d)
  set.seed(2)
  aud <- sort(unique(c(sample(n, 250), 10L, 20L)))   # two audited rows dropped
  meth <- c("naive", "cs", "sub", "ec", "il")
  f <- mcglm(y ~ mc(z) + x1 + f1, d, "poisson", method = meth,
             validation = validation_sample(s$z_true[aud], index = aud))
  keep <- setdiff(seq_len(n), s$miss)
  aud0 <- match(setdiff(aud, s$miss), keep)
  f0 <- mcglm(y ~ mc(z) + x1 + f1, d[keep, ], "poisson", method = meth,
              validation = validation_sample(s$z_true[keep][aud0],
                                             index = aud0))
  expect_identical(f$coefficients, f0$coefficients)
  expect_identical(f$se, f0$se)
  expect_identical(f$validation$n, length(aud0))

  # an estimate_mc() object of an internal audit cannot follow them
  dx <- d[keep, ]
  dx$x1[c(5, 40)] <- NA
  est <- estimate_mc(validation_sample(s$z_true[keep][aud0], index = aud0),
                     z_hat = dx$z)
  expect_error(mcglm(y ~ mc(z, est) + x1, dx, "poisson", method = "cs"),
               "2 row\\(s\\) with missing values \\(covariates: 2\\) were dropped")
})
