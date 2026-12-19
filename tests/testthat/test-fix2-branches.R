# --------------------------------------------------------------------------
# Error, warning and fallback branches introduced with the review fixes.
# --------------------------------------------------------------------------

.br_Pi <- matrix(c(.9, .1, .15, .85), 2, 2)

.br_grouped <- function(G = 120, seed = 3) {
  set.seed(seed)
  z <- rbinom(G, 1, .4)
  zh <- ifelse(z == 1, rbinom(G, 1, .85), rbinom(G, 1, .1))
  x <- rnorm(G)
  tot <- sample(5:20, G, TRUE)
  s <- rbinom(G, tot, plogis(-.5 + .9 * z + .4 * x))
  data.frame(s = s, tot = tot, f = tot - s, zh = zh, x = x,
             yb = rbinom(G, 1, .5), yc = rnorm(G))
}

test_that("cbind() responses check their weights and family", {
  d <- .br_grouped()
  G <- nrow(d)
  expect_error(mcglm(cbind(s, f) ~ mc(zh, .br_Pi) + x, d, binomial(),
                     method = "sub", weights = 1:3),
               "weights must be numeric of length")
  expect_error(mcglm(cbind(s, f) ~ mc(zh, .br_Pi) + x, d, binomial(),
                     method = "sub", weights = c(0, rep(1, G - 1))),
               "finite positive")
  expect_error(mcglm(cbind(s, f) ~ mc(zh, .br_Pi) + x, d, "multinomial",
                     method = "naive"),
               "needs family = binomial")
})

test_that("responses that cannot be used are rejected", {
  d <- .br_grouped()
  # an expression that is not one value per row
  expect_error(mcglm(sum(yc) ~ mc(zh, .br_Pi) + x, d, gaussian(),
                     method = "sub"), "not found in data")
  expect_error(mcglm(yna ~ mc(zh, .br_Pi) + x,
                     transform(d, yna = NA_real_), gaussian(),
                     method = "sub"), "response is empty")
  expect_error(mcglm(y2 ~ mc(zh, .br_Pi) + x, transform(d, y2 = yb * 2),
                     binomial(), method = "sub"),
               "0/1 or a proportion")
  expect_error(mismeasured:::.mcglm_check_response(factor(c("a", "b"))),
               "must be numeric")
  expect_error(mismeasured:::.mcglm_check_response(numeric(0)),
               "response is empty")
  # a fractional response without trials has no binomial likelihood
  w <- character()
  withCallingHandlers(
    mcglm(p ~ mc(zh, .br_Pi) + x, transform(d, p = s / tot), binomial(),
          method = c("sub", "onestep")),
    warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("Bernoulli mixture likelihood", w)))
})

test_that("a labelled Pi follows the documented matching rules", {
  set.seed(8)
  P3 <- matrix(c(.8, .15, .05, .1, .8, .1, .05, .15, .8), 3, 3)
  z3 <- sample(0:2, 300, TRUE)
  d3 <- data.frame(y = rnorm(300) + z3, z3 = z3,
                   zf = factor(c("a", "b", "c")[z3 + 1L]))
  ref <- mcglm(y ~ mc(z3, P3), d3, gaussian(), method = "sub")
  # integer codes carry no labels: names that are not the codes are ignored
  Pn <- P3
  dimnames(Pn) <- list(c("u", "v", "w"), c("u", "v", "w"))
  expect_equal(unname(coef(mcglm(y ~ mc(z3, Pn), d3, gaussian(),
                                 method = "sub"))), unname(coef(ref)))
  # row names only: the columns follow the rows
  o <- c(3L, 1L, 2L)
  Pr <- P3[o, o]
  rownames(Pr) <- c("c", "a", "b")
  expect_equal(unname(coef(mcglm(y ~ mc(zf, Pr), d3, gaussian(),
                                 method = "sub"))), unname(coef(ref)))
  expect_equal(mismeasured:::.mcglm_align_Pi(Pr, c("a", "b", "c")),
               P3, ignore_attr = TRUE)
  # a dimension mismatch is left to the later check
  P2 <- .br_Pi
  dimnames(P2) <- list(c("a", "b"), c("a", "b"))
  expect_identical(mismeasured:::.mcglm_align_Pi(P2, c("a", "b", "c")), P2)
  expect_error(mcglm(y ~ mc(zf, P2), d3, gaussian(), method = "sub"))
})

test_that("estfun() and bread() explain why a method has none", {
  set.seed(5)
  n <- 500
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .8), rbinom(n, 1, .15))
  x <- rnorm(n)
  d <- data.frame(y = rpois(n, exp(.2 + .8 * z + .3 * x)), zh = zh, x = x)
  Pq <- matrix(c(.85, .15, .2, .8), 2, 2)
  fo <- suppressMessages(suppressWarnings(
    mcglm(y ~ mc(zh, Pq) + x, d, poisson(), method = c("naive", "onestep"),
          fix_omega = FALSE)))
  expect_error(sandwich::estfun(fo, method = "onestep"),
               "free mixture weights")

  # a method whose estimates are NA has no estimating functions either
  set.seed(1)
  n <- 400
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .8), rbinom(n, 1, .1))
  d2 <- data.frame(y = 1 + z + rnorm(n), zh = zh)
  ph <- mean(zh)
  pz <- (ph - .1) * (1 - ph) / (.9 * ph - .1 * (1 - ph))
  fit <- suppressWarnings(
    mcglm(y ~ mc(zh), d2, "gaussian", method = c("naive", "bca", "bcm"),
          p01 = .1, p10 = .9, pi_z = pz, vcov_corrected = FALSE))
  expect_true(all(is.na(coef(fit, "bcm"))))
  # bca and bcm are evaluated at the naive estimate, which exists
  expect_true(all(is.finite(sandwich::estfun(fit, method = "bcm"))))
})

test_that("merge_levels() checks the main-study proxies it is given", {
  set.seed(5)
  lev <- c("a", "b", "c", "d")
  n <- 2000
  z <- sample(0:3, n, TRUE, c(.5, .25, .1, .15))
  zh <- ifelse(runif(n) < .85, z, sample(0:3, n, TRUE))
  i <- unlist(lapply(0:3, function(j) sample(which(zh == j), 40)))
  zf <- factor(lev[z + 1L], levels = lev)
  zhf <- factor(lev[zh + 1L], levels = lev)
  map <- c(b = "b+c", c = "b+c")
  vi <- validation_sample(zf[i], index = i, strata = "z_hat")
  expect_error(merge_levels(vi, map), "unmerged main-study proxies")
  expect_error(merge_levels(vi, map, z_hat = zhf, main_weights = c(1, 2)),
               "main_weights must be positive")
  vm <- merge_levels(vi, map, z_hat = zhf, main_weights = rep(2, n))
  expect_identical(vm$strata_type, "user")
  expect_equal(unname(vm$N_strata[lev]),
               2 * as.numeric(table(zhf)[lev]))
})

test_that("validation_sample(sampling = 'poisson') needs its design", {
  set.seed(2)
  z <- rbinom(50, 1, .4)
  zh <- ifelse(z == 1, rbinom(50, 1, .8), rbinom(50, 1, .1))
  expect_error(validation_sample(z, zh, sampling = "poisson"),
               "needs the design weights")
  expect_error(validation_sample(z, zh, weights = rep(20, 50),
                                 sampling = "poisson", estimator = "ht"),
               "frame size N")
  v <- validation_sample(z, zh, weights = rep(20, 50), sampling = "poisson",
                         estimator = "ht", N = 1000)
  expect_identical(v$sampling, "poisson")
})

test_that("misclassification matrices without a valid root are reported", {
  expect_error(build.mc.matrix(matrix(c(.4, .6, .6, .4), 2, 2),
                               method = "log"),
               "no real logarithm")
  # a singular matrix has no generator
  expect_false(check.mc.matrix(list(matrix(.5, 2, 2))))
  C3 <- matrix(c(.1, .8, .1, .1, .1, .8, .8, .1, .1), 3, 3,
               dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  set.seed(4)
  df <- data.frame(zf = factor(sample(c("a", "b", "c"), 50, TRUE)))
  expect_error(misclass(df, list(zf = C3), k = 0.5),
               "has negative entries")
})

test_that("simex() falls back when the estimate has no finite covariance", {
  set.seed(31)
  n <- 600
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .8), rbinom(n, 1, .15))
  x <- rnorm(n)
  d <- data.frame(y = 1 + 1.5 * z + .3 * x + rnorm(n), z = factor(zh), x = x)
  zv <- rbinom(300, 1, .5)
  zhv <- ifelse(zv == 1, rbinom(300, 1, .8), rbinom(300, 1, .15))
  est <- estimate_mc(validation_sample(zv, zhv))
  ref <- simex(y ~ mc(z, est) + x, data = d)
  bad <- est
  bad$vcov[1, 1] <- NA
  expect_warning(fit <- simex(y ~ mc(z, bad) + x, data = d),
                 "no finite covariance")
  expect_identical(fit$mc.variance, "conditional")
  expect_equal(coef(fit), coef(ref))
  # the shrinkage rows exist only for the empirical-Bayes estimate
  expect_null(mismeasured:::.mc_shrink_penalty_rows(est, est$Pi))
})

test_that("iterated bcm falls back on the cs solver when Newton stops early", {
  set.seed(5)
  n <- 800
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .8), rbinom(n, 1, .15))
  x1 <- rnorm(n)
  y <- rpois(n, exp(.2 + .8 * z + .3 * x1))
  x <- cbind(1, x1)
  xi <- cbind(zh, x)
  psi <- unname(coef(glm(y ~ zh + x1, family = poisson())))[c(2, 1, 3)]
  p01 <- .15; p10 <- .2; pz <- .4
  c1 <- p01 * (1 - pz)
  c2 <- c1 - p10 * pz
  cs <- mismeasured:::.mcglm_fit_cs_bin(psi, y, xi, x, poisson(), c1, c2)
  expect_true(cs$converged)
  # one Newton step is not convergence: the cs root is returned instead
  one <- mismeasured:::.mcglm_fit_bcm_bin(psi, y, xi, x, poisson(), c1, c2,
                                          iterate = TRUE, max_iter = 1,
                                          details = TRUE)
  expect_true(one$converged)
  expect_equal(as.numeric(one$coefficients), as.numeric(cs$coefficients))
  full <- mismeasured:::.mcglm_fit_bcm_bin(psi, y, xi, x, poisson(), c1, c2,
                                           iterate = TRUE, details = TRUE)
  expect_equal(as.numeric(full$coefficients), as.numeric(cs$coefficients),
               tolerance = 1e-6)

  # K = 3
  P3 <- matrix(c(.8, .15, .05, .1, .8, .1, .05, .15, .8), 3, 3)
  pi3 <- c(.5, .3, .2)
  z3 <- sample(0:2, n, TRUE, pi3)
  zh3 <- vapply(z3, function(k) sample(0:2, 1, prob = P3[, k + 1L]), 0L)
  y3 <- rpois(n, exp(.2 + c(0, .6, 1)[z3 + 1L] + .3 * x1))
  xi3 <- cbind(zh3 == 1, zh3 == 2, x) * 1
  psi3 <- unname(coef(glm(y3 ~ factor(zh3) + x1,
                          family = poisson())))[c(2, 3, 1, 4)]
  cs3 <- mismeasured:::.mcglm_fit_cs_multi(psi3, y3, xi3, zh3, x, 3L,
                                           poisson(), P3, pi3)
  expect_true(cs3$converged)
  one3 <- mismeasured:::.mcglm_fit_bcm_multi(psi3, y3, xi3, zh3, x, 3L,
                                             poisson(), P3, pi3,
                                             iterate = TRUE, max_iter = 1,
                                             details = TRUE)
  expect_true(one3$converged)
  expect_equal(as.numeric(one3$coefficients), as.numeric(cs3$coefficients))
})

test_that("refit() says when the stored draws cannot be reused", {
  set.seed(31)
  n <- 400
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .8), rbinom(n, 1, .15))
  x <- rnorm(n)
  d <- data.frame(y = 1 + 1.5 * z + .3 * x + rnorm(n), z = factor(zh), x = x)
  zv <- rbinom(300, 1, .5)
  zhv <- ifelse(zv == 1, rbinom(300, 1, .8), rbinom(300, 1, .15))
  est <- estimate_mc(validation_sample(zv, zhv))
  fit <- simex(y ~ mc(z, est) + x, data = d, method = "standard", B = 5,
               mc_variance = "draws", mc_draws = 3)
  expect_false(is.null(fit$mc.draws))
  fit$mc.draws$theta <- list()
  expect_warning(r <- refit(fit, extrapolation = "linear"),
                 "no per-draw simulation results")
  expect_identical(r$mc.variance, "conditional")
  expect_match(r$vcov.assumption, "fixed Pi")
})

test_that("interval and range helpers handle their edge cases", {
  set.seed(12)
  zv <- rbinom(200, 1, .5)
  zhv <- ifelse(zv == 1, 1L, rbinom(200, 1, .2))   # class 1 never missed
  est <- estimate_mc(validation_sample(zv, zhv),
                     control = control_mc(on_ill = "none"))
  ci <- confint(est)
  one <- which(abs(ci[, 2] - 1) < 1e-12)
  expect_length(one, 1L)
  expect_lt(ci[one, 1], 1)
  expect_gt(ci[one, 1], 0.9)
  # limits of another parameterisation are returned as they are
  out <- matrix(c(.1, .2), 1, 2)
  expect_identical(mismeasured:::.mc_ci_pi_cells(est, out, 0.5, 0.1, 0.95),
                   out)
  # no joint covariance when the estimate's rows are not available
  bad <- est
  bad$rows <- NULL
  expect_null(mismeasured:::.mc_range_joint_vcov(
    matrix(0, 5, 2), matrix(0, 2, length(est$eta)), bad, rep(1, 5)))
})

test_that("remaining input checks of the audit and matrix helpers", {
  set.seed(6)
  lev <- c("a", "b", "c", "d")
  n <- 2000
  z <- sample(0:3, n, TRUE, c(.5, .25, .1, .15))
  zh <- ifelse(runif(n) < .85, z, sample(0:3, n, TRUE))
  i <- unlist(lapply(0:3, function(j) sample(which(zh == j), 40)))
  zf <- factor(lev[z + 1L], levels = lev)
  zhf <- factor(lev[zh + 1L], levels = lev)
  map <- c(b = "b+c", c = "b+c")
  # an internal audit that carries its own proxies still needs the main
  # study's to keep the sampling fractions, and they must agree
  vi <- validation_sample(zf[i], zhf[i], index = i, strata = "z_hat")
  expect_error(merge_levels(vi, map), "unmerged main-study proxies")
  expect_error(merge_levels(vi, map, z_hat = rev(zhf)),
               "does not match the audit's proxies")
  expect_s3_class(merge_levels(vi, map, z_hat = zhf), "mc_validation")

  # Poisson sampling with the Horvitz-Thompson estimator needs N itself
  expect_error(
    validation_sample(zf[i], zhf[i], weights = rep(n / length(i), length(i)),
                      estimator = "ht", sampling = "poisson",
                      N_strata = table(zhf)),
    "needs the frame size N|no strata")

  # a singular K = 3 matrix has no generator
  expect_false(check.mc.matrix(list(matrix(1 / 3, 3, 3))))

  # an integer-coded proxy has no labels to match
  P3 <- matrix(c(.8, .15, .05, .1, .8, .1, .05, .15, .8), 3, 3,
               dimnames = list(c("u", "v", "w"), c("u", "v", "w")))
  expect_identical(mismeasured:::.mcglm_align_Pi(P3, NULL), P3)
})

test_that("the uncorrected bca/bcm covariance is the naive sandwich", {
  set.seed(5)
  n <- 500
  z <- rbinom(n, 1, .4)
  zh <- ifelse(z == 1, rbinom(n, 1, .8), rbinom(n, 1, .15))
  x1 <- rnorm(n)
  y <- rpois(n, exp(.2 + .8 * z + .3 * x1))
  x <- cbind(1, x1)
  xi <- cbind(zh, x)
  psi <- unname(coef(glm(y ~ zh + x1, family = poisson())))[c(2, 1, 3)]
  expect_equal(
    mismeasured:::.mcglm_vcov_bc_bin(psi, y, xi, x, poisson()),
    mismeasured:::.mcglm_vcov_naive(psi, y, xi, poisson()))
  z3 <- sample(0:2, n, TRUE)
  xi3 <- cbind(z3 == 1, z3 == 2, x) * 1
  psi3 <- unname(coef(glm(y ~ factor(z3) + x1,
                          family = poisson())))[c(2, 3, 1, 4)]
  expect_equal(
    mismeasured:::.mcglm_vcov_bc_multi(psi3, y, xi3, z3, x, 3L, poisson()),
    mismeasured:::.mcglm_vcov_naive_multi(psi3, y, xi3, z3, x, 3L, poisson()))
})
