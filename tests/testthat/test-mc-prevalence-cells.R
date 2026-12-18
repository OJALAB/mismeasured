# Saturated prevalence formulas: the prevalence is solved cell by cell on
# the probability scale, and classes with prevalence 0 in a cell are fixed.

# K = 4 external audit with design weights and a 3-level factor; class 3
# never occurs at level "c" of the audit.
.cells_audit <- function(seed = 1L, nv = 400L, empty = TRUE) {
  set.seed(seed)
  g <- factor(sample(c("a", "b", "c"), nv, TRUE, prob = c(.5, .3, .2)))
  pr <- rbind(a = c(.4, .3, .2, .1), b = c(.1, .2, .3, .4), c = c(.3, .3, .4, 0))
  if (!empty) pr["c", ] <- c(.3, .3, .3, .1)
  z <- vapply(as.character(g), function(l) sample.int(4L, 1L, prob = pr[l, ]),
              1L) - 1L
  err <- rbinom(nv, 1L, 0.2)
  zh <- ifelse(err == 1L, (z + sample(1:3, nv, TRUE)) %% 4L, z)
  data.frame(z = z, zh = zh, g = g, w = runif(nv, 1, 4))
}

test_that("a factor prevalence gives the design-weighted shares of each cell", {
  a <- .cells_audit()
  vs <- validation_sample(a$z, a$zh, weights = a$w, data = a["g"])
  expect_warning(
    e <- estimate_mc(vs, K = 4L, prevalence_formula = ~ g),
    "no unit of class '3' in 'c'.*fixed at 0")
  P <- matrix(e$map(e$eta)$alpha, 4L)
  shares <- t(sapply(c("a", "b", "c"), function(l) {
    i <- a$g == l
    tapply(a$w[i], factor(a$z[i], levels = 0:3), sum, default = 0) /
      sum(a$w[i])
  }))
  expect_equal(unname(t(P)), unname(shares), tolerance = 1e-12)
  expect_equal(e$prevalence$zero,
               data.frame(class = "3", cell = "c", stringsAsFactors = FALSE))
  # 3 classes x 3 cells, less the fixed one
  expect_length(e$blocks$prevalence, 8L)
  expect_true(all(is.finite(e$vcov)))
  expect_true("pi[2,b]" %in% names(e$eta))
  # SE of a share: sqrt(sum w^2 (Z - p)^2) / sum w within its cell
  i <- a$g == "b"
  p <- shares["b", "3"]
  se <- sqrt(sum(a$w[i]^2 * ((a$z[i] == 3) - p)^2)) / sum(a$w[i])
  expect_equal(sqrt(e$vcov["pi[3,b]", "pi[3,b]"]), se, tolerance = 1e-8)
  expect_output(print(e), "Prevalence fixed at 0: class '3' in 'c'")
  expect_output(print(diagnose_mc(e)), "prevalence fixed at 0: class '3' in 'c'")
})

test_that("the cell EM returns the boundary maximum likelihood with exact zeros", {
  set.seed(3)
  K <- 4L
  Pi <- matrix(0.1, K, K)
  diag(Pi) <- 0.7
  # proxy counts that put the unconstrained solution of class 0 below 0
  n_j <- c(10, 300, 250, 240)
  pi <- mismeasured:::.mc_cell_em(Pi, n_j)
  expect_equal(pi[1L], 0)
  # independent check: optimise over the logits of classes 1..3
  nll <- function(b) -sum(n_j * log(Pi[, -1L] %*% (exp(b) / sum(exp(b)))))
  o <- optim(c(0, 0, 0), nll, method = "BFGS",
             control = list(reltol = 1e-15, maxit = 1000))
  expect_equal(pi[-1L], exp(o$par) / sum(exp(o$par)), tolerance = 1e-6)
  # KKT: derivative at most 1 at the zero, 1 on the support
  g <- colSums(n_j / sum(n_j) * Pi / drop(Pi %*% pi))
  expect_lte(g[1L], 1)
  expect_equal(g[-1L], rep(1, 3), tolerance = 1e-8)
  # interior: the unconstrained solution Pi^{-1} p
  p <- c(.3, .3, .2, .2)
  expect_equal(mismeasured:::.mc_cell_em(Pi, p), as.numeric(solve(Pi, p)),
               tolerance = 1e-10)
})

test_that("prevalence = 'em' by cell fixes cells at the boundary", {
  a <- .cells_audit(empty = FALSE)
  vs <- validation_sample(a$z, a$zh, weights = a$w, data = a["g"])
  main <- expand.grid(zh = 0:3, g = c("a", "b", "c"))
  # cell "c" has almost no proxy 0: its class-0 prevalence is at 0
  main$n <- c(200, 150, 100, 50, 80, 120, 160, 200, 1, 150, 150, 100)
  expect_warning(
    e <- estimate_mc(vs, z_hat = main$zh, K = 4L, main_weights = main$n,
                     data = main, prevalence_formula = ~ g,
                     control = control_mc(prevalence = "em")),
    "maximum-likelihood prevalence is 0 for class '0' in 'c'")
  P <- matrix(e$map(e$eta)$alpha, 4L)
  for (l in c("a", "b", "c")) {
    p <- tapply(main$n[main$g == l], main$zh[main$g == l], sum)
    expect_equal(P[, match(l, c("a", "b", "c"))],
                 mismeasured:::.mc_cell_em(unname(e$Pi), as.numeric(p)),
                 tolerance = 1e-8, label = l)
  }
  expect_equal(P[1L, 3L], 0)
  expect_true(all(is.finite(e$vcov)))
  # a fit with the estimate runs and has finite standard errors
  set.seed(4)
  df <- main[rep(seq_len(nrow(main)), main$n), c("zh", "g")]
  df$y <- rpois(nrow(df), exp(0.2 + 0.3 * df$zh))
  fit <- suppressWarnings(mcglm(y ~ mc(zh) + g, data = df, family = poisson(),
                                K = 4L, validation = vs,
                                prevalence_formula = ~ g,
                                method = c("sub", "ec", "il"),
                                mc_control = control_mc(prevalence = "em")))
  for (m in c("sub", "ec", "il"))
    expect_true(all(is.finite(fit$se[[m]])), label = m)
})

test_that("cells of the main study need validation units", {
  a <- .cells_audit()
  a <- a[a$g != "c", ]
  a$g <- droplevels(a$g)
  vs <- validation_sample(a$z, a$zh, data = a["g"])
  main <- data.frame(zh = 0:3, g = factor(c("a", "b", "c", "a")))
  expect_error(estimate_mc(vs, z_hat = main$zh, K = 4L, data = main,
                           prevalence_formula = ~ g),
               "cell\\(s\\) 'c' have no validation unit")
})

test_that("prevalence_prior gives the posterior mode of each cell", {
  a <- .cells_audit()
  vs <- validation_sample(a$z, a$zh, weights = a$w, data = a["g"])
  e0 <- suppressWarnings(estimate_mc(vs, K = 4L, prevalence_formula = ~ g))
  e00 <- suppressWarnings(estimate_mc(vs, K = 4L, prevalence_formula = ~ g,
                                      control = control_mc(prevalence_prior = 0)))
  expect_identical(e00$eta, e0$eta)
  expect_no_warning(
    e <- estimate_mc(vs, K = 4L, prevalence_formula = ~ g,
                     control = control_mc(prevalence_prior = 5)))
  P <- t(matrix(e$map(e$eta)$alpha, 4L))
  cnt <- t(sapply(c("a", "b", "c"), function(l) {
    i <- a$g == l
    tapply(a$w[i], factor(a$z[i], levels = 0:3), sum, default = 0)
  }))
  pb <- colSums(cnt) / sum(cnt)
  f <- rowSums(cnt) / as.numeric(table(a$g))
  closed <- (cnt + outer(5 * f, pb)) / (rowSums(cnt) + 5 * f)
  expect_equal(unname(P), unname(closed), tolerance = 1e-12)
  expect_null(e$prevalence$zero)
  expect_gt(P[3L, 4L], 0)
  expect_length(e$blocks$prevalence, 9L)
  expect_equal(e$prevalence$prior$c, 5)
  # the penalty enters the bread: SE = sqrt(sum w^2 (Z - p)^2) / (sum w + c f)
  i <- a$g == "b"
  p <- P[2L, 4L]
  se <- sqrt(sum(a$w[i]^2 * ((a$z[i] == 3) - p)^2)) / (sum(a$w[i]) + 5 * f[[2L]])
  expect_equal(sqrt(e$vcov["pi[3,b]", "pi[3,b]"]), se, tolerance = 1e-8)
  expect_error(control_mc(prevalence_prior = -1), "non-negative")
})

test_that("the cell MAP EM maximises the penalised likelihood", {
  K <- 4L
  Pi <- matrix(0.1, K, K)
  diag(Pi) <- 0.7
  n_j <- c(10, 300, 250, 240)
  a <- 5 * c(0.1, 0.3, 0.3, 0.3)
  p <- mismeasured:::.mc_cell_map_em(Pi, n_j, a)
  obj <- function(b) {
    q <- exp(c(0, b)) / sum(exp(c(0, b)))
    -(sum(n_j * log(Pi %*% q)) + sum(a * log(q)))
  }
  o <- optim(c(0, 0, 0), obj, method = "BFGS",
             control = list(reltol = 1e-15, maxit = 1000))
  expect_equal(p, exp(c(0, o$par)) / sum(exp(c(0, o$par))), tolerance = 1e-6)
  expect_true(all(p > 0))
  # with a = 0 it is the maximum likelihood, which has a zero here
  expect_equal(mismeasured:::.mc_cell_map_em(Pi, n_j, rep(0, K), maxit = 1e5)[1L],
               0, tolerance = 1e-3)
})
