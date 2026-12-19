# simex() fixes the seed of its own simulation but must leave the caller's
# random-number stream alone. It used to call set.seed(seed) on the global
# stream for mc() terms, so in a loop "generate data, then simex()" every
# data set after the first was the same.

.rng_gen <- function(n = 200) {
  z <- rbinom(n, 1, 0.4)
  zs <- ifelse(z == 1, rbinom(n, 1, 0.85), rbinom(n, 1, 0.1))
  data.frame(y = 1 + z + rnorm(n), z = factor(zs), zn = zs + rnorm(n, sd = 0.3))
}
Pi_rng <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
.rng_fits <- list(
  standard = function(d) simex(y ~ mc(z, Pi_rng), data = d,
                               method = "standard", B = 5),
  improved_lambda0 = function(d) simex(y ~ mc(z, Pi_rng), data = d),
  improved_lambda1 = function(d) simex(y ~ mc(z, Pi_rng), data = d,
                                       lambda = c(0.5, 1), B = 3),
  me = function(d) simex(y ~ me(zn, 0.3), data = d, B = 5)
)

test_that("simex() does not change the caller's random-number stream", {
  for (nm in names(.rng_fits)) {
    set.seed(123)
    with_fit <- vapply(1:3, function(r) {
      d <- .rng_gen()
      .rng_fits[[nm]](d)
      sum(d$y)
    }, numeric(1))
    set.seed(123)
    without <- vapply(1:3, function(r) sum(.rng_gen()$y), numeric(1))
    expect_identical(with_fit, without, info = nm)
    expect_equal(length(unique(with_fit)), 3L, info = nm)
  }
})

test_that("simex() with an estimated matrix leaves the stream alone too", {
  set.seed(5)
  d <- .rng_gen(400)
  zv <- rbinom(150, 1, 0.4)
  est <- estimate_mc(validation_sample(
    zv, ifelse(zv == 1, rbinom(150, 1, 0.85), rbinom(150, 1, 0.1))))
  set.seed(77)
  for (lam in list(0, 1))
    simex(y ~ mc(z, est), data = d, lambda = lam, mc_draws = 5)
  simex(y ~ mc(z, est), data = d, method = "standard", B = 5, mc_draws = 5)
  after <- runif(1)
  set.seed(77)
  expect_identical(after, runif(1))
})

test_that("results are reproducible for a seed and differ across seeds", {
  set.seed(9)
  d <- .rng_gen(300)
  f <- function(seed) coef(simex(y ~ mc(z, Pi_rng), data = d, lambda = 1,
                                 B = 2, seed = seed))
  a <- f(1)
  runif(10)                       # the stream position must not matter
  expect_identical(f(1), a)
  expect_false(identical(f(2), a))
})

test_that("simex() does not create .Random.seed when there was none", {
  set.seed(9)
  d <- .rng_gen(300)
  old <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", old, envir = globalenv()))
  rm(".Random.seed", envir = globalenv())
  simex(y ~ mc(z, Pi_rng), data = d, lambda = 1)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})
