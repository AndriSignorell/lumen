test_that("definition", {
  x <- seq(-1, 4, 0.5)
  m <- pnorm(3) - pnorm(0)
  expect_equal(dtrunc(x, dnorm, pnorm, lower = 0, upper = 3),
               ifelse(x > 0 & x <= 3, dnorm(x) / m, 0))
  expect_equal(ptrunc(x, pnorm, lower = 0, upper = 3),
               pmin(pmax((pnorm(x) - pnorm(0)) / m, 0), 1))
  expect_equal(ptrunc(x, pnorm, lower = 0, upper = 3, lower.tail = FALSE),
               1 - ptrunc(x, pnorm, lower = 0, upper = 3))
  expect_equal(qtrunc(c(0, 0.3, 1), pnorm, qnorm, lower = 0, upper = 3),
               c(0, qnorm(pnorm(0) + 0.3 * m), 3))
  # by name
  expect_identical(dtrunc(x, distn = "norm", lower = 0),
                   dtrunc(x, dnorm, pnorm, lower = 0))
})

test_that("without bounds nothing changes", {
  x <- c(-Inf, -2, 0.3, 5, Inf)
  expect_equal(dtrunc(x, distn = "norm", mean = 1), dnorm(x, 1))
  expect_equal(ptrunc(x, distn = "norm", mean = 1), pnorm(x, 1))
  p <- c(0, 1e-10, 0.4, 1)
  expect_equal(qtrunc(p, distn = "norm"), qnorm(p))
})

test_that("p and q are inverse for all sorts of distributions", {
  p <- c(1e-6, 0.01, 0.4, 0.6, 0.99)
  chk <- function(distn, lower, upper, ...) for (lt in c(TRUE, FALSE)) {
    q <- qtrunc(p, distn = distn, ..., lower = lower, upper = upper,
                lower.tail = lt)
    expect_true(all(q >= lower & q <= upper))
    expect_equal(ptrunc(q, distn = distn, ..., lower = lower, upper = upper,
                        lower.tail = lt), p, tolerance = 1e-6)
  }
  chk("norm", -1, 2)
  chk("norm", 2, Inf)
  chk("norm", -Inf, -2)
  chk("gamma", 5, 8, shape = 2)
  chk("gompertz", 70, Inf, shape = 0.1, rate = 3e-5)
  chk("gengamma", 1, 9, mu = 1, sigma = 0.5, shape = -0.3)
  chk("gb2", 1, Inf, shape1 = 2, shape3 = 0.7)
  chk("gpd", 1, 5, shape = 0.3)
  chk("gumbel", 1, 5)
})

test_that("far out in the tail", {
  # exponential: memoryless
  expect_equal(ptrunc(702, pexp, lower = 700), pexp(2))
  expect_equal(qtrunc(0.3, pexp, qexp, lower = 700), 700 + qexp(0.3))
  # normal, either side; Mill's ratio
  for (s in c(1, -1)) {
    b <- if (s == 1) list(lower = 40) else list(upper = -40)
    m <- do.call(qtrunc, c(list(0.5, pnorm, qnorm), b))
    expect_equal(abs(m) - 40, log(2) / 40, tolerance = 2e-3)
  }
  expect_equal(dtrunc(40.01, dnorm, pnorm, lower = 40), 40.02 * exp(-0.40005),
               tolerance = 1e-3)
})

test_that("discrete: the lower bound is excluded, the upper included", {
  d <- dtrunc(0:6, dpois, ppois, lambda = 1.5, lower = 0, upper = 4)
  expect_equal(d, c(0, dpois(1:4, 1.5) / sum(dpois(1:4, 1.5)), 0, 0))
  p <- ptrunc(0:6, ppois, lambda = 1.5, lower = 0, upper = 4)
  expect_equal(p, cumsum(d))
  expect_equal(qtrunc(c(0.01, d[2] + 0.01, 0.999), ppois, qpois, lambda = 1.5,
                      lower = 0, upper = 4), c(1, 2, 4))
  set.seed(1)
  z <- rtrunc(3000, distn = "pois", lambda = 1.5, lower = 0, upper = 4)
  expect_setequal(z, 1:4)
  expect_gt(chisq.test(table(z), p = d[2:5])$p.value, 1e-3)
})

test_that("conditional survival", {
  S <- function(t) pgompertz(t, 0.1, 3e-5, lower.tail = FALSE)
  expect_equal(ptrunc(85, distn = "gompertz", shape = 0.1, rate = 3e-5,
                      lower = 70, lower.tail = FALSE), S(85) / S(70))
  # from 70 on it is a Gompertz distribution again, with a higher rate
  set.seed(1)
  z <- rtrunc(2000, distn = "gompertz", shape = 0.1, rate = 3e-5, lower = 70)
  expect_gt(ks.test(z - 70, pgompertz, 0.1, 3e-5 * exp(7))$p.value, 1e-3)
})

test_that("bounds and parameters are vectorized", {
  expect_equal(ptrunc(80, distn = "norm", mean = 75, sd = 10,
                      lower = c(60, 70, 78)),
               vapply(c(60, 70, 78), function(l)
                 ptrunc(80, distn = "norm", mean = 75, sd = 10, lower = l), 1))
  expect_equal(ptrunc(1:3, pnorm, mean = 1:3, lower = 0),
               mapply(function(q, m) ptrunc(q, pnorm, mean = m, lower = 0), 1:3, 1:3))
  expect_equal(qtrunc(0.5, pnorm, qnorm, lower = c(-Inf, 0, 3)),
               vapply(c(-Inf, 0, 3), function(l)
                 qtrunc(0.5, pnorm, qnorm, lower = l), 1))
  set.seed(1)
  z <- rtrunc(300, distn = "norm", lower = c(-1, 0, 5))
  expect_true(all(z > c(-1, 0, 5)))
  expect_length(rtrunc(0, distn = "norm"), 0)
})

test_that("a function of the user is found, missing values are passed on", {
  f <- function() {
    dfoo <- function(x, log = FALSE) dnorm(x, 3, log = log)
    pfoo <- function(q, ...) pnorm(q, 3, ...)
    dtrunc(4, distn = "foo", lower = 3)
  }
  expect_equal(f(), 2 * dnorm(1))
  expect_identical(is.na(dtrunc(c(1, NA), dnorm, pnorm, lower = 0)),
                   c(FALSE, TRUE))
  expect_identical(is.na(ptrunc(c(1, NA), pnorm, lower = 0)), c(FALSE, TRUE))
  expect_true(is.na(qtrunc(NA_real_, pnorm, qnorm, lower = 0)))
  expect_true(is.na(ptrunc(1, pnorm, lower = NA_real_)))
})

test_that("invalid bounds", {
  expect_error(dtrunc(1, dnorm, pnorm, lower = 2, upper = 1), "smaller")
  expect_error(dtrunc(1, dnorm, pnorm, lower = "a"), "numeric")
  expect_warning(r <- dtrunc(1, dunif, punif, lower = 2), "no probability")
  expect_identical(r, NaN)
  expect_warning(r <- qtrunc(0.5, punif, qunif, lower = 2), "no probability")
  expect_identical(r, NaN)
})

test_that("without bounds it is the distribution itself, on all scales", {
  lp <- c(-1e5, -1000, -50, -1, -1e-5, -1e-20)
  pr <- c(0, 1e-300, 1e-20, 0.2, 0.7, 1 - 1e-6, 1)
  same <- function(distn, ...) {
    q <- get(paste0("q", distn)); p <- get(paste0("p", distn))
    for (lt in c(TRUE, FALSE)) {
      expect_equal(qtrunc(lp, distn = distn, ..., lower.tail = lt, log.p = TRUE),
                   q(lp, ..., lower.tail = lt, log.p = TRUE))
      expect_equal(qtrunc(pr, distn = distn, ..., lower.tail = lt),
                   q(pr, ..., lower.tail = lt))
      x <- c(-30, -5, 0, 0.5, 5, 30)
      expect_equal(ptrunc(x, distn = distn, ..., lower.tail = lt, log.p = TRUE),
                   p(x, ..., lower.tail = lt, log.p = TRUE))
    }
  }
  same("norm"); same("exp"); same("gamma", shape = 3)
  same("weibull", shape = 2); same("pois", lambda = 4)
  expect_equal(qtrunc(-50, distn = "norm", lower.tail = FALSE, log.p = TRUE),
               9.6748253, tolerance = 1e-7)
})

test_that("small tail probabilities of a truncated distribution", {
  # exponential from 2 on: memoryless
  for (l in c(-1000, -50, -1))
    expect_equal(qtrunc(l, pexp, qexp, lower = 2, lower.tail = FALSE,
                        log.p = TRUE), 2 - l)
  expect_equal(ptrunc(1002, pexp, lower = 2, lower.tail = FALSE, log.p = TRUE),
               -1000)
  # close to 1
  expect_equal(ptrunc(42, pexp, lower = 2, log.p = TRUE), -exp(-40))
  # discrete: every step is found again
  k <- 1:25
  for (lt in c(TRUE, FALSE)) {
    l <- ptrunc(k, ppois, lambda = 4, lower = 0, lower.tail = lt, log.p = TRUE)
    i <- l < -1e-12
    expect_equal(qtrunc(l[i], ppois, qpois, lambda = 4, lower = 0,
                        lower.tail = lt, log.p = TRUE), k[i])
  }
})

test_that("rtrunc() returns n values", {
  set.seed(1)
  expect_length(rtrunc(1, distn = "norm", mean = 1:3), 1)
  expect_length(rtrunc(2, distn = "norm", mean = 1:3, lower = 1:5), 2)
  z <- rtrunc(6, distn = "norm", mean = c(0, 100, 200))
  expect_equal(round(z / 100), rep(0:2, 2))
  expect_length(rtrunc(c(5, 6, 7), distn = "norm"), 3)
})

test_that("steps of discrete distributions, plain and as logarithms", {
  k <- 1:14
  for (lt in c(TRUE, FALSE)) for (lg in c(TRUE, FALSE)) {
    p <- ptrunc(k, ppois, lambda = 4, lower = 0, lower.tail = lt)
    expect_equal(qtrunc(if (lg) log(p) else p, ppois, qpois, lambda = 4,
                        lower = 0, lower.tail = lt, log.p = lg), k)
  }
})

test_that("parameters are not taken for the arguments of the wrapper", {
  pf <- function(q, a, b, lower.tail = TRUE, log.p = FALSE)
    punif(q, a, b, lower.tail, log.p)
  df <- function(x, a, b, log = FALSE) dunif(x, a, b, log)
  qf <- function(p, a, b, lower.tail = TRUE, log.p = FALSE)
    qunif(p, a, b, lower.tail, log.p)
  expect_equal(dtrunc(4, df, pf, a = 0, b = 10, lower = 2), 1 / 8)
  expect_equal(ptrunc(4, pf, a = 0, b = 10, lower = 2), 1 / 4)
  expect_equal(qtrunc(0.25, pf, qf, a = 0, b = 10, lower = 2), 4)
  expect_equal(ptrunc(3, distn = "binom", size = 5, prob = 0.4, lower = 0),
               sum(dbinom(1:3, 5, 0.4)) / (1 - 0.6^5))
})

test_that("the tolerance for steps does not affect continuous distributions", {
  p <- c(2^-53, 1e-12, 0.3, 1 - 1e-12, 1 - 2^-53)
  for (lt in c(TRUE, FALSE)) {
    # nothing cut off: identical, also if the bounds are outside the support
    expect_identical(qtrunc(p, distn = "norm", lower.tail = lt),
                     qnorm(p, lower.tail = lt))
    expect_identical(ptrunc(-3:9, distn = "pois", lambda = 4, lower.tail = lt),
                     ppois(-3:9, 4, lower.tail = lt))
    expect_identical(qtrunc(p, distn = "exp", lower = -1, lower.tail = lt),
                     qexp(p, lower.tail = lt))
    expect_identical(qtrunc(p, distn = "unif", lower = 0, upper = 1,
                            lower.tail = lt), qunif(p, lower.tail = lt))
    # truncated, in closed form
    expect_equal(qtrunc(p, distn = "exp", lower = 2, lower.tail = lt),
                 2 + qexp(p, lower.tail = lt), tolerance = 1e-8)
  }
  expect_equal(qtrunc(1 - 2^-53, distn = "norm", lower = 0),
               qnorm(2^-54, lower.tail = FALSE), tolerance = 1e-8)
  # a mixture of truncated and not
  expect_identical(qtrunc(1 - 2^-53, distn = "norm", lower = c(-Inf, 0))[1],
                   qnorm(1 - 2^-53))
  # whole numbers are nothing special
  expect_equal(qtrunc(punif(7, 0, 10), distn = "unif", min = 0, max = 10), 7)
  expect_equal(qtrunc(0.5, distn = "unif", min = 0, max = 10, lower = 4), 7)
})
