test_that("counts", {
  d <- dzinfl(0:5, dpois, ppois, lambda = 2, probZero = 0.3)
  expect_equal(d, 0.3 * (0:5 == 0) + 0.7 * dpois(0:5, 2))
  expect_equal(dzinfl(0:5, distn = "pois", lambda = 2, probZero = 0.3), d)
  expect_equal(pzinfl(-1:5, ppois, lambda = 2, probZero = 0.3), c(0, cumsum(d)))
  expect_equal(pzinfl(-1:5, ppois, lambda = 2, probZero = 0.3, lower.tail = FALSE),
               1 - c(0, cumsum(d)))
  expect_equal(dzinfl(0:2, dpois, ppois, lambda = 2, probZero = 0.3, log = TRUE),
               log(d[1:3]))
  expect_equal(pzinfl(2, ppois, lambda = 2, probZero = 0.3, log.p = TRUE),
               log(sum(d[1:3])))
})

test_that("quantiles of counts", {
  p <- pzinfl(0:8, ppois, lambda = 2, probZero = 0.3)
  q <- function(p, ...) qzinfl(p, ppois, qpois, lambda = 2, probZero = 0.3, ...)
  expect_equal(q(p), 0:8)
  expect_equal(q(p + 1e-9), 1:9)
  expect_equal(q(c(0, 0.1, 0.3)), c(0, 0, 0))
  s <- pzinfl(0:8, ppois, lambda = 2, probZero = 0.3, lower.tail = FALSE)
  expect_equal(q(s, lower.tail = FALSE), 0:8)
  expect_equal(q(log(p), log.p = TRUE), 0:8)
  expect_equal(q(1, lower.tail = FALSE), 0)
})

test_that("continuous: probability at 0, density elsewhere", {
  # the density of this gamma distribution is infinite at 0
  d <- function(x, ...) dzinfl(x, distn = "gamma", shape = 0.5, probZero = 0.3, ...)
  expect_equal(d(c(-1, 0, 2)), c(0, 0.3, 0.7 * dgamma(2, 0.5)))
  expect_equal(pzinfl(c(-1, 0, 2), distn = "gamma", shape = 0.5, probZero = 0.3),
               c(0, 0.3, 0.3 + 0.7 * pgamma(2, 0.5)))
  p <- c(0.1, 0.3, 0.31, 0.9, 1)
  q <- qzinfl(p, distn = "gamma", shape = 0.5, probZero = 0.3)
  expect_equal(q, c(0, 0, qgamma(c(0.01, 0.6, 0.7) / 0.7, 0.5)[1:2], Inf))
  expect_equal(qzinfl(1 - p, distn = "gamma", shape = 0.5, probZero = 0.3,
                      lower.tail = FALSE), q)
  # the maximum likelihood estimate is the share of zeros
  set.seed(1)
  x  <- rzinfl(2000, distn = "gamma", shape = 0.5, probZero = 0.3)
  o  <- optimize(function(z) sum(dzinfl(x, distn = "gamma", shape = 0.5,
                                        probZero = z, log = TRUE)),
                 c(0.01, 0.99), maximum = TRUE)
  expect_equal(o$maximum, mean(x == 0), tolerance = 1e-3)
})

test_that("the limits 0 and 1 of probZero", {
  expect_equal(dzinfl(0:3, dpois, ppois, lambda = 2), dpois(0:3, 2))
  expect_equal(qzinfl(c(0, 0.5, 1), ppois, qpois, lambda = 2), qpois(c(0, 0.5, 1), 2))
  expect_equal(dzinfl(0:1, dpois, ppois, lambda = 2, probZero = 1), c(1, 0))
  expect_equal(pzinfl(0:1, ppois, lambda = 2, probZero = 1), c(1, 1))
  for (lt in c(TRUE, FALSE))
    expect_equal(qzinfl(c(0, 0.5, 1), ppois, qpois, lambda = 2, probZero = 1,
                        lower.tail = lt), c(0, 0, 0))
  expect_true(all(rzinfl(20, rpois, lambda = 2, probZero = 1) == 0))
  # a distribution that starts above 0
  expect_equal(qzinfl(c(0, 0.1, 0.6), punif, qunif, min = 2, max = 4,
                      probZero = 0.2), c(0, 0, 3))
})

test_that("hurdle model with a truncated distribution", {
  dP <- function(x, ...) dtrunc(x, distn = "pois", ..., lower = 0)
  pP <- function(q, ...) ptrunc(q, distn = "pois", ..., lower = 0)
  d <- dzinfl(0:40, dP, pP, lambda = 2, probZero = 0.4)
  expect_equal(d[1], 0.4)
  expect_equal(sum(d), 1)
})

test_that("vectorized, missing values, invalid arguments", {
  expect_equal(dzinfl(0, dpois, ppois, lambda = 1:3, probZero = 0.2),
               0.2 + 0.8 * dpois(0, 1:3))
  expect_equal(dzinfl(0:1, dpois, ppois, lambda = 2, probZero = c(0.2, 0.5)),
               c(0.2 + 0.8 * dpois(0, 2), 0.5 * dpois(1, 2)))
  expect_identical(is.na(dzinfl(c(0, NA), dpois, ppois, lambda = 2,
                                probZero = 0.1)), c(FALSE, TRUE))
  expect_true(is.na(dzinfl(0, dpois, ppois, lambda = 2, probZero = NA_real_)))
  expect_true(is.na(qzinfl(NA_real_, ppois, qpois, lambda = 2, probZero = 0.1)))
  expect_error(dzinfl(0, dpois, ppois, lambda = 2, probZero = 1.1), "probZero")
  expect_error(dzinfl(0, dnorm, pnorm, probZero = 0.1), "negative")
  expect_warning(qzinfl(2, ppois, qpois, lambda = 2, probZero = 0.1), "NaN")
})

test_that("random numbers", {
  set.seed(1)
  z <- rzinfl(4000, distn = "nbinom", size = 2, mu = 3, probZero = 0.4)
  z <- pmin(z, 8)
  p <- dzinfl(0:7, distn = "nbinom", size = 2, mu = 3, probZero = 0.4)
  expect_gt(chisq.test(table(factor(z, 0:8)), p = c(p, 1 - sum(p)))$p.value, 1e-3)
  expect_length(rzinfl(0, rpois, lambda = 1), 0)
})

test_that("without additional zeros it is the distribution itself", {
  lp <- c(-1e5, -1000, -50, -1, -1e-5, -1e-20)
  for (lt in c(TRUE, FALSE)) {
    expect_identical(qzinfl(lp, distn = "exp", lower.tail = lt, log.p = TRUE),
                     qexp(lp, lower.tail = lt, log.p = TRUE))
    expect_identical(qzinfl(lp, distn = "pois", lambda = 4, lower.tail = lt,
                            log.p = TRUE),
                     qpois(lp, 4, lower.tail = lt, log.p = TRUE))
    for (x in c(0, 1, 30, 1000))
      expect_equal(pzinfl(x, distn = "pois", lambda = 4, lower.tail = lt,
                          log.p = TRUE), ppois(x, 4, lt, TRUE))
  }
  expect_identical(qzinfl(-1000, distn = "exp", lower.tail = FALSE,
                          log.p = TRUE), 1000)
  expect_equal(dzinfl(0, distn = "pois", lambda = 1000, log = TRUE), -1000)
  expect_equal(pzinfl(0, distn = "pois", lambda = 1000, log.p = TRUE), -1000)
})

test_that("small probabilities with additional zeros", {
  # upper tail: scaled by 0.7
  expect_equal(pzinfl(1000, distn = "exp", probZero = 0.3, lower.tail = FALSE,
                      log.p = TRUE), log(0.7) - 1000)
  expect_equal(qzinfl(log(0.7) - 1000, distn = "exp", probZero = 0.3,
                      lower.tail = FALSE, log.p = TRUE), 1000)
  # lower tail close to 1
  expect_equal(pzinfl(40, distn = "exp", probZero = 0.3, log.p = TRUE),
               -0.7 * exp(-40))
  expect_equal(qzinfl(-0.7 * exp(-40), distn = "exp", probZero = 0.3,
                      log.p = TRUE), 40)
  # a tiny share of additional zeros
  expect_equal(dzinfl(0, distn = "pois", lambda = 1000, probZero = 1e-300,
                      log = TRUE), log(1e-300))
  # log and plain agree everywhere
  p <- c(0, 0.1, 0.3, 0.31, 0.6, 0.99, 1)
  for (lt in c(TRUE, FALSE)) for (z in c(0, 0.3, 1))
    expect_equal(
      qzinfl(log(p), distn = "gamma", shape = 2, probZero = z, lower.tail = lt,
             log.p = TRUE),
      qzinfl(p, distn = "gamma", shape = 2, probZero = z, lower.tail = lt))
  expect_warning(qzinfl(0.1, distn = "exp", probZero = 0.3, log.p = TRUE), "NaN")
})

test_that("parameters are not taken for the arguments of the wrapper", {
  # 'prob' is not 'probZero'
  expect_equal(dzinfl(0:2, distn = "binom", size = 5, prob = 0.2, probZero = 0.3),
               0.3 * (0:2 == 0) + 0.7 * dbinom(0:2, 5, 0.2))
  expect_equal(pzinfl(1, distn = "geom", prob = 0.2, probZero = 0.3),
               0.3 + 0.7 * pgeom(1, 0.2))
  expect_equal(qzinfl(0.9, distn = "nbinom", size = 2, prob = 0.2, probZero = 0),
               qnbinom(0.9, 2, 0.2))
  expect_true(all(rzinfl(50, distn = "binom", size = 5, prob = 1,
                         probZero = 0.5) %in% c(0, 5)))
})

test_that("steps of counts are found again, whatever is left by probZero", {
  set.seed(1)
  for (i in 1:60) {
    z <- runif(1); l <- runif(1, 0.3, 25); k <- 0:8
    k <- k[dzinfl(k, distn = "pois", lambda = l, probZero = z) > 1e-12]
    for (lt in c(TRUE, FALSE)) for (lg in c(TRUE, FALSE)) {
      p <- pzinfl(k, distn = "pois", lambda = l, probZero = z, lower.tail = lt,
                  log.p = lg)
      expect_equal(qzinfl(p, distn = "pois", lambda = l, probZero = z,
                          lower.tail = lt, log.p = lg), k)
    }
  }
})

test_that("the tolerance for steps does not affect continuous distributions", {
  p <- 1 - 2^-53
  expect_equal(qzinfl(p, distn = "exp", probZero = 0.5),
               qexp(2^-52, lower.tail = FALSE), tolerance = 1e-8)
  expect_equal(qzinfl(0.5 + 2^-53, distn = "unif", probZero = 0.5), 2^-52,
               tolerance = 1e-8)
  expect_equal(qzinfl(2^-60, distn = "exp", probZero = 0.5, lower.tail = FALSE),
               59 * log(2))
  expect_equal(qzinfl(0.5 + 0.5 * 0.7, distn = "unif", max = 10, probZero = 0.5), 7)
})

test_that("the additional zeros are found again, if there are hardly others", {
  set.seed(1)
  for (z in runif(200)) for (lg in c(TRUE, FALSE)) {
    p <- pzinfl(0, distn = "binom", size = 53, prob = 0.74, probZero = z, log.p = lg)
    expect_identical(qzinfl(p, distn = "binom", size = 53, prob = 0.74,
                            probZero = z, log.p = lg), 0)
  }
})

test_that("exponential with zeros, in closed form", {
  # S(x) = (1 - z) exp(-x); z = 0.3 is not exact in binary, 0.5 is
  for (z in c(0.01, 0.3, 0.5, 0.9, 1 - 1e-6))
    for (u in c(2^-53, 2^-52, 1e-14, 1e-12, 1e-9, 1e-4)) {
      if (u >= 1 - z) next
      p   <- 1 - u
      ref <- log(1 - z) - log(1 - p)          # 1 - p is exact
      q   <- function(...) qzinfl(..., distn = "exp", probZero = z)
      tol <- 1e-7
      expect_equal(q(p), ref, tolerance = tol)
      expect_equal(q(log1p(-(1 - p)), log.p = TRUE), ref, tolerance = tol)
      expect_equal(q(1 - p, lower.tail = FALSE), ref, tolerance = tol)
      expect_equal(pzinfl(ref, distn = "exp", probZero = z, log.p = TRUE),
                   log1p(-(1 - p)), tolerance = tol)
    }
  expect_equal(qzinfl(1 - 2^-53, distn = "exp", probZero = 0.3), 36.3801256257,
               tolerance = 1e-10)
  expect_identical(qzinfl(1, distn = "exp", probZero = 0.3), Inf)
})

test_that("the log probability of a mixture close to 1", {
  f <- function(x, z, ...) pzinfl(x, distn = "unif", probZero = z, ...)
  expect_equal(f(0.5, 1 - 2^-53, log.p = TRUE) / log1p(-2^-54), 1)
  expect_equal(f(0, 1 - 2^-53, log.p = TRUE) / log1p(-2^-53), 1)
  expect_equal(f(0.25, 0.9, log.p = TRUE), log(0.9 + 0.1 * 0.25))
  # and its quantile
  expect_equal(qzinfl(log1p(-2^-54), distn = "unif", probZero = 1 - 2^-53,
                      log.p = TRUE), 0.5)
})

test_that("steps of counts close to 1 survive the change of the tail", {
  for (z in c(0.1, 0.3, 0.77)) for (l in c(0.5, 4)) for (lg in c(TRUE, FALSE)) {
    k <- 0:30
    k <- k[(1 - z) * ppois(k, l, lower.tail = FALSE) > 1e-13]
    p <- pzinfl(k, distn = "pois", lambda = l, probZero = z, log.p = lg)
    expect_equal(qzinfl(p, distn = "pois", lambda = l, probZero = z, log.p = lg),
                 k)
  }
})

test_that("the upper end is not 0, as long as there is anything above", {
  q <- function(p, z, ...) qzinfl(p, distn = "binom", size = 1, prob = 0.25,
                                  probZero = z, ...)
  for (z in c(0, 0.3, 1 - 2^-53, 1)) {
    ref <- if (z < 1) 1 else 0
    expect_equal(q(1, z), ref)
    expect_equal(q(0, z, log.p = TRUE), ref)
    expect_equal(q(0, z, lower.tail = FALSE), ref)
    expect_equal(q(-Inf, z, lower.tail = FALSE, log.p = TRUE), ref)
  }
  # several at once, and an upper probability that underflows
  expect_equal(q(1, c(0.3, 1 - 2^-53, 1)), c(1, 1, 0))
  expect_equal(q(c(0, 1, 1), 1 - 2^-53), c(0, 1, 1))
  expect_equal(qzinfl(0, distn = "pois", lambda = 1e-320, probZero = 0.5,
                      lower.tail = FALSE), Inf)
  # just below the end it is 0: P(X <= 0) = 1 - 2^-55
  expect_equal(q(1 - 2^-53, 1 - 2^-53), 0)
  expect_equal(q(-2^-54, 1 - 2^-53, log.p = TRUE), 0)
  expect_equal(q(-2^-56, 1 - 2^-53, log.p = TRUE), 1)
  # a distribution that is 0 itself
  expect_equal(qzinfl(1, distn = "binom", size = 1, prob = 0, probZero = 0.3), 0)
})
