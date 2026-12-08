test_that("density: definition as a mixture", {
  for (r in c(0.01, 0.2, 0.7)) {
    s <- (1 - r) / r
    d <- vapply(0:6, function(x) integrate(function(p)
      dbinom(x, 6, p) * dbeta(p, 0.3 * s, 0.7 * s), 0, 1,
      rel.tol = 1e-9, subdivisions = 1000)$value, 1)
    expect_equal(dbetabinom(0:6, 6, 0.3, r), d, tolerance = 1e-5)
  }
  # alpha = beta = 1: uniform
  expect_equal(dbetabinom(0:9, 9, 0.5, 1 / 3), rep(0.1, 10))
})

test_that("the limit rho = 0 is reached smoothly", {
  expect_equal(dbetabinom(0:20, 20, 0.3), dbinom(0:20, 20, 0.3))
  for (r in c(1e-14, 1e-9, 9e-7, 1.1e-6, 1e-5))
    expect_equal(dbetabinom(c(150, 200, 260), 1000, 0.2, r),
                 dbinom(c(150, 200, 260), 1000, 0.2) ,
                 tolerance = 1e-6 + 2000 * r)
  # both formulas agree where they meet
  expect_equal(dbetabinom(230, 1000, 0.2, 0.9999999e-6),
               dbetabinom(230, 1000, 0.2, 1.0000001e-6), tolerance = 1e-8)
})

test_that("sum, mean and variance", {
  for (r in c(0, 1e-7, 0.05, 0.9)) for (p in c(0, 0.02, 0.5, 1)) {
    d <- dbetabinom(0:50, 50, p, r)
    expect_equal(sum(d), 1)
    m <- sum(0:50 * d)
    expect_equal(mbetabinom(50, p, r),
                 c(mean = m, variance = sum((0:50 - m)^2 * d)))
  }
  expect_equal(mbetabinom(1, 0.3, 0.5), mbinom(1, 0.3))
  expect_equal(mbetabinom(0, 0.3, 0.5), c(mean = 0, variance = 0))
})

test_that("p and q", {
  d <- dbetabinom(0:30, 30, 0.2, 0.1)
  expect_equal(pbetabinom(0:30, 30, 0.2, 0.1), cumsum(d))
  expect_equal(pbetabinom(0:30, 30, 0.2, 0.1, lower.tail = FALSE),
               1 - cumsum(d))
  expect_equal(pbetabinom(c(-1, 2.7, 99), 30, 0.2, 0.1), c(0, cumsum(d)[3], 1))
  expect_equal(pbetabinom(c(-1, 99), 30, 0.2, 0.1, FALSE), c(1, 0))
  # as the binomial distribution, for which base R is the reference
  pr <- c(0, 1e-9, 0.1, pbinom(5, 30, 0.2), 0.5, 0.999999, 1)
  for (lt in c(TRUE, FALSE)) {
    expect_equal(pbetabinom(-1:31, 30, 0.2, 0, lt), pbinom(-1:31, 30, 0.2, lt))
    expect_equal(qbetabinom(pr, 30, 0.2, 0, lt), qbinom(pr, 30, 0.2, lt))
    expect_equal(qbetabinom(log(pr), 30, 0.2, 0, lt, TRUE),
                 qbinom(pr, 30, 0.2, lt))
  }
  # inverse
  for (lt in c(TRUE, FALSE))
    expect_equal(qbetabinom(pbetabinom(0:30, 30, 0.2, 0.1, lt), 30, 0.2, 0.1, lt),
                 0:30)
  # upper tail with relative accuracy
  expect_equal(pbetabinom(29, 30, 0.01, 0.001, FALSE) /
                 dbetabinom(30, 30, 0.01, 0.001), 1)
  expect_equal(pbetabinom(3, 30, 0.2, 0.1, log.p = TRUE), log(sum(d[1:4])))
})

test_that("parameters are vectorized in any order", {
  n <- c(5, 10, 5, 0); p <- c(0.1, 0.5, 0.1, 0.3); r <- c(0.2, 0, 0.2, 0.1)
  one <- function(f, x) mapply(f, x, n, p, r)
  expect_equal(pbetabinom(c(1, 4, 2, 0), n, p, r), one(pbetabinom, c(1, 4, 2, 0)))
  expect_equal(qbetabinom(c(.5, .9, .99, .2), n, p, r),
               one(qbetabinom, c(.5, .9, .99, .2)))
  expect_identical(is.na(pbetabinom(c(1, NA, 1), 5, c(0.1, 0.1, NA), 0.1)),
                   c(FALSE, TRUE, TRUE))
  expect_identical(pbetabinom(numeric(), 5, 0.1), numeric())
  # large clusters
  expect_lt(system.time(qbetabinom(0.975, 3e5, 0.002, 1e-4))[["elapsed"]], 5)
})

test_that("invalid arguments", {
  expect_error(dbetabinom(1, 1.5, 0.1), "size")
  expect_error(dbetabinom(1, 5, 1.1), "prob")
  expect_error(dbetabinom(1, 5, 0.1, 1), "rho")
  expect_warning(expect_identical(dbetabinom(1.5, 5, 0.1, 0.1), 0), "non-integer")
  expect_warning(expect_identical(qbetabinom(2, 5, 0.1, 0.1), NaN), "NaN")
})

test_that("random numbers", {
  set.seed(1)
  for (r in c(0, 0.1, 0.6)) {
    z <- rbetabinom(5000, 8, 0.3, r)
    expect_gt(suppressWarnings(chisq.test(table(factor(z, 0:8)),
      p = dbetabinom(0:8, 8, 0.3, r), rescale.p = TRUE))$p.value, 1e-3)
  }
  # nearly all or nothing
  expect_true(all(rbetabinom(100, 10, 0.3, 1 - 1e-9) %in% c(0, 10)))
  expect_identical(rbetabinom(3, 5, c(0, 1, NA), 0.2), c(0L, 5L, NA))
})

test_that("the effort is linear in size, also for a tiny rho", {
  tm <- system.time({
    q <- qbetabinom(0.975, 3e5, 0.002, 1e-7)
    d <- dbetabinom(0:3e5, 3e5, 0.002, 1e-7)
  })[["elapsed"]]
  expect_lt(tm, 10)
  expect_equal(sum(d), 1)
  # close to the binomial quantile, with the variance a bit larger
  expect_equal(q, 600 + 1.96 * sqrt(mbetabinom(3e5, 0.002, 1e-7)[["variance"]]),
               tolerance = 2e-3)
})

test_that("probabilities below the smallest number", {
  # binomial
  expect_equal(pbetabinom(0, 2000, 0.5, 0, log.p = TRUE), 2000 * log(0.5))
  expect_equal(qbetabinom(-650, 2000, 0.5, 0, log.p = TRUE),
               qbinom(-650, 2000, 0.5, log.p = TRUE))
  # beta-binomial: from the logarithm of the density
  ld <- function(x) dbetabinom(x, 5000, 0.5, 1e-5, log = TRUE)
  lse <- function(l) max(l) + log(sum(exp(l - max(l))))
  for (k in c(0, 10, 500, 1000))
    expect_equal(pbetabinom(k, 5000, 0.5, 1e-5, log.p = TRUE), lse(ld(0:k)))
  for (k in c(4999, 4500, 4000))
    expect_equal(pbetabinom(k, 5000, 0.5, 1e-5, FALSE, TRUE), lse(ld((k + 1):5000)))
  k <- c(0, 10, 500, 1000, 2400, 2600, 4000, 4990)
  for (lt in c(TRUE, FALSE)) {
    l <- pbetabinom(k, 5000, 0.5, 1e-5, lt, log.p = TRUE)
    # the tail that is not 1
    i <- l < -1e-10
    expect_equal(qbetabinom(l[i], 5000, 0.5, 1e-5, lt, log.p = TRUE), k[i])
  }
  # close to 1 in a logarithm
  expect_equal(pbetabinom(4000, 5000, 0.5, 1e-5, log.p = TRUE),
               -pbetabinom(4000, 5000, 0.5, 1e-5, FALSE))
})

test_that("the density agrees with differences of lbeta()", {
  for (r in c(1e-4, 0.03, 0.5, 0.99)) for (p in c(0.001, 0.4, 0.97)) {
    s <- (1 - r) / r
    x <- c(0, 1, 20, 59, 60)
    expect_equal(dbetabinom(x, 60, p, r, log = TRUE),
                 lchoose(60, x) + lbeta(x + p * s, 60 - x + (1 - p) * s) -
                   lbeta(p * s, (1 - p) * s), tolerance = 1e-8)
  }
})

test_that("infinite values", {
  for (r in c(0, 0.1)) {
    expect_identical(dbetabinom(c(-Inf, Inf), 10, 0.5, r), c(0, 0))
    expect_identical(dbetabinom(c(-Inf, Inf), 10, 0.5, r, log = TRUE),
                     c(-Inf, -Inf))
    expect_identical(pbetabinom(c(-Inf, Inf), 10, 0.5, r), c(0, 1))
    expect_identical(pbetabinom(c(-Inf, Inf), 10, 0.5, r, FALSE), c(1, 0))
  }
  expect_identical(qbetabinom(c(-Inf, 0), 10, 0.5, 0.1, log.p = TRUE), c(0, 10))
})

test_that("a logarithm close to 0 tells the other tail", {
  # both ways to ask for the same quantile
  expect_identical(qbetabinom(-1e-100, 1000, 0.5, 0.001, log.p = TRUE), 916)
  expect_identical(qbetabinom(log(1e-100), 1000, 0.5, 0.001, FALSE, TRUE), 916)
  expect_identical(qbetabinom(1e-100, 1000, 0.5, 0.001, FALSE), 916)
  # symmetric: the mirror image
  expect_identical(qbetabinom(-1e-100, 1000, 0.5, 0.001, FALSE, TRUE),
                   qbetabinom(log(1e-100), 1000, 0.5, 0.001, TRUE, TRUE))
  # all of the steps, with either tail on the log scale
  k <- c(0:5, seq(50, 950, 50), 995:999)
  for (lt in c(TRUE, FALSE))
    expect_equal(qbetabinom(pbetabinom(k, 1000, 0.5, 0.001, lt, TRUE), 1000, 0.5,
                            0.001, lt, TRUE), k)
  # and plain, as far as 1 - p is not lost
  for (lt in c(TRUE, FALSE)) {
    p <- pbetabinom(k, 1000, 0.5, 0.001, lt)
    i <- p > 0 & p < 1 - 1e-13
    expect_equal(qbetabinom(p[i], 1000, 0.5, 0.001, lt), k[i])
  }
  # from base R, for comparison: the neighbour of 1 is off by one step at most
  expect_lte(abs(qbetabinom(1 - 2^-53, 1000, 0.5, 1e-12) -
                   qbinom(1 - 2^-53, 1000, 0.5)), 8)
})
