pars <- list(c(1, 1, 1, 1), c(2, 3, 0.8, 1.5), c(0.5, 100, 2, 4), c(5, 0.1, 0.1, 0.3))

test_that("density integrates to the distribution function", {
  for (p in pars) {
    d <- function(x) dgb2(x, p[1], p[2], p[3], p[4])
    for (q in qgb2(c(0.2, 0.5, 0.9), p[1], p[2], p[3], p[4]))
      # on the log scale, where the density has no pole
      expect_equal(integrate(function(u) d(exp(u)) * exp(u), -60, log(q),
                             rel.tol = 1e-9, subdivisions = 1000)$value,
                   pgb2(q, p[1], p[2], p[3], p[4]), tolerance = 1e-6)
  }
})

test_that("special cases", {
  x <- c(0.1, 1, 2.5, 10)
  # Lomax, via the generalized Pareto
  expect_equal(dgb2(x, 1, 2, 1, 3), dgpd(x, 0, 2 / 3, 1 / 3))
  expect_equal(pgb2(x, 1, 2, 1, 3), pgpd(x, 0, 2 / 3, 1 / 3))
  # Burr XII
  expect_equal(pgb2(x, 2, 3, 1, 1.5), 1 - (1 + (x / 3)^2)^-1.5)
  # Dagum
  expect_equal(pgb2(x, 2, 3, 1.5, 1), (1 + (x / 3)^-2)^-1.5)
  # log-logistic
  expect_equal(pgb2(x, 2, 3), plogis(2 * log(x / 3)))
  # F distribution
  expect_equal(dgb2(x, 1, 7 / 4, 4 / 2, 7 / 2), df(x, 4, 7))
  expect_equal(qgb2(c(0.1, 0.9), 1, 7 / 4, 4 / 2, 7 / 2), qf(c(0.1, 0.9), 4, 7))
})

test_that("p and q are inverse, in either tail and on the log scale", {
  pr <- c(1e-12, 1e-4, 0.3, 0.5, 0.99)
  for (p in pars) for (lt in c(TRUE, FALSE)) {
    q <- qgb2(pr, p[1], p[2], p[3], p[4], lower.tail = lt)
    expect_equal(pgb2(q, p[1], p[2], p[3], p[4], lower.tail = lt), pr)
    expect_equal(qgb2(log(pr), p[1], p[2], p[3], p[4], lt, log.p = TRUE), q)
    expect_equal(pgb2(q, p[1], p[2], p[3], p[4], lt, log.p = TRUE), log(pr))
  }
  expect_equal(pgb2(1e10, 2, lower.tail = FALSE), 1e-20, tolerance = 1e-8)
  expect_identical(qgb2(0:1, 2, 3, 0.5, 0.7), c(0, Inf))
})

test_that("boundaries, recycling and missing values", {
  expect_identical(dgb2(c(-1, Inf), 2), c(0, 0))
  expect_identical(pgb2(c(-1, 0, Inf), 2), c(0, 0, 1))
  expect_equal(dgb2(0, 2, 3, c(0.25, 0.5, 1)), c(Inf, 2 / 3 / beta(0.5, 1), 0))
  expect_equal(dgb2(1:2, 1:2), c(dgb2(1, 1), dgb2(2, 2)))
  expect_identical(dgb2(numeric()), numeric())
  expect_identical(is.na(dgb2(c(1, NA, 1), c(1, 1, NA))), c(FALSE, TRUE, TRUE))
  expect_true(is.na(pgb2(NA)) && is.na(qgb2(NA)))
  expect_equal(dgb2(2, 2, log = TRUE), log(dgb2(2, 2)))
  for (a in c("shape1", "scale", "shape2", "shape3"))
    expect_error(do.call(dgb2, c(list(1), setNames(list(0), a))), a)
})

test_that("moments and random numbers", {
  p <- c(2, 3, 0.8, 4)
  m <- mgb2(2, 3, 0.8, 4)
  E <- function(k) integrate(function(x) x^k * dgb2(x, 2, 3, 0.8, 4), 0, Inf,
                             rel.tol = 1e-9)$value
  expect_equal(unname(m), c(E(1), E(2) - E(1)^2), tolerance = 1e-6)
  # F distribution
  expect_equal(mgb2(1, 9 / 4, 2, 9 / 2), mf(4, 9))
  # existence: order < a * q
  expect_identical(is.na(unname(mgb2(2, 1, 1, 0.5))), c(TRUE, TRUE))
  expect_identical(is.na(unname(mgb2(2, 1, 1, 0.8))), c(FALSE, TRUE))

  set.seed(1)
  for (p in pars)
    expect_gt(ks.test(rgb2(2000, p[1], p[2], p[3], p[4]), pgb2, p[1], p[2],
                      p[3], p[4])$p.value, 1e-3)
  expect_length(rgb2(3, 1:5), 3)
  expect_length(rgb2(c(7, 8)), 2)
  expect_length(rgb2(0), 0)
})

test_that("an underflow on the way is not one of the result", {
  # Burr XII, in closed form
  expect_equal(pgb2(exp(8), 100, 1, 1, 0.01, lower.tail = FALSE), exp(-8))
  expect_equal(pgb2(exp(8), 100, 1, 1, 0.01), 1 - exp(-8))
  expect_equal(pgb2(exp(8), 100, 1, 1, 0.01, FALSE, TRUE), -8)
  # Dagum, the mirror image
  expect_equal(pgb2(exp(-8), 100, 1, 0.01, 1), exp(-8))
  expect_equal(pgb2(exp(-8), 100, 1, 0.01, 1, log.p = TRUE), -8)
  # and back
  expect_equal(qgb2(exp(-8), 100, 1, 1, 0.01, lower.tail = FALSE), exp(8))
  expect_equal(qgb2(exp(-8), 100, 1, 0.01, 1), exp(-8))
  expect_equal(qgb2(-8, 100, 1, 0.01, 1, log.p = TRUE), exp(-8))
  # no jump where the formulas meet
  for (s in c(-1, 1)) {
    z <- s * c(689.9999, 690.0001)
    for (lt in c(TRUE, FALSE)) {
      l <- pgb2(exp(z / 100), 100, 1, 0.02, 0.03, lt, TRUE)
      expect_equal(l[1], l[2], tolerance = 1e-5)
      expect_equal(qgb2(l, 100, 1, 0.02, 0.03, lt, TRUE), exp(z / 100))
    }
  }
})

test_that("the scale is applied before the overflow", {
  # log-logistic: P(X > x) = 1 / (1 + x/b)
  expect_equal(log(qgb2(-800, scale = 1e-200, lower.tail = FALSE, log.p = TRUE)),
               800 + log(1e-200))
  expect_equal(qgb2(-800, scale = 1e-200, lower.tail = FALSE, log.p = TRUE),
               2.726375e147, tolerance = 1e-6)
  expect_equal(log(qgb2(-800, scale = 1e200, log.p = TRUE)), -800 + log(1e200))
  # the same random numbers on another scale: all that overflow without it
  set.seed(1); u <- rgb2(200, 0.001, 1e-250, 1, 1)
  set.seed(1); v <- rgb2(200, 0.01, 1, 1, 1)
  i <- is.finite(u) & u > 0
  expect_equal(log(u[i]), 10 * log(v[i]) + log(1e-250))
  expect_true(any(10 * log(v[i]) > log(.Machine$double.xmax)))
})
