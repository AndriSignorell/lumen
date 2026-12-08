x  <- c(0.05, 0.5, 1, 3, 20)
Qs <- c(-2, -0.7, -1e-5, 0, 1e-9, 1e-6, 1e-3, 0.3, 0.5, 1, 3)

test_that("special cases", {
  for (f in c("d", "p")) {
    g <- function(Q, s = 0.8) get(paste0(f, "gengamma"))(x, 1, s, Q)
    b <- function(n, ...) get(paste0(f, n))(x, ...)
    expect_equal(g(0),   b("lnorm", 1, 0.8))
    expect_equal(g(1),   b("weibull", 1 / 0.8, exp(1)))
    expect_equal(g(0.8), b("gamma", 1 / 0.64, exp(-1) / 0.64))
    expect_equal(g(1, 1), b("exp", exp(-1)))
  }
  expect_equal(qgengamma(0.3, 1, 0.8, 1), qweibull(0.3, 1 / 0.8, exp(1)))
  # 1/X turns the sign of mu and Q
  expect_equal(pgengamma(x, 1, 0.8, -0.6),
               pgengamma(1 / x, -1, 0.8, 0.6, lower.tail = FALSE))
})

test_that("close to the log-normal there is no loss of digits", {
  # the deviation is of the order of Q
  for (Q in c(1e-9, 1e-7, 1e-6, 1e-5, 1e-4)) for (s in c(-1, 1)) {
    expect_equal(dgengamma(x, 1, 0.8, s * Q), dlnorm(x, 1, 0.8),
                 tolerance = 20 * Q + 1e-7)
    expect_equal(pgengamma(x, 1, 0.8, s * Q), plnorm(x, 1, 0.8),
                 tolerance = 20 * Q + 1e-7)
    expect_equal(qgengamma(c(0.01, 0.5, 0.99), 1, 0.8, s * Q),
                 qlnorm(c(0.01, 0.5, 0.99), 1, 0.8), tolerance = 20 * Q + 1e-7)
    expect_equal(mgengamma(1, 0.8, s * Q), mlnorm(1, 0.8),
                 tolerance = 20 * Q + 1e-7)
  }
})

test_that("density is the derivative of the distribution function", {
  for (Q in Qs) {
    h <- 1e-4 * x
    num <- (pgengamma(x + h, 0.5, 0.7, Q) - pgengamma(x - h, 0.5, 0.7, Q)) / (2 * h)
    expect_equal(dgengamma(x, 0.5, 0.7, Q), num, tolerance = 1e-5)
  }
})

test_that("p and q are inverse, in either tail and on the log scale", {
  pr <- c(1e-10, 1e-3, 0.3, 0.5, 0.99)
  for (Q in Qs) for (lt in c(TRUE, FALSE)) {
    q <- qgengamma(pr, 0.5, 0.7, Q, lower.tail = lt)
    expect_equal(pgengamma(q, 0.5, 0.7, Q, lt), pr, tolerance = 1e-5)
    expect_equal(qgengamma(log(pr), 0.5, 0.7, Q, lt, TRUE), q, tolerance = 1e-5)
  }
  # the gamma quantile itself underflows
  q <- qgengamma(c(1e-5, 0.1), 0, 1, 20)
  expect_true(all(q > 0))
  expect_equal(q, exp(((log(c(1e-5, 0.1)) + lgamma(1 + 1 / 400)) * 400 +
                         log(400)) / 20))
  expect_identical(qgengamma(0:1, 1, 1, 0.5), c(0, Inf))
  expect_identical(qgengamma(0:1, 1, 1, -0.5), c(0, Inf))
})

test_that("boundaries, recycling and missing values", {
  for (Q in c(-1, 0, 0.5, 2)) {
    expect_identical(dgengamma(c(-1, Inf), 1, 1, Q), c(0, 0))
    expect_identical(pgengamma(c(-1, 0, Inf), 1, 1, Q), c(0, 0, 1))
  }
  expect_equal(dgengamma(0, 1, 0.5, c(-1, 0, 1, 2, 3)),
               c(0, 0, 0, dgengamma(1e-12, 1, 0.5, 2), Inf), tolerance = 1e-5)
  expect_equal(dgengamma(0, 1, 1, 1), dexp(0, exp(-1)))
  expect_equal(pgengamma(2, 1, 1, c(-1, 0, 1)),
               vapply(c(-1, 0, 1), function(Q) pgengamma(2, 1, 1, Q), 1))
  expect_identical(is.na(dgengamma(c(1, NA, 1), 0, 1, c(1, 1, NA))),
                   c(FALSE, TRUE, TRUE))
  expect_true(is.na(qgengamma(NA)) && is.na(pgengamma(1, NA)))
  expect_identical(pgengamma(numeric()), numeric())
  expect_error(dgengamma(1, sigma = 0), "sigma")
})

test_that("moments and random numbers", {
  expect_equal(mgengamma(1, 0.8, 0.8), mgamma(1 / 0.64, exp(-1) / 0.64))
  for (Q in c(-0.3, 0.4, 2)) {
    E <- function(k) integrate(function(u)
      exp(k * u) * dgengamma(exp(u), 1, 0.5, Q) * exp(u), -30, 30,
      subdivisions = 2000, rel.tol = 1e-10)$value
    expect_equal(unname(mgengamma(1, 0.5, Q)), c(E(1), E(2) - E(1)^2),
                 tolerance = 1e-6)
  }
  # existence for Q < 0: k * sigma * |Q| < 1
  expect_identical(is.na(unname(mgengamma(0, 1, -0.7))), c(FALSE, TRUE))
  expect_identical(is.na(unname(mgengamma(0, 1, -1))), c(TRUE, TRUE))

  set.seed(1)
  for (Q in Qs)
    expect_gt(ks.test(rgengamma(2000, 1, 0.5, Q), pgengamma, 1, 0.5, Q)$p.value,
              1e-3)
  expect_length(rgengamma(3, 1:5, 1, c(0, 1)), 3)
  expect_length(rgengamma(0), 0)
})

test_that("an underflow on the way is not one of the result", {
  # k = 0.01: P = g^k / Gamma(k + 1) with log g = log(k) - 800
  ref <- 0.01 * (log(0.01) - 800) - lgamma(1.01)
  expect_equal(ref, -8.0403614, tolerance = 1e-7)
  expect_equal(pgengamma(1, 8, 0.1, 10, log.p = TRUE), ref)
  expect_equal(pgengamma(1, 8, 0.1, 10), exp(ref))
  expect_equal(pgengamma(1, 8, 0.1, 10, lower.tail = FALSE), 1 - exp(ref))
  # the mirror image
  expect_equal(pgengamma(1, -8, 0.1, -10, FALSE, TRUE), ref)
  expect_equal(pgengamma(1, -8, 0.1, -10), 1 - exp(ref))
  # and back
  expect_equal(qgengamma(ref, 8, 0.1, 10, log.p = TRUE), 1)
  expect_equal(qgengamma(ref, -8, 0.1, -10, FALSE, TRUE), 1)
  # every quantile of the tests above
  for (Q in c(-20, -5, 5, 20)) for (lt in c(TRUE, FALSE)) {
    p <- c(1e-8, 1e-3, 0.2)
    expect_equal(pgengamma(qgengamma(p, 0, 1, Q, lt), 0, 1, Q, lt), p)
  }
})
