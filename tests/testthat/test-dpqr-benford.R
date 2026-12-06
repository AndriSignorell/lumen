library(testthat)
library(lumen)

# --- dbenford ---

test_that("dbenford: first digit probabilities sum to 1", {
  expect_equal(sum(dbenford(1:9)), 1, tolerance = 1e-10)
})

test_that("dbenford: P(D=1) = log10(2) ~ 0.301", {
  expect_equal(dbenford(1), log10(2), tolerance = 1e-10)
})

test_that("dbenford: P(D=9) = log10(10/9)", {
  expect_equal(dbenford(9), log10(10/9), tolerance = 1e-10)
})

test_that("dbenford: out-of-range gives 0", {
  expect_equal(dbenford(0), 0)
  expect_equal(dbenford(10), 0)
})

test_that("dbenford: NA input gives NA", {
  expect_true(is.na(dbenford(NA)))
})

test_that("dbenford: non-integer gives 0", {
  expect_equal(dbenford(1.5), 0)
})

test_that("dbenford log=TRUE returns log of density", {
  expect_equal(dbenford(1, log = TRUE), log(log10(2)), tolerance = 1e-10)
})

test_that("dbenford nDigits=2: probabilities sum to 1", {
  expect_equal(sum(dbenford(10:99, nDigits = 2)), 1, tolerance = 1e-10)
})

test_that("dbenford nDigits=2: out-of-range gives 0", {
  expect_equal(dbenford(9,  nDigits = 2), 0)
  expect_equal(dbenford(100, nDigits = 2), 0)
})

# --- pbenford ---

test_that("pbenford: CDF at 1 equals dbenford(1)", {
  expect_equal(pbenford(1), dbenford(1), tolerance = 1e-10)
})

test_that("pbenford: CDF at 9 equals 1", {
  expect_equal(pbenford(9), 1, tolerance = 1e-10)
})

test_that("pbenford: CDF at 0 equals 0", {
  expect_equal(pbenford(0), 0)
})

test_that("pbenford: non-decreasing", {
  p <- pbenford(1:9)
  expect_true(all(diff(p) >= 0))
})

test_that("pbenford: log.p=TRUE returns log of CDF", {
  expect_equal(pbenford(5, log.p = TRUE), log(pbenford(5)), tolerance = 1e-10)
})

# --- qbenford ---

test_that("qbenford: p=0 returns 1 (lowerlimit)", {
  expect_equal(qbenford(0), 1L)
})

test_that("qbenford: p=1 returns 9 (upperlimit)", {
  expect_equal(qbenford(1), 9L)
})

test_that("qbenford: pbenford(qbenford(p)) == p for exact CDF values", {
  # Benford is discrete: roundtrip exact only at actual CDF values = log10(1+d)
  p_exact <- log10(1 + 1:9)  # = pbenford(1:9) = c(0.301, 0.477, ..., 1)
  expect_equal(pbenford(qbenford(p_exact)), p_exact, tolerance = 1e-10)
})

test_that("qbenford: p outside [0,1] gives NA with a warning", {
  expect_warning(res <- qbenford(c(-0.1, 1.1)), "NaN")
  expect_true(all(is.na(res)))
})

test_that("qbenford: lower.tail and log.p", {
  p <- c(0.4, 0.6)
  expect_equal(qbenford(log(p), log.p = TRUE), qbenford(p))
  expect_equal(qbenford(p, lower.tail = FALSE), qbenford(1 - p))
})


test_that("dbenford: invalid nDigits throws error", {
  expect_error(dbenford(1, nDigits = 0))
  expect_error(dbenford(1, nDigits = 3))
})

test_that("mbenford and dbenford agree on the moments", {
  d  <- 1:9
  p  <- dbenford(d)
  mu <- sum(d * p)
  expect_equal(unname(mbenford()["mean"]),     mu, tolerance = 1e-10)
  expect_equal(unname(mbenford()["variance"]), sum(d^2 * p) - mu^2,
               tolerance = 1e-10)
})

test_that("mbenford and dbenford agree for two leading digits", {
  d  <- 10:99
  p  <- dbenford(d, nDigits = 2)
  mu <- sum(d * p)
  expect_equal(unname(mbenford(nDigits = 2)["mean"]), mu, tolerance = 1e-10)
})

test_that("dbenford: NaN propagates", {
  expect_true(is.nan(dbenford(NaN)))
})

test_that("pbenford nDigits=2 works at bounds", {
  expect_equal(pbenford(9, nDigits = 2), 0)
  expect_equal(pbenford(99, nDigits = 2), 1)
})

test_that("qbenford preserves NA and NaN", {
  expect_true(is.na(qbenford(NA)))
  expect_true(is.na(qbenford(NaN)))
})

test_that("rbenford returns values in support", {
  set.seed(1)
  x <- rbenford(1000)
  expect_true(all(x %in% 1:9))
})

test_that("rbenford nDigits=2 returns values in support", {
  set.seed(1)
  x <- rbenford(1000, nDigits = 2)
  expect_true(all(x %in% 10:99))
})

test_that("rbenford invalid n throws error", {
  expect_error(rbenford(-1))
})

test_that("pbenford: NaN propagates", {
  expect_true(is.nan(pbenford(NaN)))
})

