set.seed(1)
x <- rgamma(60, 2, scale = 3)
y <- rgamma(80, 2, scale = 2)

test_that("Fieller bounds are the roots of the t test", {
  # at either bound, x - theta * y is just significant. For independent
  # samples the df is fixed at the estimate
  r  <- meanRatioCI(x, y)
  vx <- var(x) / 60; vy <- var(y) / 80; e <- mean(x) / mean(y)
  df <- (vx + e^2 * vy)^2 / (vx^2 / 59 + e^4 * vy^2 / 79)
  tt <- function(th) (mean(x) - th * mean(y)) / sqrt(vx + th^2 * vy)
  expect_equal(r[["est"]], e)
  expect_equal(tt(r[["lci"]]),  qt(0.975, df))
  expect_equal(tt(r[["uci"]]), -qt(0.975, df))
})

test_that("paired Fieller inverts the paired t test exactly", {
  z <- x + rnorm(60, 4)
  r <- meanRatioCI(x, z, paired = TRUE)
  for (b in c("lci", "uci"))
    expect_equal(t.test(x - r[[b]] * z)$p.value, 0.05, tolerance = 1e-8)
  # positive correlation pays off
  expect_lt(diff(r[2:3]), diff(meanRatioCI(x, z)[2:3]))
})

test_that("wald-log follows the delta method and inverts", {
  s <- sqrt(var(x) / 60 / mean(x)^2 + var(y) / 80 / mean(y)^2)
  r <- meanRatioCI(x, y, method = "wald-log")
  expect_equal(unname(r[2:3]),
               mean(x) / mean(y) * exp(c(-1, 1) * qnorm(0.975) * s))
  expect_equal(unname(1 / r[c(1, 3, 2)]),
               unname(meanRatioCI(y, x, method = "wald-log")))
})

test_that("bootstrap agrees roughly and is reproducible", {
  set.seed(3); a <- meanRatioCI(x, y, method = "boot", R = 999)
  set.seed(3); b <- meanRatioCI(x, y, method = "boot", R = 999)
  expect_identical(a, b)
  expect_equal(a, meanRatioCI(x, y), tolerance = 0.1)
  set.seed(3)
  p <- meanRatioCI(x, x + 1, method = "boot", paired = TRUE, type = "perc")
  expect_equal(p, meanRatioCI(x, x + 1, paired = TRUE), tolerance = 0.05)
})

test_that("bca works with fewer replicates than observations", {
  set.seed(4)
  a <- rgamma(600, 1); b <- rgamma(700, 1)
  expect_equal(meanRatioCI(a, b, method = "boot", R = 499), meanRatioCI(a, b),
               tolerance = 0.05)
  expect_equal(meanRatioCI(a, a + 1, method = "boot", R = 499, paired = TRUE),
               meanRatioCI(a, a + 1, paired = TRUE), tolerance = 0.05)
  # and the influence values agree with those of boot, where both exist
  x <- a[1:40]; y <- b[1:60]
  set.seed(5); r <- meanRatioCI(x, y, method = "boot", R = 1999)
  set.seed(5)
  g  <- rep(1:2, c(40, 60))
  bt <- boot::boot(c(x, y), function(v, i) mean(v[i][g[i] == 1]) /
                     mean(v[i][g[i] == 2]), R = 1999, strata = g)
  expect_equal(unname(r[2:3]),
               boot::boot.ci(bt, type = "bca")$bca[4:5], tolerance = 0.02)
})

test_that("sides", {
  l <- meanRatioCI(x, y, sides = "left")
  expect_equal(l[["lci"]], meanRatioCI(x, y, conf.level = 0.9)[["lci"]])
  expect_identical(l[["uci"]], Inf)
  expect_identical(meanRatioCI(x, y, sides = "right")[["lci"]], 0)
  expect_identical(meanRatioCI(c(x, -1), y, sides = "right")[["lci"]], -Inf)
})

test_that("missing values", {
  na <- c(est = NA_real_, lci = NA_real_, uci = NA_real_)
  expect_identical(meanRatioCI(c(x, NA), y), na)
  expect_equal(meanRatioCI(c(x, NA), y, na.rm = TRUE), meanRatioCI(x, y))
  # pairs go together
  expect_equal(meanRatioCI(c(NA, x), c(1, x + 1), paired = TRUE, na.rm = TRUE),
               meanRatioCI(x, x + 1, paired = TRUE))
  expect_identical(meanRatioCI(c(NA, NA), y, na.rm = TRUE), na)
  expect_error(meanRatioCI(c(x, NA), y, conf.level = 2), "conf.level")
})

test_that("undefined intervals are NA with a warning", {
  set.seed(2)
  expect_warning(r <- meanRatioCI(x, rnorm(20)), "significantly")
  expect_false(is.na(r[["est"]])); expect_true(is.na(r[["lci"]]))
  expect_warning(meanRatioCI(x, 3), "two observations")
  expect_warning(meanRatioCI(c(1, 1), c(2, 2)), "constant")
  expect_warning(meanRatioCI(x, c(-1, 1)), "is 0")
  expect_warning(meanRatioCI(-x, y, method = "wald-log"), "positive")
})

test_that("invalid arguments", {
  expect_error(meanRatioCI("a", y), "numeric")
  expect_error(meanRatioCI(x, y, paired = TRUE), "length")
  expect_error(meanRatioCI(c(x, Inf), y), "finite")
  expect_error(meanRatioCI(x, y, method = "boot", type = "stud"), "type")
})

test_that("a numerator of zeros", {
  z <- c(est = 0, lci = 0, uci = 0)
  expect_equal(meanRatioCI(c(0, 0, 0), 9:11), z)
  expect_equal(meanRatioCI(c(0, 0, 0), 9:11, paired = TRUE), z)
  expect_equal(meanRatioCI(c(0, 0, 0), 9:11, method = "boot"), z)
  # the denominator is compatible with 0 as well: no interval
  expect_warning(r <- meanRatioCI(c(0, 0, 0), c(-9, 1, 10)), "significantly")
  expect_identical(r, c(est = 0, lci = NA, uci = NA))
})

test_that("bootstrap samples with a denominator of 0", {
  set.seed(1)
  for (x in list(c(0, 0, 0), c(1, 0, 0), 1:3)) {
    expect_warning(r <- meanRatioCI(x, c(0, 0, 1), method = "boot"),
                   "bootstrap samples")
    expect_equal(r, c(est = mean(x) * 3, lci = NA, uci = NA))
    expect_warning(meanRatioCI(x, c(0, 0, 1), method = "boot", paired = TRUE),
                   "bootstrap samples")
  }
})
