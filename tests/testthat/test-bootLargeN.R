# BCa of boot.ci() needs at least as many replicates as observations. The
# default falls back to "perc", an explicit "bca" gets jackknife values.

test_that(".extractBootArgs switches the default only", {
  type <- function(dots = list(), ...) .extractBootArgs(dots, ...)$type
  expect_identical(type(n = 999), "bca")
  expect_identical(type(n = 1000), "perc")
  expect_identical(type(list(R = 1999), n = 1000), "bca")
  expect_identical(type(list(type = "bca"), n = 1000), "bca")
  expect_identical(type(list(type = "norm"), n = 1000), "norm")
  expect_identical(type(), "bca")
  # the minimum for BCa applies to BCa only
  expect_identical(type(list(R = 40), n = 100), "perc")
  expect_error(type(list(R = 40, type = "bca"), n = 100), "49")
  expect_error(type(list(R = 40), n = 30), "49")
  expect_error(type(list(R = -1), n = 100), "'R'")
})

test_that(".bootInfluence yields the acceleration of the regression", {
  set.seed(1)
  x <- rexp(60)
  b <- boot::boot(x, function(v, i) mean(v[i]), R = 1999)
  expect_null(.bootInfluence(b, "bca"))
  bb <- b; bb$R <- 59
  expect_null(.bootInfluence(bb, "perc"))
  L <- .bootInfluence(bb, "bca")
  a <- function(L) sum(L^3) / (6 * sum(L^2)^1.5)
  # for the mean the influence values are the deviations
  expect_equal(a(L), a(x - mean(x)))
  expect_equal(boot::boot.ci(b, type = "bca", L = L)$bca[4:5],
               boot::boot.ci(b, type = "bca")$bca[4:5], tolerance = 0.01)
})

test_that("all bootstrap intervals work for more observations than replicates", {
  set.seed(2)
  x <- rnorm(300, 5); y <- rnorm(300, 4)
  funs <- list(
    medianCI     = function(...) medianCI(x, method = "boot", ...),
    quantileCI   = function(...) quantileCI(x, probs = 0.4, method = "boot", ...)[1, ],
    hd           = function(...) quantileCI(x, probs = 0.4, method = "hd", ...)[1, ],
    weighted     = function(...) medianCI(x, weights = y^2, method = "boot", ...),
    meanCI       = function(...) meanCI(x, method = "boot", ...),
    trimmed      = function(...) meanCI(x, trim = 0.1, method = "boot", ...),
    varCI        = function(...) varCI(x, method = "boot", ...),
    meanDiff     = function(...) meanDiffCI(x, y, method = "boot", ...),
    meanDiffP    = function(...) meanDiffCI(x, y, method = "boot", paired = TRUE, ...),
    medianDiff   = function(...) medianDiffCI(x, y, method = "boot", ...),
    medianDiffP  = function(...) medianDiffCI(x, y, method = "boot", paired = TRUE, ...),
    meanRatio    = function(...) meanRatioCI(x, y, method = "boot", ...),
    bootCI       = function(...) bootCI(x, FUN = mean, ...),
    bootCI2      = function(...) bootCI(x, y, FUN = cor, ...))

  for (nm in names(funs)) {
    f <- funs[[nm]]
    set.seed(3); d <- f(R = 249)
    set.seed(3); b <- f(R = 249, type = "bca")
    set.seed(3); p <- f(R = 249, type = "perc")
    expect_true(all(is.finite(d)) && all(is.finite(b)), info = nm)
    expect_true(b[[2]] < b[[1]] && b[[1]] < b[[3]], info = nm)
    if (nm != "meanRatio")            # has its own influence values
      expect_equal(d, p, info = nm)
  }
})
