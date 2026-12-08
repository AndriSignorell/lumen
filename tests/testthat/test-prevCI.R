test_that("prevCI reproduces Lang-Reiczigel as in asht::prevSeSp", {
  expect_equal(prevCI(180, 1000, 0.85, 0.92, 200, 300),
               c(est = 0.1298701, lci = 0.0798876, uci = 0.1758086),
               tolerance = 1e-6)
})

test_that("a perfect test leaves the binomial interval", {
  for (m in c("wilson", "clopper-pearson", "blaker"))
    expect_equal(prevCI(30, 200, 1, 1, method = m),
                 binomCI(30, 200, method = m), tolerance = 1e-7)
  for (s in c("left", "right"))
    expect_equal(prevCI(30, 200, 1, 1, method = "wilson", sides = s),
                 binomCI(30, 200, method = "wilson", sides = s))
})

test_that("Rogan-Gladen is truncated to [0, 1]", {
  expect_identical(prevCI(10, 1000, 0.9, 0.95)[["est"]], 0)
  expect_identical(prevCI(990, 1000, 0.9, 0.95)[["est"]], 1)
  expect_gte(prevCI(10, 1000, 0.9, 0.95)[["lci"]], 0)
})

test_that("uncertainty of sens and spec widens the interval", {
  w <- function(...) diff(prevCI(180, 1000, 0.85, 0.92, ...)[c("lci", "uci")])
  expect_gt(w(nSens = 200, nSpec = 300), w())
  expect_equal(w(nSens = 1e9, nSpec = 1e9), w(), tolerance = 1e-5)
})

test_that("one-sided bounds are ends of the two-sided interval at 2g - 1", {
  expect_equal(prevCI(180, 1000, .85, .92, 200, 300, sides = "left"),
               c(prevCI(180, 1000, .85, .92, 200, 300,
                        conf.level = 0.9)[1:2], uci = 1))
})

test_that("arguments are recycled", {
  r <- prevCI(180, 1000, 0.85, c(0.88, 0.92))
  expect_s3_class(r, "data.frame")
  expect_equal(unlist(r[2, 1:3]), prevCI(180, 1000, 0.85, 0.92))
})

test_that("missing values give NA, invalid arguments errors", {
  na <- c(est = NA_real_, lci = NA_real_, uci = NA_real_)
  expect_identical(prevCI(NA, 1000, 0.85, 0.92), na)
  expect_identical(prevCI(180, 1000, NA_real_, 0.92), na)
  expect_error(prevCI(NA, 1000, 0.85, 1.2), "spec")
  expect_error(prevCI(1001, 1000, 0.85, 0.92), "'x'")
  expect_error(prevCI(1.5, 1000, 0.85, 0.92), "'x'")
  expect_error(prevCI("a", 1000, 0.85, 0.92), "'x'")
  expect_error(prevCI(1, 10, 0.4, 0.5), "exceed 1")
  expect_error(prevCI(1, 10, 0.9, 0.9, nSens = 0), "nSens")
  expect_error(prevCI(1, 10, 0.9, 0.9, nSens = 50, method = "wilson"),
               "infinite")
  expect_error(prevCI(1, Inf, 0.9, 0.9), "'n'")
})

test_that("uninformative validation gives NA bounds with a warning", {
  expect_warning(r <- prevCI(9, 10, 1, 0.1, nSens = 2))
  expect_false(is.na(r[["est"]]))
  expect_true(is.na(r[["lci"]]))
})
