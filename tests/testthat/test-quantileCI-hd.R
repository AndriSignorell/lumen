# quantileCI(method = "hd") and medianCI(method = "hd"): Harrell-Davis
# estimator with bootstrap interval. Estimates from Wilcox's hd()
# (Rallfun-v25).

x <- mtcars$mpg

test_that("estimates match Wilcox's hd()", {
  set.seed(1)
  r <- quantileCI(x, method = "hd", probs = c(0.1, 0.5, 0.9), R = 99)
  expect_equal(unname(r[, "est"]),
               c(13.2136628094, 19.2838453182, 29.8051236056),
               tolerance = 1e-9)
  expect_identical(rownames(r), c("10%", "50%", "90%"))
  expect_identical(colnames(r), c("est", "lci", "uci"))
})

test_that("the cached-weight statistic equals the direct estimator", {
  # bootstrap replicates use precomputed weights; check them against the
  # direct computation on one resample
  n <- length(x)
  W <- vapply(c(0.25, 0.5), function(p) lumen:::.hdWeights(n, p), numeric(n))
  i <- c(3:20, 1:14)
  expect_equal(drop(crossprod(W, sort(x[i]))),
               lumen:::.hdQuantile(x[i], c(0.25, 0.5)))
  expect_equal(sum(lumen:::.hdWeights(17, 0.3)), 1)
})

test_that("interval is reproducible, ordered and contains the estimate", {
  set.seed(5)
  a <- quantileCI(x, method = "hd", probs = c(0.25, 0.75), R = 499)
  set.seed(5)
  b <- quantileCI(x, method = "hd", probs = c(0.25, 0.75), R = 499)
  expect_identical(a, b)
  expect_true(all(a[, "lci"] <= a[, "est"] & a[, "est"] <= a[, "uci"]))
})

test_that("percentile interval agrees with Wilcox's qcipb() up to MC error", {
  # qcipb(mtcars$mpg, q = .5, nboot = 20000) gives (16.933, 21.426)
  set.seed(2)
  r <- quantileCI(x, method = "hd", probs = 0.5, R = 20000)
  expect_equal(unname(r[1, c("lci", "uci")]), c(16.933, 21.426),
               tolerance = 0.01)
})

test_that("one-sided intervals", {
  set.seed(7)
  two <- quantileCI(x, method = "hd", probs = 0.5, conf.level = 0.9, R = 499)
  set.seed(7)
  l <- quantileCI(x, method = "hd", probs = 0.5, conf.level = 0.95,
                  sides = "left", R = 499)
  expect_equal(l[1, "lci"], two[1, "lci"])
  expect_identical(unname(l[1, "uci"]), Inf)
  set.seed(7)
  r <- quantileCI(x, method = "hd", probs = 0.5, conf.level = 0.95,
                  sides = "right", R = 499)
  expect_equal(r[1, "uci"], two[1, "uci"])
  expect_identical(unname(r[1, "lci"]), -Inf)
})

test_that("probs 0 and 1 give the extremes and no interval", {
  set.seed(3)
  r <- quantileCI(x, method = "hd", probs = c(0, 0.5, 1), R = 199,
                  type = "bca")
  expect_equal(unname(r[c(1, 3), "est"]), range(x))
  expect_true(all(is.na(r[c(1, 3), c("lci", "uci")])))
  expect_true(all(is.finite(r[2, ])))
})

test_that("bootstrap arguments are validated", {
  expect_error(quantileCI(x, method = "hd", type = "stud"), "type")
  expect_error(quantileCI(x, method = "hd", R = 0), "R")
})

test_that("medianCI(method = 'hd') is quantileCI at 0.5", {
  set.seed(11)
  m <- medianCI(x, method = "hd", R = 299)
  set.seed(11)
  q <- quantileCI(x, method = "hd", probs = 0.5, R = 299)
  expect_equal(unname(m), unname(q[1, ]))
  expect_named(m, c("median", "lci", "uci"))
  expect_true(all(is.na(medianCI(c(x, NA), method = "hd"))))
  set.seed(11)
  expect_equal(medianCI(c(x, NA), method = "hd", na.rm = TRUE, R = 299), m)
})
