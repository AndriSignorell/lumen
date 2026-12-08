test_that("the weighted quantile is type 2 and ignores the scale", {
  set.seed(1)
  x <- round(rnorm(37), 1)
  p <- c(0, 0.1, 0.25, 0.5, 0.9, 1)
  expect_equal(unname(quantileCI(x, probs = p, weights = rep(1, 37))[, "est"]),
               unname(quantile(x, p, type = 2)))
  # integer weights replicate for the estimate
  w <- sample(1:4, 37, TRUE)
  expect_equal(unname(quantileCI(x, probs = p, weights = w)[, "est"]),
               unname(quantile(rep(x, w), p, type = 2)))
  expect_equal(quantileCI(x, probs = p, weights = w),
               quantileCI(x, probs = p, weights = w / 1e6))
})

test_that("equal weights give the equal-tailed order statistics", {
  x <- 1:100
  r <- quantileCI(x, probs = 0.5, weights = rep(3, 100))
  expect_equal(unname(r[1, 2:3]),
               c(qbinom(0.025, 100, 0.5), qbinom(0.975, 100, 0.5) + 1))
  expect_equal(attr(r, "nEff"), 100)
})

test_that("unequal weights widen, sides open, bounds bracket", {
  set.seed(2)
  x <- rlnorm(500)
  w <- rgamma(500, 0.5)
  a <- quantileCI(x, probs = 0.5, weights = w)
  b <- quantileCI(x, probs = 0.5, weights = rep(1, 500))
  expect_gt(diff(a[1, 2:3]), diff(b[1, 2:3]))
  expect_lt(attr(a, "nEff"), 400)
  expect_true(a[1, "lci"] <= a[1, "est"] && a[1, "est"] <= a[1, "uci"])
  l <- quantileCI(x, probs = 0.5, weights = w, sides = "left")
  expect_equal(l[1, "lci"],
               quantileCI(x, probs = 0.5, weights = w, conf.level = 0.9)[1, "lci"])
  expect_identical(unname(l[1, "uci"]), Inf)
})

test_that("observations of weight zero do not count", {
  set.seed(3)
  x <- rnorm(50); w <- runif(50)
  expect_equal(quantileCI(c(x, 99), weights = c(w, 0)),
               quantileCI(x, weights = w))
})

test_that("medianCI and quantileCI agree", {
  set.seed(4)
  x <- rnorm(50); w <- runif(50)
  expect_equal(unname(medianCI(x, weights = w)),
               unname(quantileCI(x, probs = 0.5, weights = w)[1, ]))
  expect_named(medianCI(x, weights = w), c("median", "lci", "uci"))
  set.seed(5); a <- medianCI(x, weights = w, method = "boot", type = "perc")
  expect_lt(a[["lci"]], a[["uci"]])
  expect_equal(a[["median"]], medianCI(x, weights = w)[["median"]])
})

test_that("missing values go with their weight", {
  set.seed(6)
  x <- rnorm(50); w <- runif(50)
  expect_equal(quantileCI(c(x, NA, 1), weights = c(w, 1, NA), na.rm = TRUE),
               quantileCI(x, weights = w))
  expect_true(all(is.na(medianCI(c(x, 1), weights = c(w, NA)))))
  expect_error(quantileCI(c(x, NA), weights = c(w, 1)), "missing")
})

test_that("method and weights must fit", {
  expect_error(quantileCI(1:9, method = "exact", weights = rep(1, 9)), "exact")
  expect_error(medianCI(1:9, method = "hd", weights = rep(1, 9)), "hd")
  expect_error(quantileCI(1:9, method = "woodruff"), "weights")
  expect_error(quantileCI(1:9, weights = 1:3), "length")
  expect_error(quantileCI(1:9, weights = -(1:9)), "non-negative")
  expect_error(quantileCI(1:9, weights = c(1, rep(0, 8))), "two observations")
})

test_that("coverage with informative weights", {
  skip_on_cran()
  set.seed(7)
  pop <- rlnorm(2e4, 8, 1.2)
  pi  <- plogis(-0.8 * scale(log(pop))[, 1])
  q   <- quantile(pop, c(0.5, 0.9))
  hit <- replicate(800, {
    i <- sample(2e4, 200, TRUE, pi)
    r <- quantileCI(pop[i], probs = c(0.5, 0.9), weights = 1 / pi[i])
    r[, "lci"] <= q & q <= r[, "uci"]
  })
  expect_true(all(rowMeans(hit) > 0.93))
})

test_that("positional calls without weights still work", {
  expect_equal(medianCI(c(1:20, NA), 0.95, "two.sided", "exact", TRUE),
               medianCI(1:20))
  expect_equal(quantileCI(c(1:20, NA), 0.95, "two.sided", "exact", 0.5, TRUE),
               quantileCI(1:20, probs = 0.5))
})

test_that("extremes and large integers", {
  expect_identical(.wtdQuantile(c(1, 9), c(1e13, 1), c(0, 1)), c(1, 9))
  expect_identical(.wtdQuantile(c(1, 9), c(1, 1e13), c(0, 1)), c(1, 9))
  big <- rep(.Machine$integer.max, 2)
  expect_identical(.wtdQuantile(big, c(1, 1), 0.5), as.double(big[1]))
})

test_that("weighted bootstrap: extremes and constants", {
  set.seed(1)
  r <- quantileCI(1:20, weights = 1:20, method = "boot", type = "perc")
  expect_identical(unname(is.na(r[, "lci"])), c(TRUE, FALSE, FALSE, FALSE, TRUE))
  expect_equal(medianCI(rep(3, 20), weights = 1:20, method = "boot"),
               c(median = 3, lci = 3, uci = 3))
})
