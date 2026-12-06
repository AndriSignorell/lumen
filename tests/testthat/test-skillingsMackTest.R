# skillingsMackTest() ---------------------------------------------------------

# Skillings and Mack (1981), Table 1: T = 15.493, df = 3
assembly <- matrix(c(
  3.2, 4.1, 3.8, 4.2,
  3.1, 3.9, 3.4, 4.0,
  4.3, 3.5, 4.6, 4.8,
  3.5, 3.6, 3.9, 4.0,
  3.6, 4.2, 3.7, 3.9,
  4.5, 4.7, 3.7,  NA,
   NA, 4.2, 3.4,  NA,
  4.3, 4.6, 4.4, 4.9,
  3.5,  NA, 3.7, 3.9),
  ncol = 4, byrow = TRUE, dimnames = list(NULL, LETTERS[1:4]))

test_that("Skillings and Mack (1981), Table 1", {
  r <- skillingsMackTest(assembly)
  expect_s3_class(r, "htest")
  expect_equal(unname(r$statistic), 15.493, tolerance = 1e-4)
  expect_equal(unname(r$parameter), 3)
  expect_equal(r$p.value, pchisq(r$statistic[[1]], 3, lower.tail = FALSE))
})

test_that("interfaces agree, missing cells as NA or as absent rows", {
  d <- data.frame(y = as.vector(t(assembly)),
                  m = rep(LETTERS[1:4], times = 9),
                  b = rep(1:9, each = 4))
  dd <- na.omit(d)
  s0 <- skillingsMackTest(assembly)$statistic
  expect_equal(skillingsMackTest(y ~ m | b, data = d)$statistic, s0)
  expect_equal(skillingsMackTest(y ~ m | b, data = dd)$statistic, s0)
  expect_equal(skillingsMackTest(dd$y, dd$m, dd$b)$statistic, s0)
  expect_identical(skillingsMackTest(y ~ m | b, data = d)$data.name, "y ~ m | b")
})

test_that("formula: subset is evaluated in data", {
  d <- data.frame(y = as.vector(t(assembly)),
                  m = rep(LETTERS[1:4], times = 9),
                  b = rep(1:9, each = 4))
  expect_equal(skillingsMackTest(y ~ m | b, data = d, subset = b != 3)$statistic,
               skillingsMackTest(assembly[-3, ])$statistic)
})

test_that("complete data: equals friedman.test, also with ties", {
  set.seed(1)
  Y <- matrix(sample(1:4, 60, replace = TRUE), 12)
  expect_equal(unname(skillingsMackTest(Y)$statistic),
               unname(friedman.test(Y)$statistic))
  Y <- matrix(rnorm(60), 12)
  expect_equal(unname(skillingsMackTest(Y)$statistic),
               unname(friedman.test(Y)$statistic))
})

test_that("balanced incomplete block design: equals Durbin's test", {
  # t = 7 treatments, b = 7 blocks of size k = 3, r = 3 replicates
  bib <- rbind(c(1, 2, 4), c(2, 3, 5), c(3, 4, 6), c(4, 5, 7),
               c(5, 6, 1), c(6, 7, 2), c(7, 1, 3))
  set.seed(2)
  Y <- matrix(NA_real_, 7, 7)
  for (i in 1:7) Y[i, bib[i, ]] <- rnorm(3)

  R <- t(apply(Y, 1L, rank, na.last = "keep"))
  Rj <- colSums(R, na.rm = TRUE)
  durbin <- 12 * 6 / (3 * 7 * 2 * 4) * sum((Rj - 3 * 4 / 2)^2)

  r <- skillingsMackTest(Y)
  expect_equal(unname(r$statistic), durbin)
  expect_equal(unname(r$parameter), 6)
})

test_that("permutation p-value", {
  set.seed(3)
  r <- skillingsMackTest(assembly, method = "permutation", nPerm = 2e4)
  expect_match(r$method, "permutation")
  expect_equal(r$statistic, skillingsMackTest(assembly)$statistic)
  expect_true(r$p.value > 0 && r$p.value < 0.002)

  # all within-block orders equally likely: no effect, large p
  set.seed(4)
  Y <- matrix(rnorm(24), 6)
  r <- skillingsMackTest(Y, method = "permutation", nPerm = 2000)
  expect_true(r$p.value >= 0 && r$p.value <= 1)

  expect_error(skillingsMackTest(assembly, method = "permutation", nPerm = 0),
               "nPerm")
})

test_that("permutation p-value is calibrated under the null", {
  skip_on_cran()
  set.seed(5)
  p <- replicate(400, {
    Z <- matrix(rnorm(24), 6)
    Z[sample(24, 5)] <- NA
    skillingsMackTest(Z, method = "permutation", nPerm = 500)$p.value
  })
  expect_true(abs(mean(p < 0.1) - 0.1) < 0.045)
})

test_that("degenerate designs", {
  # one-observation blocks are dropped
  Y <- rbind(assembly, c(1, NA, NA, NA))
  expect_equal(skillingsMackTest(Y)$statistic, skillingsMackTest(assembly)$statistic)

  # an empty group is dropped with a warning
  Y <- assembly
  Y[, "D"] <- NA
  expect_warning(r <- skillingsMackTest(Y), "'D'")
  expect_equal(unname(r$parameter), 2)

  # no variation within blocks
  expect_warning(r <- skillingsMackTest(matrix(1, 4, 3)), "tied")
  expect_true(is.na(r$p.value))

  expect_error(skillingsMackTest(c(1, 2, 3), c("a", "a", "b"), c(1, 1, 1)),
               "at most one observation")
  expect_error(skillingsMackTest(1:3, c("a", "b", NA), c(1, 1, 1)), "NA's")
  expect_error(skillingsMackTest(1:3, c("a", "b"), c(1, 1, 1)), "same length")
  expect_error(skillingsMackTest(matrix(c(1, NA, NA, 2), 2)), "no block")
  expect_error(skillingsMackTest(factor(c("b", "a", "c", "a")), c(1, 2, 1, 2),
                                 c(1, 1, 2, 2)), "numeric")
})

test_that("groups connected only through a tied block: df drops", {
  # groups 1, 2 and 3, 4 form two components; block 7 links 2 and 3, but
  # its observations are tied and carry no rank information
  set.seed(6)
  Y <- matrix(NA_real_, 7, 4)
  Y[1:3, 1:2] <- rnorm(6)
  Y[4:6, 3:4] <- rnorm(6)
  Y[7, 2:3] <- 5
  r <- skillingsMackTest(Y)
  expect_equal(unname(r$parameter), 2)

  # untied, the same block connects the design: df = 3
  Y[7, 2:3] <- c(4, 5)
  expect_equal(unname(skillingsMackTest(Y)$parameter), 3)
})
