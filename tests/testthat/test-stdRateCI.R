x   <- c(12, 85, 240, 190)
n   <- c(90000, 18000, 12000, 6000)
std <- c(6.6e6, 1.0e6, 7.5e5, 4.8e5)

test_that("stdRateCI is the weighted rate", {
  expect_equal(stdRateCI(x, n, std)[["est"]], sum(x / n * std) / sum(std))
  # only the proportions of std matter for a rate
  expect_equal(stdRateCI(x, n, std), stdRateCI(x, n, std / 7))
  expect_equal(stdRateCI(x, n, std, output = "count"),
               stdRateCI(x, n, std) * sum(std))
})

test_that("gamma intervals reproduce asht::wspoissonTest", {
  # asht, wmtype = "max" resp. "tcz"
  expect_equal(unname(stdRateCI(x, n, std)[-1]),
               c(0.003712521577, 0.004421075987), tolerance = 1e-9)
  expect_equal(unname(stdRateCI(x, n, std, method = "tiwari")[-1]),
               c(0.003712521577, 0.004419576932), tolerance = 1e-9)
})

test_that("one stratum gives the exact Poisson interval", {
  for (s in c("two.sided", "left", "right"))
    for (m in c("fay-feuer", "tiwari"))
      expect_equal(stdRateCI(7, 100, 5, sides = s, method = m),
                   poissonCI(7, 100, sides = s), tolerance = 1e-9)
  expect_equal(stdRateCI(0, 100, 5), poissonCI(0, 100), tolerance = 1e-9)
})

test_that("wald follows the definition", {
  w <- std / n / sum(std)
  expect_equal(unname(stdRateCI(x, n, std, method = "wald")[-1]),
               sum(w * x) + c(-1, 1) * qnorm(0.975) * sqrt(sum(w^2 * x)))
})

test_that("a stratum without standard population is irrelevant", {
  for (m in c("fay-feuer", "tiwari", "wald"))
    expect_equal(stdRateCI(c(x, 5), c(n, 10), c(std, 0), method = m),
                 stdRateCI(x, n, std, method = m))
})

test_that("fpc narrows the interval and vanishes for a census", {
  a <- stdRateCI(x, n, std, output = "count")
  b <- stdRateCI(x, n, std, output = "count", fpc = TRUE)
  expect_equal(a[["est"]], b[["est"]])
  expect_gt(b[["lci"]], a[["lci"]])
  expect_lt(b[["uci"]], a[["uci"]])
  expect_equal(unname(stdRateCI(x, n, n, output = "count", fpc = TRUE)),
               rep(sum(x), 3))
  # events observed have happened
  expect_gte(stdRateCI(5, 90, 100, fpc = TRUE, output = "count")[["lci"]], 5)
  expect_error(stdRateCI(x, n, n / 2, fpc = TRUE), "fpc")
})

test_that("groups are computed separately", {
  g <- rep(c("B", "A"), each = 4)
  r <- stdRateCI(c(x, x + 5), c(n, n), std, groups = g)
  expect_identical(r$groups, c("A", "B"))
  expect_equal(unlist(r[1, 1:3]), stdRateCI(x + 5, n, std))
  expect_equal(unlist(r[2, 1:3]), stdRateCI(x, n, std))
  expect_equal(r$x, c(sum(x + 5), sum(x)))
  # factor levels rule the order, std given in full length
  f <- factor(g, levels = c("B", "A"))
  r2 <- stdRateCI(c(x, x + 5), c(n, n), c(std, std), groups = f)
  expect_identical(as.character(r2$groups), c("B", "A"))
  expect_equal(r2$est, rev(r$est))
  # numeric groups stay numeric
  expect_identical(stdRateCI(c(x, x), c(n, n), std,
                             groups = rep(c(2024, 2023), each = 4))$groups,
                   c(2023, 2024))
})

test_that("std is not recycled over interleaved or incomplete groups", {
  expect_error(stdRateCI(c(x, x), c(n, n), std, groups = rep(1:2, 4)),
               "contiguous")
  expect_error(stdRateCI(c(x, 1, 2), c(n, 1, 2), std,
                         groups = rep(1:2, c(4, 2))), "contiguous")
  expect_error(stdRateCI(x, n, 1), "std")
})

test_that("missing values give NA for their group only", {
  g <- rep(c("B", "A"), each = 4)
  r <- stdRateCI(c(x, NA, x[-1]), c(n, n), std, groups = g)
  expect_true(all(is.na(r[1, c("est", "lci", "uci")])))
  expect_false(anyNA(r[2, ]))
  expect_identical(stdRateCI(NA, 1, 1),
                   c(est = NA_real_, lci = NA_real_, uci = NA_real_))
})

test_that("invalid arguments are rejected", {
  expect_error(stdRateCI(1.5, 10, 1), "'x'")
  expect_error(stdRateCI(-1, 10, 1), "'x'")
  expect_error(stdRateCI(1, 0, 1), "'n'")
  expect_error(stdRateCI(1, 10, -1), "'std'")
  expect_error(stdRateCI(1, 10, 0), "'std'")
  expect_error(stdRateCI(1:2, 10, 1), "length")
  expect_error(stdRateCI(1, 10, 1, conf.level = 1.2), "conf.level")
  expect_error(stdRateCI(1, 10, 1, conf.level = 0.4, sides = "left"),
               "conf.level")
})

test_that("coverage is close to nominal", {
  skip_on_cran()
  set.seed(42)
  lam <- c(1e-4, 5e-4, 2e-3)
  nn  <- c(30000, 8000, 3000)
  st  <- c(27, 4.8, 3.9)
  th  <- sum(st * lam) / sum(st)
  hit <- replicate(2000, {
    ci <- stdRateCI(rpois(3, nn * lam), nn, st)
    ci[["lci"]] <= th && th <= ci[["uci"]]
  })
  expect_gte(mean(hit), 0.945)
})

test_that("fpc: one stratum is the exact interval for the total", {
  # 0 of 93 out of 100: a single case is missed with probability 0.07
  expect_equal(stdRateCI(0, 93, 100, fpc = TRUE, output = "count")[["uci"]], 1)
  expect_equal(stdRateCI(0, 93, 100, fpc = TRUE)[["uci"]], 0.01)
  for (s in c("two.sided", "left", "right"))
    for (a in list(c(0, 1e5, 1e6), c(12, 5e5, 1e6), c(5, 5, 10), c(3, 5, 10))) {
      r <- stdRateCI(a[1], a[2], a[3], fpc = TRUE, output = "count", sides = s)
      h <- hyperCI(a[1], a[2], a[3], method = "clopper-pearson", sides = s)
      expect_equal(r[c(1, 2)[c(TRUE, s != "right")]],
                   h[c(1, 2)[c(TRUE, s != "right")]])
      if (s != "left") expect_equal(r[["uci"]], h[["uci"]])
    }
  # not more cases than persons
  expect_equal(stdRateCI(5, 5, 10, fpc = TRUE, output = "count")[["uci"]], 10)
  expect_lte(stdRateCI(c(5, 4), c(5, 5), c(10, 10), fpc = TRUE)[["uci"]], 1)
  # strata observed completely do not dilute the uncertainty
  expect_equal(stdRateCI(rep(0, 10), c(80, rep(100, 9)), rep(100, 10),
                         fpc = TRUE, output = "count")[2:3],
               hyperCI(0, 80, 100, method = "clopper-pearson")[2:3])
})

test_that("fpc: requirements", {
  for (m in c("tiwari", "wald"))
    expect_error(stdRateCI(1, 10, 20, method = m, fpc = TRUE), "fay-feuer")
  expect_error(stdRateCI(1, 10.5, 20, fpc = TRUE), "whole")
  expect_error(stdRateCI(1, 10, 20.5, fpc = TRUE), "whole")
  expect_error(stdRateCI(11, 10, 20, fpc = TRUE), "'x' <= 'n'")
})

test_that("fpc: many strata, all totals concentrated or spread", {
  skip_on_cran()
  set.seed(7)
  for (k in c(3, 10)) for (case in 1:4) {
    N <- rep(2000, k)
    n <- switch(case, rep(400, k), c(400, rep(1990, k - 1)),
                c(1600, rep(2000, k - 2), 1990),
                round(seq(100, 1900, length.out = k)))
    M <- switch(case, rep(1, k), c(3, rep(0, k - 1)), c(1, rep(5, k - 1)),
                rep(c(0, 6), length.out = k))
    hit <- replicate(1000, {
      ci <- stdRateCI(rhyper(k, M, N - M, n), n, N, fpc = TRUE,
                      output = "count")
      ci[["lci"]] <= sum(M) && sum(M) <= ci[["uci"]]
    })
    expect_gte(mean(hit), 0.94)
  }
})

test_that("fpc: coverage under sampling without replacement", {
  N <- 1000
  # one stratum, all totals
  for (f in c(0.1, 0.5, 0.8, 0.93, 0.99)) {
    ci <- vapply(0:30, function(x)
      stdRateCI(x, N * f, N, fpc = TRUE, output = "count"), numeric(3))
    cov <- vapply(0:30, function(M) {
      x <- 0:M
      sum(dhyper(x, M, N - M, N * f)[ci[2, x + 1] <= M & M <= ci[3, x + 1]])
    }, numeric(1))
    expect_gte(min(cov), 0.95)
  }
  # two strata with different sampling fractions
  for (f in list(c(0.1, 0.9), c(0.5, 0.99), c(0.8, 0.95))) {
    ci <- array(dim = c(13, 13, 2))
    for (i in 0:12) for (j in 0:12)
      ci[i + 1, j + 1, ] <- stdRateCI(c(i, j), N * f, c(N, N), fpc = TRUE,
                                      output = "count")[2:3]
    for (M1 in c(0, 1, 4, 12)) for (M2 in c(0, 1, 4, 12)) {
      p <- outer(dhyper(0:12, M1, N - M1, N * f[1]),
                 dhyper(0:12, M2, N - M2, N * f[2]))
      expect_gte(sum(p[ci[, , 1] <= M1 + M2 & M1 + M2 <= ci[, , 2]]), 0.95)
    }
  }
})
