# wallerDuncanTest() ----------------------------------------------------------

# red clover data, SAS/STAT User's Guide, PROC ANOVA, Example 2:
# Kratio 100, error df 24, MSE 11.78867, F 14.37,
# critical t 1.91873, MSD 4.1665
clover <- data.frame(
  strain = factor(rep(c("3DOK1", "3DOK5", "3DOK4", "3DOK7", "3DOK13",
                        "COMPOS"), each = 5)),
  nitrogen = c(19.4, 32.6, 27.0, 32.1, 33.0,  17.7, 24.8, 27.9, 25.2, 24.3,
               17.0, 19.4,  9.1, 11.9, 15.8,  20.7, 21.0, 20.5, 18.8, 18.6,
               14.3, 14.4, 11.8, 11.6, 14.2,  17.3, 19.4, 19.1, 16.9, 20.8))

test_that("clover: critical t, MSD and decisions agree with SAS", {
  r <- wallerDuncanTest(nitrogen ~ strain, data = clover)
  expect_s3_class(r, "WallerDuncanTest")
  z <- r$strain

  expect_equal(attr(z, "tCrit"), 1.91873, tolerance = 1e-5)
  expect_equal(unique(z$msd), 4.1665, tolerance = 1e-4)
  expect_equal(unname(attr(z, "statistic")), 14.37, tolerance = 1e-3)
  expect_equal(attr(z, "mse"), 11.78867, tolerance = 1e-6)
  expect_equal(unname(attr(z, "df")), c(5, 24))

  # SAS grouping A | B | CB | CD | ED | E: exactly the pairs sharing a
  # letter are not significant
  ns <- sort(paste(z$level1, z$level2, sep = "-")[!z$signif])
  expect_identical(ns, sort(c("3DOK4-3DOK13", "COMPOS-3DOK4",
                              "3DOK7-3DOK5", "COMPOS-3DOK7")))
})

test_that("interfaces agree", {
  r1 <- wallerDuncanTest(nitrogen ~ strain, data = clover)
  r2 <- wallerDuncanTest(aov(nitrogen ~ strain, data = clover))
  r3 <- wallerDuncanTest(clover$nitrogen, clover$strain)
  expect_equal(r1$strain$msd, r2$strain$msd)
  expect_equal(r1$strain$diff, r3$g$diff)
  expect_identical(r1$strain$signif, r3$g$signif)
})

test_that("formula: subset is evaluated in data", {
  r <- wallerDuncanTest(breaks ~ tension, data = warpbreaks,
                        subset = wool == "A")
  expect_equal(attr(r$tension, "df")[["f"]], 24)
})

test_that("larger k-ratio is stricter, larger F more liberal", {
  t100 <- lumen:::.wallerT(100, 5, 24, 14.37)
  t500 <- lumen:::.wallerT(500, 5, 24, 14.37)
  t50  <- lumen:::.wallerT(50, 5, 24, 14.37)
  expect_true(t50 < t100 && t100 < t500)
  expect_true(lumen:::.wallerT(100, 5, 24, 50) < t100)
  expect_true(lumen:::.wallerT(100, 5, 24, 2) > t100)
})

test_that("limit F, f -> Inf: normal k-ratio solution", {
  h <- function(z) dnorm(z) + z * pnorm(z)
  z <- uniroot(function(z) h(z) / h(-z) - 100, c(0, 5), tol = 1e-12)$root
  expect_equal(lumen:::.wallerT(100, 1000, 1e6, 1e6), z, tolerance = 1e-4)
})

test_that("large error df does not underflow", {
  tb <- lumen:::.wallerT(100, 4, 5000, 40)
  expect_true(is.finite(tb))
  expect_true(tb > 1.72 && tb < 1.8)
  expect_true(is.finite(lumen:::.wallerT(100, 5, 1e5, 500)))
})

test_that("unbalanced: MSD per pair from its own group sizes", {
  wb <- warpbreaks[-(1:5), ]
  r <- wallerDuncanTest(aov(breaks ~ tension, data = wb))
  z <- r$tension
  n <- attr(z, "n")
  ml <- z$level1 == "M" & z$level2 == "L"
  hm <- z$level1 == "H" & z$level2 == "M"
  expect_equal(z$msd[ml],
               attr(z, "tCrit") * sqrt(attr(z, "mse") * (1 / n[["L"]] + 1 / n[["M"]])))
  expect_false(isTRUE(all.equal(z$msd[ml], z$msd[hm])))
})

test_that("nonorthogonal multi-factor designs are rejected", {
  # treatment A/B with cell counts (9, 1) and (1, 9) in two blocks: the
  # marginal SE factor 1/10 + 1/10 = 0.2 against 0.556 for the
  # block-adjusted contrast
  set.seed(1)
  d <- data.frame(block = factor(rep(1:2, each = 10)),
                  trt = factor(c(rep("A", 9), "B", "A", rep("B", 9))),
                  y = rnorm(20))
  expect_error(wallerDuncanTest(aov(y ~ block + trt, data = d)), "orthogonal")

  # proportional frequencies in an additive model are fine
  d2 <- data.frame(block = factor(rep(1:2, c(10, 20))),
                   trt = factor(c(rep(c("A", "B"), c(4, 6)),
                                  rep(c("A", "B"), c(8, 12)))),
                   y = rnorm(30))
  expect_s3_class(wallerDuncanTest(aov(y ~ block + trt, data = d2), which = "trt"),
                  "WallerDuncanTest")
  # ... but not with an interaction
  expect_error(wallerDuncanTest(aov(y ~ block * trt, data = d2)), "orthogonal")

  # a factor that enters through an interaction only is checked as well
  d3 <- data.frame(A = factor(rep(c("a1", "a2"), each = 10)),
                   B = factor(c(rep("b1", 9), "b2", "b1", rep("b2", 9))),
                   y = rnorm(20))
  expect_error(wallerDuncanTest(aov(y ~ A + A:B, data = d3)), "orthogonal")
  # ... and a character predictor
  d3$B <- as.character(d3$B)
  expect_error(wallerDuncanTest(aov(y ~ A + B, data = d3)), "orthogonal")

  # balanced with interaction: fine
  expect_s3_class(wallerDuncanTest(aov(breaks ~ wool * tension, data = warpbreaks)),
                  "WallerDuncanTest")
  # unbalanced one-way: fine
  expect_s3_class(wallerDuncanTest(aov(breaks ~ tension, data = warpbreaks[-1, ])),
                  "WallerDuncanTest")
})

test_that("weights are rejected, also through the formula", {
  w <- rep(1:2, 27)
  expect_error(wallerDuncanTest(breaks ~ tension, data = warpbreaks, weights = w),
               "weighted")
  expect_error(wallerDuncanTest(warpbreaks$breaks, warpbreaks$tension, weights = w),
               "weighted")
  # unit weights change nothing and are accepted
  expect_s3_class(wallerDuncanTest(aov(breaks ~ tension, data = warpbreaks,
                                       weights = rep(1, 54))),
                  "WallerDuncanTest")
})

test_that("weights are rejected by the other pairwise procedures as well", {
  w <- rep(1:2, 27)
  fitW <- aov(breaks ~ tension, data = warpbreaks, weights = w)
  expect_error(postHocTest(fitW), "weighted")
  expect_error(postHocTest(aov(breaks ~ tension, data = warpbreaks), weights = w),
               "weighted")
  expect_error(scheffeTest(breaks ~ tension, data = warpbreaks, weights = w),
               "weighted")
  expect_error(scheffeTest(warpbreaks$breaks, warpbreaks$tension, weights = w),
               "weighted")
  expect_error(gamesHowellTest(breaks ~ tension, data = warpbreaks, weights = w),
               "weighted")
  expect_error(gamesHowellTest(fitW), "weighted")
  expect_error(wallerDuncanTest(aov(breaks ~ tension, data = warpbreaks, weights = w)),
               "weighted")
})

test_that("extreme F does not overflow the scaled integrand", {
  tb <- lumen:::.wallerT(100, 5, 120, 1e30)
  expect_true(is.finite(tb))
  # F -> Inf: t_B approaches the unadjusted solution for nu = f + q,
  # which lies below the normal limit's t counterpart only slightly
  expect_true(tb > 1.70 && tb < 1.80)
})

test_that("ambiguous composite labels do not break the result", {
  set.seed(2)
  g <- factor(rep(c("C", "B-C", "A-B", "A"), each = 6),
              levels = c("C", "B-C", "A-B", "A"))
  y <- rnorm(24) + as.integer(g)
  r <- wallerDuncanTest(y, g)
  z <- r$g
  expect_equal(nrow(z), 6L)
  expect_equal(sum(paste(z$level1, z$level2, sep = "-") == "A-B-C"), 2L)
  expect_output(print(r), "A-B-C")
  s <- signifDiff(r, labels = "names")
  expect_identical(rownames(s$g), levels(g))
})

test_that("two factors: main effects only", {
  fit <- aov(breaks ~ wool * tension, data = warpbreaks)
  r <- wallerDuncanTest(fit)
  expect_named(r, c("wool", "tension"))
  expect_equal(attr(r$tension, "df")[["q"]], 2)
  expect_error(wallerDuncanTest(fit, which = "wool:tension"), "main effects only")
  expect_error(wallerDuncanTest(fit, which = "nope"), "non-factor")
  expect_named(wallerDuncanTest(fit, which = "tension"), "tension")
})

test_that("invalid input", {
  fit <- aov(breaks ~ tension, data = warpbreaks)
  expect_error(wallerDuncanTest(fit, kRatio = 1), "kRatio")
  expect_error(wallerDuncanTest(fit, kRatio = c(50, 100)), "kRatio")
  expect_error(wallerDuncanTest(fit, kRatio = NA), "kRatio")
  expect_error(wallerDuncanTest(warpbreaks$breaks), "'g' is missing")
  expect_error(wallerDuncanTest(aov(breaks ~ tension + I(as.numeric(wool)),
                                    data = warpbreaks)), "covariate")
})

test_that("print and signifDiff", {
  r <- wallerDuncanTest(nitrogen ~ strain, data = clover)
  expect_output(print(r), "critical t = 1.919")

  s <- signifDiff(r, labels = "names", direction = FALSE)
  expect_s3_class(s, "signifDiff")
  expect_true(is.na(attr(s, "sig.level")))
  expect_identical(attr(s, "criterion"), "k-ratio = 100")
  expect_identical(s$strain["3DOK4", "diff"], "3DOK1, 3DOK5, 3DOK7")
  expect_output(print(s), "at k-ratio = 100")
})
