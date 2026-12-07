# signifDiff() ---------------------------------------------------------------

fit <- aov(breaks ~ tension, data = warpbreaks)
ph  <- postHocTest(fit, method = "hsd")
# HSD p-values: M-L 0.038, H-L 0.0014, H-M 0.46; means L > M > H

test_that("PostHocTest: levels, labels and signed differences", {
  s <- signifDiff(ph)
  expect_s3_class(s, "signifDiff")
  expect_named(s, "tension")
  expect_equal(attr(s, "sig.level"), 0.05)
  expect_true(attr(s, "signed"))

  d <- s$tension
  expect_identical(rownames(d), c("L", "M", "H"))
  expect_identical(d$label, c("1", "2", "3"))
  expect_identical(d$diff, c("2+, 3+", "1-", "1-"))
})

test_that("sig.level: default from conf.level, explicit value wins", {
  s <- signifDiff(postHocTest(fit, conf.level = 0.99))
  expect_equal(attr(s, "sig.level"), 0.01)
  expect_identical(s$tension$diff, c("3+", "", "1-"))

  s <- signifDiff(ph, sig.level = 0.01)
  expect_identical(s$tension$diff, c("3+", "", "1-"))
  expect_identical(signifDiff(ph, sig.level = 1e-6)$tension$diff, c("", "", ""))
})

test_that("direction = FALSE drops the signs", {
  s <- signifDiff(ph, direction = FALSE)
  expect_false(attr(s, "signed"))
  expect_identical(s$tension$diff, c("2, 3", "1", "1"))
})

test_that("labels and sep", {
  expect_identical(signifDiff(ph, labels = "letters")$tension$diff,
                   c("b+, c+", "a-", "a-"))
  expect_identical(signifDiff(ph, labels = "LETTERS")$tension$label,
                   c("A", "B", "C"))
  expect_identical(signifDiff(ph, labels = "names", sep = "/")$tension$diff,
                   c("M+/H+", "L-", "L-"))
  expect_identical(signifDiff(ph, labels = c("lo", "mid", "hi"))$tension$diff,
                   c("mid+, hi+", "lo-", "lo-"))
  lv <- c("control", "treatment", "placebo")
  expect_identical(lumen:::.makeLabels(lv, "abbreviate", minlength = 4),
                   unname(abbreviate(lv, minlength = 4)))
  expect_error(signifDiff(ph, labels = c("a", "b")), "one entry per level")
  expect_error(signifDiff(ph, labels = "foo"))
})

test_that("works on every term of a multi-factor model", {
  fit2 <- aov(breaks ~ wool + tension, data = warpbreaks)
  s <- signifDiff(postHocTest(fit2))
  expect_named(s, c("wool", "tension"))
  expect_identical(rownames(s$wool), c("A", "B"))
})

test_that("ordered = TRUE: same verdicts, other level order", {
  s <- signifDiff(postHocTest(fit, ordered = TRUE), labels = "names")
  expect_identical(rownames(s$tension), c("H", "M", "L"))
  expect_identical(s$tension["L", "diff"], "H+, M+")
  expect_identical(s$tension["H", "diff"], "L-")
})

test_that("p-value branch: no signs, warning only if asked for", {
  pv <- postHocTest(fit, conf.level = NA)
  expect_no_warning(s <- signifDiff(pv))
  expect_equal(attr(s, "sig.level"), 0.05)
  expect_false(attr(s, "signed"))
  expect_identical(s$tension$diff, c("2, 3", "1", "1"))
  expect_warning(signifDiff(pv, direction = TRUE), "no differences")
})

test_that("pairwise.htest", {
  pw <- pairwise.t.test(warpbreaks$breaks, warpbreaks$tension)
  s <- signifDiff(pw)
  expect_s3_class(s, "signifDiff")
  expect_named(s, pw$data.name)
  expect_false(attr(s, "signed"))

  # reference from the object's own p-values
  p <- pw$p.value
  sig <- c(L = paste(c("2", "3")[c(p["M", "L"], p["H", "L"]) < 0.05], collapse = ", "))
  expect_identical(s[[1L]]["L", "diff"], sig[["L"]])

  expect_warning(signifDiff(pw, direction = TRUE), "no differences")
  expect_identical(signifDiff(pw, sig.level = 1e-8)[[1L]]$diff, c("", "", ""))
})

test_that("print: legend only for signed results", {
  expect_output(print(signifDiff(ph)), "Sign codes")
  expect_output(print(signifDiff(ph)), "sig.level = 0.05", fixed = TRUE)
  out <- capture.output(print(signifDiff(ph), legend = FALSE))
  expect_false(any(grepl("Sign codes", out)))
  out <- capture.output(print(signifDiff(ph, direction = FALSE)))
  expect_false(any(grepl("Sign codes", out)))
  # wrapped in expect_output(): print() would write to the console during the run
  expect_output(expect_invisible(print(signifDiff(ph))))
})

test_that(".pairMatrices: symmetric p, antisymmetric d", {
  m <- lumen:::.pairMatrices(ph$tension, shape = "interval")
  expect_equal(m$p, t(m$p))
  expect_equal(m$d, -t(m$d))
  expect_equal(m$d["M", "L"], ph$tension["M-L", "diff"])
  expect_equal(m$p["L", "H"], ph$tension["H-L", "p.value"])
  expect_true(all(is.na(diag(m$p))))

  # given levels are preferred over the pair labels
  z <- ph$tension
  expect_equal(lumen:::.pairMatrices(z, shape = "interval",
                                     lvls = c("L", "M", "H")), m)
  expect_error(lumen:::.pairMatrices(z, shape = "interval",
                                     lvls = c("L", "M", "H", "X")),
               "does not match")
})

test_that(".deduceLevels", {
  expect_identical(lumen:::.deduceLevels(c("M-L", "H-L", "H-M")),
                   c("L", "M", "H"))
  expect_identical(lumen:::.deduceLevels(c("b-a", "c-a", "d-a", "c-b", "d-b", "d-c")),
                   c("a", "b", "c", "d"))
  # a separator inside a level name cannot be resolved
  expect_error(lumen:::.deduceLevels(c("b-1-a-1", "c-1-a-1", "c-1-b-1")),
               "cannot be recovered")
})

test_that(".letterSeq continues beyond the alphabet", {
  ls <- lumen:::.letterSeq
  expect_identical(ls(3), c("a", "b", "c"))
  expect_identical(ls(26), letters)
  expect_identical(ls(28)[27:28], c("aa", "ab"))
  expect_identical(ls(28, LETTERS)[27:28], c("AA", "AB"))
  expect_length(unique(ls(700)), 700)
  # after zz comes aaa, not a second aa
  expect_identical(ls(704)[702:704], c("zz", "aaa", "aab"))
  expect_length(unique(ls(20000)), 20000)
})

test_that("a level called 'p.value' does not change the shape", {
  # triangle with column names L, p.value: must stay a triangle
  set.seed(7)
  g <- factor(rep(c("L", "p.value", "Z"), each = 10),
              levels = c("L", "p.value", "Z"))
  y <- rnorm(30) + 2 * as.integer(g)
  pw <- pairwise.t.test(y, g)
  expect_true("p.value" %in% colnames(pw$p.value))
  s <- signifDiff(pw, labels = "names")
  expect_identical(rownames(s[[1]]), levels(g))

  ph0 <- postHocTest(aov(y ~ g), conf.level = NA)
  s0 <- signifDiff(ph0, labels = "names")
  expect_identical(rownames(s0$g), levels(g))
})

test_that("two levels in the p-value branch", {
  # the triangle was dropped to a scalar
  f2 <- aov(breaks ~ wool, data = warpbreaks)
  for (r in list(postHocTest(f2, conf.level = NA),
                 scheffeTest(f2, conf.level = NA))) {
    expect_identical(dim(r$wool), c(1L, 1L))
    expect_identical(rownames(signifDiff(r)$wool), c("A", "B"))
    expect_identical(signifDiff(r, sig.level = 0.5)$wool$diff, c("2", "1"))
  }
  tab <- rbind(a = c(10, 30), b = c(20, 5))
  expect_identical(signifDiff(postHocTest(tab))[[1L]]$diff, c("2", "1"))
})

test_that("user contrasts are no pairwise comparisons", {
  # B-A, C-B, C-A: three rows for three levels, but not in the order of the
  # triangle. The levels were guessed and the last two rows swapped silently
  ctr <- cbind(c(-1, 1, 0), c(0, -1, 1), c(-1, 0, 1))
  expect_error(signifDiff(scheffeTest(fit, contrasts = ctr)), "all pairwise")
  # two contrasts give a 2 x 2 matrix, which passed as a triangle
  expect_error(signifDiff(scheffeTest(fit, contrasts = ctr[, 1:2],
                                      conf.level = NA)), "all pairwise")
})

test_that("level names containing the separator", {
  d <- data.frame(y = warpbreaks$breaks,
                  g = factor(warpbreaks$tension, labels = c("a-1", "a-2", "b")))
  s <- signifDiff(postHocTest(aov(y ~ g, data = d)))
  expect_identical(rownames(s$g), c("a-1", "a-2", "b"))
  expect_identical(s$g$diff, c("2+, 3+", "1-", "1-"))
})

test_that("rankTest", {
  x <- c(1:8, 11:18, 21:28)
  g <- gl(3, 8, labels = c("A", "B", "C"))
  for (fun in list(dunnTest, conoverTest, nemenyiTest)) {
    s <- signifDiff(fun(x, g))
    expect_true(attr(s, "signed"))
    expect_match(s[[1L]]["C", "diff"], "1+", fixed = TRUE)
    expect_output(print(s), "mean rank of the row level")
  }
  # no common ranking, no direction; independent of the output format
  s <- signifDiff(dscfTest(x, g))
  expect_identical(s[[1L]]$diff, c("2, 3", "1, 3", "1, 2"))
  expect_identical(signifDiff(dunnTest(x, g, output = "matrix")),
                   signifDiff(dunnTest(x, g)))
  expect_error(signifDiff(steelTest(x, g)), "all pairwise")
  # output of the tests themselves is unchanged by the stored estimates
  out <- capture.output(print(postHocTest(fit, conf.level = NA)))
  expect_false(any(grepl("estimates", out)))
})
