# compactLetters() -----------------------------------------------------------

fit <- aov(breaks ~ tension, data = warpbreaks)
ph  <- postHocTest(fit, method = "hsd")
# HSD p-values: M-L 0.038, H-L 0.0014, H-M 0.46; means L > M > H

# do two rows share a letter?
sharing <- function(sets) tcrossprod(sets) > 0

randomSignif <- function(k, prob) {
  m <- matrix(FALSE, k, k)
  m[lower.tri(m)] <- runif(k * (k - 1) / 2) < prob
  m | t(m)
}


test_that("PostHocTest: letters, order and structure", {
  r <- compactLetters(ph)
  expect_s3_class(r, "compactLetters")
  expect_named(r, "tension")
  expect_equal(attr(r, "sig.level"), 0.05)
  expect_named(r$tension, c("estimate", "letters"))
  expect_identical(rownames(r$tension), c("L", "M", "H"))
  expect_identical(r$tension$letters, c("a", "b", "b"))
  expect_equal(r$tension$estimate,
               as.numeric(tapply(warpbreaks$breaks, warpbreaks$tension, mean)))
})

test_that("the intransitive case", {
  r <- compactLetters(ph, sig.level = 0.01)
  expect_identical(r$tension$letters, c("a", "ab", "b"))
  expect_identical(compactLetters(postHocTest(fit, conf.level = 0.99))$tension,
                   r$tension)
})

test_that("all or none significant", {
  expect_identical(compactLetters(ph, sig.level = 1e-9)$tension$letters,
                   rep("a", 3))
  expect_identical(compactLetters(ph, sig.level = 0.99)$tension$letters,
                   c("a", "b", "c"))
})

test_that("decreasing = FALSE starts with the smallest estimate", {
  r <- compactLetters(ph, decreasing = FALSE)
  expect_identical(rownames(r$tension), c("H", "M", "L"))
  expect_identical(r$tension$letters, c("a", "a", "b"))
  expect_error(compactLetters(ph, decreasing = NA))
})

test_that("independent of the shape and order of the post hoc object", {
  ref <- compactLetters(ph)$tension
  expect_equal(compactLetters(postHocTest(fit, conf.level = NA))$tension, ref)
  expect_equal(compactLetters(postHocTest(fit, ordered = TRUE))$tension, ref)
})

test_that("several terms, interactions, two levels", {
  fit2 <- aov(breaks ~ wool * tension, data = warpbreaks)
  r <- compactLetters(postHocTest(fit2))
  expect_named(r, c("wool", "tension", "wool:tension"))
  expect_identical(nrow(r[["wool:tension"]]), 6L)
  expect_identical(rownames(r[["wool:tension"]])[1L], "A:L")
  expect_identical(
    compactLetters(postHocTest(fit2, conf.level = NA))[["wool:tension"]]$letters,
    r[["wool:tension"]]$letters)
})

test_that("further PostHocTest producers", {
  expect_identical(rownames(compactLetters(scheffeTest(fit))$tension),
                   c("L", "M", "H"))
  expect_equal(compactLetters(scheffeTest(fit, conf.level = NA))$tension,
               compactLetters(scheffeTest(fit))$tension)

  gh <- list(gamesHowellTest(warpbreaks$breaks, warpbreaks$tension),
             gamesHowellTest(breaks ~ tension, data = warpbreaks),
             gamesHowellTest(fit))
  p <- gh[[1L]][[1L]][, "p.value"]
  for (g in gh) {
    r <- compactLetters(g)[[1L]]
    expect_identical(rownames(r), c("L", "M", "H"))
    share <- vapply(strsplit(names(p), "-"), function(lv) {
      l <- strsplit(r[lv, "letters"], "")
      length(intersect(l[[1L]], l[[2L]])) > 0L
    }, NA)
    expect_identical(share, unname(p >= 0.05))
  }

  # chi-square tests have no location, the order of the rows is kept
  tab <- rbind(a = c(10, 30), b = c(20, 5), c = c(12, 28))
  r <- compactLetters(postHocTest(tab))[[1L]]
  expect_named(r, "letters")
  expect_identical(r$letters, c("a", "b", "a"))
})

test_that("rankTest: sorted by mean ranks resp. medians", {
  x <- c(21:28, 1:8, 11:18)
  g <- gl(3, 8, labels = c("A", "B", "C"))

  for (fun in list(dunnTest, conoverTest, nemenyiTest)) {
    r <- compactLetters(fun(x, g))
    expect_identical(rownames(r[[1L]]), c("A", "C", "B"))
    expect_equal(r[[1L]]$estimate, c(20.5, 12.5, 4.5))
    expect_identical(attr(r, "estimator"), "mean rank")
    expect_identical(compactLetters(fun(x, g, output = "matrix")), r)
  }
  expect_identical(compactLetters(conoverTest(x, g))[[1L]]$letters,
                   c("a", "b", "c"))

  r <- compactLetters(dscfTest(x, g))
  expect_equal(r[[1L]]$estimate, c(24.5, 14.5, 4.5))
  expect_identical(attr(r, "estimator"), "median")
  expect_identical(r[[1L]]$letters, c("a", "b", "c"))

  # formula interface and list input
  r <- compactLetters(dunnTest(breaks ~ tension, data = warpbreaks))
  expect_identical(rownames(r[[1L]]), c("L", "M", "H"))
  expect_identical(compactLetters(dunnTest(split(x, g)))[[1L]],
                   compactLetters(dunnTest(x, g))[[1L]])
})

test_that("WallerDuncanTest", {
  w <- wallerDuncanTest(fit)
  r <- compactLetters(w)
  expect_identical(rownames(r$tension), c("L", "M", "H"))
  z <- w$tension
  sets <- strsplit(setNames(r$tension$letters, rownames(r$tension)), "")
  share <- mapply(function(a, b) length(intersect(sets[[a]], sets[[b]])) > 0L,
                  z$level1, z$level2)
  expect_identical(unname(share), !z$signif)
  expect_output(print(r), "k-ratio = 100")
})

test_that("pairwise.htest: estimates on request", {
  pw <- with(warpbreaks, pairwise.t.test(breaks, tension))
  r <- compactLetters(pw)
  expect_named(r[[1L]], "letters")
  expect_identical(rownames(r[[1L]]), c("L", "M", "H"))

  r <- compactLetters(pw, estimate = c(H = 3, L = 1, M = 2))
  expect_identical(rownames(r[[1L]]), c("H", "M", "L"))
  expect_identical(compactLetters(pw, estimate = 1:3), r)

  expect_error(compactLetters(pw, estimate = 1:2), "one finite number per level")
  expect_error(compactLetters(pw, estimate = c(1, NA, 2)), "one finite number")
  expect_error(compactLetters(pw, estimate = c(x = 1, L = 2, M = 3)),
               "do not match")
})

test_that("matrix: p-values, decisions, triangles", {
  p <- matrix(c(NA, 0.20, 0.01, 0.20, NA, 0.30, 0.01, 0.30, NA), 3,
              dimnames = list(c("A", "B", "C"), NULL))
  r <- compactLetters(p)
  expect_identical(r$x, data.frame(letters = c("a", "ab", "b"),
                                   row.names = c("A", "B", "C")))

  expect_identical(compactLetters(p < 0.05)$x, r$x)
  expect_identical(attr(compactLetters(p < 0.05), "sig.level"), NA_real_)

  for (tri in list(upper.tri(p), lower.tri(p))) {
    q <- p
    q[tri] <- NA
    expect_identical(compactLetters(q)$x, r$x)
  }

  q <- p
  diag(q) <- 1
  expect_identical(compactLetters(q)$x, r$x)
  diag(q) <- 0
  expect_identical(compactLetters(q)$x, r$x)

  expect_identical(rownames(compactLetters(unname(p))$x), c("1", "2", "3"))
  # p equal to sig.level is not significant
  expect_identical(compactLetters(p, sig.level = 0.01)$x$letters, rep("a", 3))
})

test_that("matrix: invalid input", {
  p <- matrix(0.5, 3, 3)
  expect_error(compactLetters(p[, 1:2]), "square")
  expect_error(compactLetters(matrix("a", 2, 2)), "square")
  q <- p; q[1, 2] <- 0.1
  expect_error(compactLetters(q), "symmetric")
  q <- p; q[1, 2] <- q[2, 1] <- 1.1
  expect_error(compactLetters(q), "between 0 and 1")
  q <- p; q[1, 2] <- q[2, 1] <- NA
  expect_error(compactLetters(q), "1 of the pairwise comparisons are missing")
  expect_error(compactLetters(`dimnames<-`(p, list(1:3, 3:1))), "differ")
  expect_error(compactLetters(`rownames<-`(p, c(1, 1, 2))), "unique")
})

test_that("stops where the display is not defined", {
  x <- c(21:28, 1:8, 11:18)
  g <- gl(3, 8, labels = c("A", "B", "C"))

  # comparisons with a control
  expect_error(compactLetters(dunnettTest(x, g)), "all pairwise")
  expect_error(compactLetters(steelTest(x, g)), "all pairwise")

  # user contrasts, also if there is only one, looking like a pair
  ctr <- cbind(c(-1, 1, 0), c(0, -1, 1), c(-1, 0, 1))
  expect_error(compactLetters(scheffeTest(fit, contrasts = ctr)), "all pairwise")
  expect_error(compactLetters(scheffeTest(fit, contrasts = ctr[, 1])),
               "all pairwise")
  expect_error(compactLetters(scheffeTest(fit, contrasts = ctr[, 1],
                                          conf.level = NA)), "all pairwise")

  # one-sided
  for (fun in list(dunnTest, conoverTest))
    for (alt in c("less", "greater"))
      expect_error(compactLetters(fun(x, g, alternative = alt)), "one-sided")

  # incomputable comparisons
  y <- c(1, 1, 2, 2, 5, 6, 7, 9)
  h <- factor(rep(1:3, c(2, 2, 4)))
  gh <- suppressWarnings(gamesHowellTest(y, h))
  expect_true(anyNA(gh[[1L]][, "p.value"]))
  expect_error(compactLetters(gh), "missing")
})

test_that("the letters reproduce any pattern, without redundancy", {
  set.seed(42)
  for (r in 1:200) {
    k <- sample(2:10, 1)
    sig <- randomSignif(k, runif(1))
    sets <- lumen:::.letterSets(sig)

    # share a letter <=> not significant (the diagonal: each has a letter)
    expect_identical(sharing(sets), !sig)

    # dropping any single entry breaks the display
    needed <- vapply(which(sets), function(e) {
      s <- sets
      s[e] <- FALSE
      !identical(sharing(s), !sig)
    }, NA)
    expect_true(all(needed))
  }
})

test_that("number of letters in known cases", {
  nLetters <- function(sig) ncol(lumen:::.letterSets(sig))
  expect_identical(nLetters(matrix(FALSE, 5, 5)), 1L)
  expect_identical(nLetters(row(diag(5)) != col(diag(5))), 5L)
  # neighbours only are not significant: k - 1 letters
  m <- abs(row(diag(6)) - col(diag(6))) > 1
  expect_identical(nLetters(m), 5L)
  expect_identical(
    compactLetters(m)$x$letters,
    c("a", "ab", "bc", "cd", "de", "e"))
  # 4-cycle: no line display exists, four letters are needed
  m <- matrix(FALSE, 4, 4)
  m[1, 3] <- m[3, 1] <- m[2, 4] <- m[4, 2] <- TRUE
  expect_identical(nLetters(m), 4L)
  # contrived: 15 separate significant pairs would need 2^15 letters
  m <- matrix(FALSE, 30, 30)
  for (i in seq(1, 29, 2)) m[i, i + 1] <- m[i + 1, i] <- TRUE
  expect_error(nLetters(m), "too many letters")
})

test_that("more than 26 and 52 letters", {
  expect_identical(lumen:::.letterSymbols(3), c("a", "b", "c"))
  s <- lumen:::.letterSymbols(120)
  expect_identical(s[c(26, 27, 52, 53, 105)], c("z", "A", "Z", "a1", "a2"))
  expect_identical(anyDuplicated(s), 0L)

  m <- row(diag(60)) != col(diag(60))
  expect_identical(compactLetters(m)$x$letters, s[1:60])
})

test_that("print", {
  expect_output(print(compactLetters(ph)), "sig.level = 0.05", fixed = TRUE)
  expect_output(print(compactLetters(ph)), "mean")
  expect_output(print(compactLetters(ph)), "does not mean they are equal")
  out <- capture.output(print(compactLetters(ph), legend = FALSE))
  expect_false(any(grepl("equal", out)))
  expect_output(print(compactLetters(matrix(0.5, 2, 2) > 1)), "given decisions")
  expect_output(expect_invisible(print(compactLetters(ph))))
})
