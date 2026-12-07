
#' Compact Letter Display of Pairwise Comparisons
#'
#' Summarises all pairwise comparisons of a post hoc test by letters. Two
#' levels sharing a letter are not significantly different, two levels without
#' a common letter are.
#'
#' A shared letter means that the null hypothesis was *not rejected* for this
#' pair. It does not mean that the two levels are equal, and the relation is
#' not transitive: with the letters `a`, `ab` and `b`, the second level is
#' distinguishable from neither of the others, yet these differ from each
#' other. Were a shared letter to mean equality, the first and the third level
#' would have to be equal, too.
#'
#' The letters are built from the decisions alone, so the display is valid for
#' any pattern of significances, including those which occur with unequal group
#' sizes or variances and cannot be drawn by underlining sorted means. They are
#' found by the insert-and-absorb algorithm with subsequent sweeping (Piepho,
#' 2004). The result always reproduces the decisions, and no letter in it can
#' be left out. The smallest possible number of letters is not guaranteed in
#' rare cases, as finding it is an NP-hard problem (Gramm et al., 2007).
#'
#' The levels are sorted by the location estimate the test is based on: the
#' mean for `PostHocTest` and `WallerDuncanTest` objects, the mean rank for
#' [dunnTest()], [conoverTest()] and [nemenyiTest()]. [dscfTest()] ranks each
#' pair separately, there the group medians are used. Where no estimate is
#' available, the order of the levels is kept.
#'
#' The display is only defined for complete sets of two-sided comparisons. The
#' function stops for comparisons with a control ([dunnettTest()],
#' [steelTest()]), for user-defined contrasts in [scheffeTest()], for one-sided
#' tests and if any comparison is missing, as a shared letter would suggest a
#' comparison which was never made. Note that `pairwise.htest` objects do not
#' hold the alternative, so it cannot be checked for them.
#'
#' @param x an object of class `PostHocTest` as returned by [postHocTest()],
#'   [scheffeTest()] or [gamesHowellTest()], of class `rankTest` as returned by
#'   [dunnTest()], [conoverTest()], [nemenyiTest()] or [dscfTest()], of class
#'   `WallerDuncanTest` as returned by [wallerDuncanTest()], of class
#'   `pairwise.htest` as returned by [pairwise.t.test()] and friends, or a
#'   symmetric matrix of either p-values or logical values, `TRUE` denoting a
#'   significant difference. In a matrix the diagonal is ignored and one of the
#'   triangles may be `NA`.
#' @param sig.level the significance level; defaults to `1 - conf.level` of a
#'   `PostHocTest` object, and to 0.05 where no confidence level is stored. Not
#'   used for `WallerDuncanTest` objects and logical matrices.
#' @param estimate a numeric vector with the location estimates of the levels,
#'   used for sorting. If named, it is matched by name, otherwise it must be in
#'   the order of the levels.
#' @param decreasing logical; if `TRUE` (default), the letter `a` is given to
#'   the level with the largest estimate, otherwise to the one with the
#'   smallest.
#' @param \dots further arguments, not used so far.
#'
#' @return a list of class `"compactLetters"` with one data frame per term,
#'   each holding the columns `estimate` (omitted if not available) and
#'   `letters`, with the levels as row names. The significance level is kept in
#'   the attribute `sig.level`. Beyond 26 letters the upper case letters are
#'   used, followed by `a1`, `b1` and so on.
#'
#' @references
#' Piepho, H.-P. (2004): An algorithm for a letter-based representation of
#' all-pairwise comparisons. *Journal of Computational and Graphical
#' Statistics*, 13(2), 456--466.
#'
#' Gramm, J., Guo, J., Hüffner, F., Niedermeier, R., Piepho, H.-P. and
#' Schmid, R. (2007): Algorithms for compact letter displays: Comparison and
#' evaluation. *Computational Statistics & Data Analysis*, 52(2), 725--736.
#'
#' @examples
#' r.aov <- aov(breaks ~ tension, data = warpbreaks)
#' res <- postHocTest(r.aov, method = "hsd")
#'
#' compactLetters(res)
#'
#' # M shares a letter with both L and H, which differ from each other
#' compactLetters(res, sig.level = 0.01)
#'
#' # the same decisions, listed as differences
#' signifDiff(res, sig.level = 0.01)
#'
#' # rank based procedures
#' compactLetters(dunnTest(Ozone ~ factor(Month), data = airquality))
#'
#' # supply the means for an object which does not hold them
#' with(warpbreaks,
#'   compactLetters(pairwise.t.test(breaks, tension),
#'                  estimate = tapply(breaks, tension, mean)))
#'
#' # any other procedure: a matrix of p-values
#' p <- matrix(c(  NA, 0.20, 0.01,
#'               0.20,   NA, 0.30,
#'               0.01, 0.30,   NA), nrow = 3,
#'             dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
#' compactLetters(p)
#'
#' @seealso [signifDiff()], [postHocTest()], [pairwise.t.test()]
#'
#' @family test.posthoc
#' @concept multiple-comparisons
#' @concept post-hoc
#'
#' @export
compactLetters <- function(x, ...) {
  UseMethod("compactLetters")
}




#' @rdname compactLetters
#' @export
compactLetters.PostHocTest <- function(x,
                                       sig.level = NULL,
                                       decreasing = TRUE,
                                       ...) {

  .compactLetters(.pairsPostHoc(x, sig.level = sig.level),
                  decreasing = decreasing)
}




#' @rdname compactLetters
#' @export
compactLetters.rankTest <- function(x,
                                    sig.level = 0.05,
                                    decreasing = TRUE,
                                    ...) {

  .compactLetters(.pairsRankTest(x, sig.level = sig.level),
                  decreasing = decreasing)
}




#' @rdname compactLetters
#' @export
compactLetters.WallerDuncanTest <- function(x, decreasing = TRUE, ...) {

  .compactLetters(.pairsWallerDuncan(x), decreasing = decreasing)
}




#' @rdname compactLetters
#' @export
compactLetters.pairwise.htest <- function(x,
                                          sig.level = 0.05,
                                          estimate = NULL,
                                          decreasing = TRUE,
                                          ...) {

  pairs <- .pairsPairwiseHtest(x, sig.level = sig.level)
  lvls <- rownames(pairs$terms[[1L]]$p)
  pairs$terms[[1L]]["estimate"] <- list(.matchEstimate(estimate, lvls))

  .compactLetters(pairs, decreasing = decreasing)
}




#' @rdname compactLetters
#' @export
compactLetters.matrix <- function(x,
                                  sig.level = 0.05,
                                  estimate = NULL,
                                  decreasing = TRUE,
                                  ...) {

  x <- .checkPairMatrix(x)

  m <- if (is.logical(x)) list(sig = x) else list(p = x)
  m["estimate"] <- list(.matchEstimate(estimate, rownames(x)))

  .compactLetters(
    list(
      terms = list(x = m),
      complete = TRUE,
      twoSided = TRUE,
      sig.level = if (is.logical(x)) NA_real_ else sig.level,
      criterion = if (is.logical(x)) "the given decisions",
      estimator = NULL,
      method.str = "\n  Pairwise comparisons \n"
    ),
    decreasing = decreasing
  )
}




#' @rdname compactLetters
#' @param legend logical; if `TRUE`, the meaning of the letters is printed as a
#'   footer, separated by a rule.
#' @export
print.compactLetters <- function(x, legend = TRUE, ...) {

  cat(attr(x, "method.str"))
  cat(gettextf("    compact letter display, at %s\n", .criterion(x)))

  for (nm in names(x)) {
    cat("\n$", nm, "\n", sep = "")

    tab <- x[[nm]]
    if (!is.null(tab$estimate)) {
      tab$estimate <- fm(tab$estimate, digits = 2L)
    }

    # left aligned letters, right aligned numbers
    tab$letters <- formatC(tab$letters, width = -max(nchar(tab$letters), 7L))
    names(tab)[names(tab) == "estimate" & !is.null(attr(x, "estimator"))] <-
      attr(x, "estimator")
    names(tab)[ncol(tab)] <- "letters"

    print.data.frame(tab, right = TRUE, ...)
  }

  if (legend) {
    cat("\n---\n")
    cat("Levels sharing a letter are not significantly different,",
        "which does not mean they are equal\n")
  }

  cat("\n")

  invisible(x)
}




# == internal helper functions ================================================


#' Build the compactLetters object from the output of a .pairs*() extractor
#'
#' @keywords internal
#' @noRd
.compactLetters <- function(pairs, decreasing) {

  checkFlag(decreasing)

  if (!pairs$complete) {
    stop("the object does not hold all pairwise comparisons", call. = FALSE)
  }

  if (!pairs$twoSided) {
    stop("the compact letter display is not defined for one-sided tests",
         call. = FALSE)
  }

  res <- lapply(pairs$terms, .letterTable, sig.level = pairs$sig.level,
                decreasing = decreasing)

  structure(
    res,
    sig.level = pairs$sig.level,
    criterion = pairs$criterion,
    estimator = pairs$estimator,
    method.str = pairs$method.str,
    class = "compactLetters"
  )
}




#' Letters of one term
#'
#' @keywords internal
#' @noRd
.letterTable <- function(m, sig.level, decreasing) {

  isSignif <- .isSignif(m, sig.level)

  nMissing <- sum(is.na(isSignif)) / 2
  if (nMissing > 0) {
    stop(gettextf(
      "%d of the pairwise comparisons are missing, the letters are not defined",
      as.integer(nMissing)), call. = FALSE)
  }

  # the letters are handed out along the sorted levels
  est <- m$estimate
  if (!is.null(est)) {
    ord <- order(est, decreasing = decreasing)
    isSignif <- isSignif[ord, ord, drop = FALSE]
    est <- est[ord]
  }

  sets <- .letterSets(isSignif)
  symbols <- .letterSymbols(ncol(sets))

  res <- data.frame(
    letters = apply(sets, 1L, function(i) paste(symbols[i], collapse = "")),
    row.names = rownames(isSignif)
  )

  if (!is.null(est)) {
    res <- cbind(estimate = as.numeric(est), res)
  }

  res
}




#' Insert-and-absorb algorithm with sweeping (Piepho, 2004)
#'
#' @param isSignif symmetric logical matrix without NAs, `FALSE` on the
#'   diagonal
#' @return logical matrix with one row per level and one column per letter.
#'   Two rows have a common `TRUE` exactly if the pair is not significant.
#'
#' @keywords internal
#' @noRd
.letterSets <- function(isSignif) {

  k <- nrow(isSignif)

  # start with one letter for all, and split every letter connecting a
  # significant pair into two, each lacking one of the levels
  sets <- matrix(TRUE, nrow = k, ncol = 1L)
  idx <- which(isSignif & upper.tri(isSignif), arr.ind = TRUE)

  for (r in seq_len(nrow(idx))) {

    i <- idx[r, 1L]
    j <- idx[r, 2L]

    hit <- sets[i, ] & sets[j, ]

    if (any(hit)) {
      withoutI <- withoutJ <- sets[, hit, drop = FALSE]
      withoutI[i, ] <- FALSE
      withoutJ[j, ] <- FALSE

      sets <- .absorb(cbind(sets[, !hit, drop = FALSE], withoutI, withoutJ))

      # the number of letters may double with every pair for contrived
      # patterns, far beyond what could be read
      if (ncol(sets) > 2000L) {
        stop("the pattern of significances needs too many letters",
             call. = FALSE)
      }
    }
  }

  sets <- .sweepLetters(sets)

  # letter a starts with the first level
  ord <- do.call(order, lapply(seq_len(k), function(i) !sets[i, ]))
  sets[, ord, drop = FALSE]
}




#' Remove letters whose levels are all contained in another letter
#'
#' @keywords internal
#' @noRd
.absorb <- function(sets) {

  sets <- sets[, !duplicated(sets, MARGIN = 2L), drop = FALSE]

  common <- crossprod(sets)
  size <- diag(common)

  # row s is contained in column t; without duplicates only once for s = t
  contained <- rowSums(common == size) > 1L

  sets[, !contained, drop = FALSE]
}




#' Remove whatever is not needed to connect the non-significant pairs
#'
#' @keywords internal
#' @noRd
.sweepLetters <- function(sets) {

  # number of letters shared by every pair, on the diagonal the number of
  # letters of a level: each must keep at least one
  shared <- tcrossprod(sets)

  # whole letters, small ones first
  for (s in order(colSums(sets))) {
    lv <- sets[, s]
    if (all(shared[lv, lv] > 1L)) {
      sets[, s] <- FALSE
      shared[lv, lv] <- shared[lv, lv] - 1L
    }
  }

  # a letter of a single level
  for (s in which(colSums(sets) > 0L)) {
    for (i in which(sets[, s])) {
      lv <- sets[, s]
      if (all(shared[i, lv] > 1L)) {
        shared[i, lv] <- shared[i, lv] - 1L
        shared[lv, i] <- shared[i, lv]
        sets[i, s] <- FALSE
      }
    }
  }

  sets[, colSums(sets) > 0L, drop = FALSE]
}




#' Symbols which remain distinguishable when pasted together
#'
#' .letterSeq() does not qualify, its "aa" would read as twice an "a".
#'
#' @keywords internal
#' @noRd
.letterSymbols <- function(n) {

  base <- c(letters, LETTERS)
  block <- (seq_len(n) - 1L) %/% length(base)

  paste0(base[(seq_len(n) - 1L) %% length(base) + 1L],
         ifelse(block > 0L, block, ""))
}




#' Bring the estimates in the order of the levels
#'
#' @keywords internal
#' @noRd
.matchEstimate <- function(estimate, lvls) {

  if (is.null(estimate)) {
    return(NULL)
  }

  nms <- names(estimate)
  estimate <- as.vector(estimate)

  if (!is.numeric(estimate) || length(estimate) != length(lvls) ||
      !all(is.finite(estimate))) {
    stop(gettextf("'estimate' must hold one finite number per level (%d)",
                  length(lvls)), call. = FALSE)
  }

  if (is.null(nms)) {
    return(estimate)
  }

  if (!setequal(nms, lvls)) {
    stop("the names of 'estimate' do not match the levels", call. = FALSE)
  }

  estimate[match(lvls, nms)]
}




#' Validate and complete a matrix of p-values or decisions
#'
#' @keywords internal
#' @noRd
.checkPairMatrix <- function(x) {

  if (!(is.logical(x) || is.numeric(x)) || nrow(x) != ncol(x) || nrow(x) < 2L) {
    stop("'x' must be a square matrix of p-values or logical values",
         call. = FALSE)
  }

  rn <- rownames(x)
  cn <- colnames(x)

  if (!is.null(rn) && !is.null(cn) && !identical(rn, cn)) {
    stop("the row and column names of 'x' differ", call. = FALSE)
  }

  lvls <- if (!is.null(rn)) rn else if (!is.null(cn)) cn else
    as.character(seq_len(nrow(x)))

  if (anyDuplicated(lvls)) {
    stop("the names of the levels in 'x' must be unique", call. = FALSE)
  }

  dimnames(x) <- list(lvls, lvls)
  diag(x) <- NA

  up <- upper.tri(x)
  lo <- lower.tri(x)

  if (all(is.na(x[up]))) {
    x[up] <- t(x)[up]
  } else if (all(is.na(x[lo]))) {
    x[lo] <- t(x)[lo]
  }

  if (!isSymmetric(x)) {
    stop("'x' must be symmetric", call. = FALSE)
  }

  if (is.numeric(x) && any(x < 0 | x > 1, na.rm = TRUE)) {
    stop("the p-values in 'x' must lie between 0 and 1", call. = FALSE)
  }

  x
}
