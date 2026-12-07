# Extractors shared by signifDiff() and compactLetters(). Each turns a result
# object into a list with
#   terms       one element per term: a list with the symmetric matrix of
#               p-values 'p' or of decisions 'sig', the antisymmetric matrix
#               of differences 'd' (or NULL) and the named location estimates
#               'estimate' (or NULL)
#   complete    does the object hold all pairwise comparisons?
#   twoSided    are the comparisons two-sided?
#   sig.level, criterion, estimator, method.str


#' @keywords internal
#' @noRd
.pairsPostHoc <- function(x, sig.level = NULL) {

  conf.level <- attr(x, "conf.level")

  if (is.null(sig.level)) {
    sig.level <- if (is.null(conf.level) || is.na(conf.level)) {
      0.05
    } else {
      1 - conf.level
    }
  }

  # the shape is known from the object: postHocTest() stores conf.level = NA
  # exactly for the p-value triangle. Guessing it from the column names
  # would mistake a triangle with a level called "p.value" for the interval
  # branch
  shape <- if (isTRUE(is.na(conf.level))) "triangle" else "interval"

  # parallel to the terms, by position: the formula methods rename the terms
  est <- attr(x, "estimates")

  terms <- lapply(seq_along(x), function(i) {
    m <- .pairMatrices(x[[i]], shape = shape, lvls = names(est[[i]]))
    m["estimate"] <- list(est[[i]])
    m
  })
  names(terms) <- names(x)

  list(
    terms = terms,
    # the triangle has been checked, pair labels alone do not tell whether
    # further levels were left out
    complete = !is.null(est) || shape == "triangle",
    twoSided = TRUE,
    sig.level = sig.level,
    criterion = NULL,
    estimator = "mean",
    method.str = attr(x, "method.str")
  )
}




#' @keywords internal
#' @noRd
.pairsRankTest <- function(x, sig.level) {

  est <- attr(x, "estimates")

  # steelTest() compares with a control only
  if (is.null(est)) {
    stop("the object does not hold all pairwise comparisons", call. = FALSE)
  }

  p <- x$pmat
  attr(p, "lbl") <- NULL
  diag(p) <- NA

  # medians need not point in the direction of the pairwise rank statistics
  d <- if (identical(attr(x, "estimator"), "mean rank")) outer(est, est, "-")

  terms <- list(list(p = p, d = d, estimate = est))
  names(terms) <- attr(x, "data.name")

  list(
    terms = terms,
    complete = TRUE,
    # nemenyiTest() and dscfTest() know no alternative
    twoSided = is.null(attr(x, "alternative")) ||
      attr(x, "alternative") == "two.sided",
    sig.level = sig.level,
    criterion = NULL,
    estimator = attr(x, "estimator"),
    method.str = gettextf("\n  %s \n", attr(x, "main"))
  )
}




#' @keywords internal
#' @noRd
.pairsPairwiseHtest <- function(x, sig.level) {

  terms <- list(.pairMatrices(x$p.value, shape = "triangle"))
  names(terms) <- x$data.name

  list(
    terms = terms,
    complete = TRUE,
    # the alternative is not stored
    twoSided = TRUE,
    sig.level = sig.level,
    criterion = NULL,
    estimator = NULL,
    method.str = gettextf("\n  Pairwise comparisons : %s \n", x$method)
  )
}




#' @keywords internal
#' @noRd
.pairsWallerDuncan <- function(x) {

  terms <- lapply(unclass(x), function(z) {

    lvls <- attr(z, "levels")
    k <- length(lvls)

    empty <- matrix(NA, nrow = k, ncol = k, dimnames = list(lvls, lvls))

    # positions from the stored levels, not from the row order
    idx <- cbind(match(z$level1, lvls), match(z$level2, lvls))
    rev <- idx[, c(2L, 1L), drop = FALSE]

    sig <- empty
    sig[idx] <- z$signif
    sig[rev] <- z$signif

    d <- empty
    d[idx] <- z$diff
    d[rev] <- -z$diff

    list(sig = sig, d = d, estimate = attr(z, "means"))
  })

  list(
    terms = setNames(terms, names(x)),
    complete = TRUE,
    twoSided = TRUE,
    sig.level = NA_real_,
    criterion = gettextf("k-ratio = %s", format(attr(x, "kRatio"))),
    estimator = "mean",
    method.str = attr(x, "method.str")
  )
}




#' Matrix of the decisions of one term, NA where there is none
#'
#' @keywords internal
#' @noRd
.isSignif <- function(m, sig.level) {

  # procedures without p-values hand in their decisions as 'sig'
  res <- if (is.null(m$sig)) m$p < sig.level else m$sig
  diag(res) <- FALSE

  res
}




#' The criterion of the decisions, for printing
#'
#' A Bayesian procedure has no significance level, it names its criterion.
#'
#' @keywords internal
#' @noRd
.criterion <- function(x) {

  crit <- attr(x, "criterion")

  if (is.null(crit)) paste("sig.level =", format(attr(x, "sig.level"))) else crit
}




#' Symmetric matrices of the pairwise p-values and differences
#'
#' Copes with the two shapes a post hoc result comes in: the four column array
#' of the confidence interval branch, and the truncated triangular matrix of
#' the p-value branch, which pairwise.htest objects share. The differences are
#' available in the first case only, then `d[i, j]` is the mean of level
#' `i` minus the mean of level `j`. The caller states the shape: inferring
#' it from the column names fails for a level called "p.value".
#'
#' @keywords internal
#' @noRd
.pairMatrices <- function(z, shape = c("interval", "triangle"), lvls = NULL) {

  shape <- match.arg(shape)

  if (shape == "interval") {

    if (is.null(lvls)) {
      lvls <- .deduceLevels(rownames(z))
    }

    k <- length(lvls)

    if (k * (k - 1) / 2 != nrow(z)) {
      stop("the number of comparisons does not match the number of levels",
           call. = FALSE)
    }

    empty <- matrix(NA_real_, nrow = k, ncol = k, dimnames = list(lvls, lvls))

    # the pairs are stored in the column-wise order of lower.tri(), so the
    # index pairs can be reconstructed without parsing any row name
    idx <- which(lower.tri(empty), arr.ind = TRUE)
    rev <- idx[, c(2L, 1L), drop = FALSE]

    p <- empty
    p[idx] <- z[, "p.value"]
    p[rev] <- z[, "p.value"]

    d <- empty
    d[idx] <- z[, "diff"]
    d[rev] <- -z[, "diff"]

    return(list(p = p, d = d))
  }

  # truncated triangle: rows hold the levels 2..k, columns the levels 1..k-1
  z <- as.matrix(z)
  k <- nrow(z) + 1L

  # user contrasts in scheffeTest(conf.level = NA) also come as a matrix
  if (ncol(z) != k - 1L || !identical(rownames(z)[-(k - 1L)], colnames(z)[-1L])) {
    stop("the object does not hold all pairwise comparisons", call. = FALSE)
  }

  lvls <- if (is.null(colnames(z))) {
    as.character(seq_len(k))
  } else {
    c(colnames(z), rownames(z)[k - 1L])
  }

  p <- matrix(NA_real_, nrow = k, ncol = k, dimnames = list(lvls, lvls))

  p[2L:k, 1L:(k - 1L)] <- z

  # the branch stores the lower triangle, mirror it
  p[upper.tri(p)] <- t(p)[upper.tri(p)]

  list(p = p, d = NULL)
}




#' Recover the level names from the pair labels
#'
#' Fallback for objects carrying no estimates, and thus no levels. Exploits the order in
#' which the pairs were built: the second parts run level 1 (k-1 times),
#' level 2 (k-2 times) and so on, the last first part is the final level.
#' Fails on level names containing the separator. The labels are rebuilt from
#' the result and compared, as a set of user contrasts may have the right
#' number of rows without being all pairs, or be in another order.
#'
#' @keywords internal
#' @noRd
.deduceLevels <- function(nms) {

  parts <- strsplit(nms, "-", fixed = TRUE)

  if (any(lengths(parts) != 2L)) {
    stop("the level names cannot be recovered from the pair labels, ",
         "recompute the test with the current version of postHocTest()",
         call. = FALSE)
  }

  first <- vapply(parts, `[`, "", 1L)
  second <- vapply(parts, `[`, "", 2L)

  lvls <- c(unique(second), first[length(first)])

  rebuilt <- outer(lvls, lvls, paste, sep = "-")
  if (!identical(rebuilt[lower.tri(rebuilt)], as.vector(nms))) {
    stop("the object does not hold all pairwise comparisons", call. = FALSE)
  }

  lvls
}
