
#' Significantly Different Levels per Group
#'
#' Extracts, for every factor level, the set of levels it differs
#' significantly from, based on the pairwise comparisons of a post hoc test.
#'
#' The result answers the question a reader of a post hoc table usually has:
#' not which of the pairs are significant, but which levels a given level is
#' distinguishable from, and in which direction.
#'
#' The labels are numbers by default. Letters are available, but carry the
#' opposite meaning of a compact letter display, where levels sharing a letter
#' are those that could *not* be distinguished; here a label marks a
#' significant difference.
#'
#' @param x an object of class `PostHocTest` as returned by
#'   [postHocTest()], of class `WallerDuncanTest` as returned by
#'   [wallerDuncanTest()], of class `rankTest` as returned by [dunnTest()],
#'   [conoverTest()], [nemenyiTest()] or [dscfTest()], or of class
#'   `pairwise.htest` as returned by [pairwise.t.test()] and friends
#' @param sig.level the significance level; defaults to `1 - conf.level` of
#'   the object, or to 0.05 where no confidence level is stored. Not used for
#'   `WallerDuncanTest` objects, whose decisions are fixed by the k-ratio
#' @param direction logical; if `TRUE`, a sign is appended to every
#'   label, giving the direction of the row level's mean (or mean rank)
#'   relative to the listed level. Requires the differences to be present in the object, which
#'   is not the case for the p-value branch, for `pairwise.htest`
#'   objects and for [dscfTest()].
#' @param labels either a keyword defining how the levels are abbreviated, one
#'   of `"numbers"` (the default), `"letters"`, `"LETTERS"`,
#'   `"abbreviate"` or `"names"`, or a character vector of labels
#'   with one entry per level
#' @param minlength the minimum length of the abbreviations, used for
#'   `labels = "abbreviate"` only
#' @param sep the separator between the labels
#' @param \dots further arguments, not used so far
#'
#' @return a list with one data frame per term, each holding the columns
#'   `label` (the label of the level itself) and `diff` (the labels
#'   of the levels it differs significantly from), with the levels as row
#'   names. The class is `"signifDiff"`, the significance level is kept
#'   in the attribute `sig.level`.
#'
#' @examples
#' r.aov <- aov(breaks ~ tension, data = warpbreaks)
#' res <- postHocTest(r.aov, method = "hsd")
#'
#' signifDiff(res)
#'
#' # stricter level, without recomputing the test
#' signifDiff(res, sig.level = 0.01)
#'
#' # readable labels instead of numbers
#' signifDiff(res, labels = "abbreviate", minlength = 4)
#'
#' # the p-value branch carries no differences, hence no signs
#' signifDiff(postHocTest(r.aov, method = "hsd", conf.level = NA))
#'
#' signifDiff(pairwise.t.test(warpbreaks$breaks, warpbreaks$tension))
#'
#' # Bayesian decisions of the Waller-Duncan test
#' signifDiff(wallerDuncanTest(r.aov))
#'
#' # rank based procedures
#' signifDiff(dunnTest(breaks ~ tension, data = warpbreaks))
#'
#' @seealso [compactLetters()] for the complementary display,
#'   [postHocTest()], [wallerDuncanTest()], [pairwise.t.test()]
#'
#' @family test.posthoc
#' @concept multiple-comparisons
#' @concept post-hoc
#'
#' @export
signifDiff <- function(x, ...) {
  UseMethod("signifDiff")
}




#' @rdname signifDiff
#' @export
signifDiff.PostHocTest <- function(x,
                                   sig.level = NULL,
                                   direction = TRUE,
                                   labels = "numbers",
                                   minlength = 3L,
                                   sep = ", ",
                                   ...) {

  .signifDiff(.pairsPostHoc(x, sig.level = sig.level),
              direction = direction, asked = !missing(direction),
              labels = labels, minlength = minlength, sep = sep)
}




#' @rdname signifDiff
#' @export
signifDiff.rankTest <- function(x,
                                sig.level = 0.05,
                                direction = TRUE,
                                labels = "numbers",
                                minlength = 3L,
                                sep = ", ",
                                ...) {

  .signifDiff(.pairsRankTest(x, sig.level = sig.level),
              direction = direction, asked = !missing(direction),
              labels = labels, minlength = minlength, sep = sep)
}




#' @rdname signifDiff
#' @export
signifDiff.pairwise.htest <- function(x,
                                      sig.level = 0.05,
                                      direction = FALSE,
                                      labels = "numbers",
                                      minlength = 3L,
                                      sep = ", ",
                                      ...) {

  .signifDiff(.pairsPairwiseHtest(x, sig.level = sig.level),
              direction = direction, asked = !missing(direction),
              labels = labels, minlength = minlength, sep = sep)
}




#' @rdname signifDiff
#' @export
signifDiff.WallerDuncanTest <- function(x,
                                        direction = TRUE,
                                        labels = "numbers",
                                        minlength = 3L,
                                        sep = ", ",
                                        ...) {

  .signifDiff(.pairsWallerDuncan(x),
              direction = direction, asked = !missing(direction),
              labels = labels, minlength = minlength, sep = sep)
}




#' @rdname signifDiff
#' @param legend logical; if `TRUE`, the meaning of the signs is printed
#'   as a footer, separated by a rule
#' @export
print.signifDiff <- function(x, legend = TRUE, ...) {

  cat(attr(x, "method.str"))

  cat(gettextf("    levels a level differs from, at %s\n", .criterion(x)))

  for (nm in names(x)) {
    cat("\n$", nm, "\n", sep = "")
    print.data.frame(x[[nm]], right = FALSE, ...)
  }

  # constant over all terms, hence printed once, as the significance codes are
  if (legend && isTRUE(attr(x, "signed"))) {
    cat("\n---\n")
    cat(gettextf("Sign codes:  '+' %s of the row level is higher than the listed one, '-' lower\n",
                 attr(x, "estimator")))
  }

  cat("\n")

  invisible(x)
}




# == internal helper functions ================================================


#' Build the signifDiff object from the output of a .pairs*() extractor
#'
#' @param asked was `direction` given by the user? Only then is it worth a
#'   warning that the object holds no differences.
#'
#' @keywords internal
#' @noRd
.signifDiff <- function(pairs, direction, asked, labels, minlength, sep) {

  if (asked && isTRUE(direction) &&
      any(vapply(pairs$terms, function(m) is.null(m$d), NA))) {
    warning("the object holds no differences, the direction is dropped",
            call. = FALSE)
  }

  res <- lapply(pairs$terms, .diffTable, sig.level = pairs$sig.level,
                direction = direction, labels = labels,
                minlength = minlength, sep = sep)

  structure(
    res,
    sig.level = pairs$sig.level,
    criterion = pairs$criterion,
    estimator = pairs$estimator,
    signed = isTRUE(attr(res[[1L]], "signed")),
    method.str = pairs$method.str,
    class = "signifDiff"
  )
}




#' Turn the pairwise matrices into the level-wise listing
#'
#' @keywords internal
#' @noRd
.diffTable <- function(m, sig.level, direction, labels, minlength, sep) {

  isSignif <- .isSignif(m, sig.level)
  isSignif[is.na(isSignif)] <- FALSE

  lvls <- rownames(isSignif)

  lab <- .makeLabels(lvls, labels = labels, minlength = minlength)

  diag(isSignif) <- FALSE

  signed <- isTRUE(direction) && !is.null(m$d)

  cells <- if (signed) {
    matrix(
      paste0(rep(lab, each = length(lab)), ifelse(m$d > 0, "+", "-")),
      nrow = length(lab)
    )
  } else {
    matrix(rep(lab, each = length(lab)), nrow = length(lab))
  }

  res <- data.frame(
    label = lab,
    diff = vapply(
      seq_along(lvls),
      function(i) paste(cells[i, isSignif[i, ]], collapse = sep),
      ""
    ),
    row.names = lvls,
    stringsAsFactors = FALSE
  )

  attr(res, "signed") <- signed

  res
}




#' @keywords internal
#' @noRd
.makeLabels <- function(lvls, labels, minlength = 3L) {

  k <- length(lvls)

  if (length(labels) > 1L) {

    if (length(labels) != k) {
      stop(gettextf("'labels' must have one entry per level (%d)", k),
           call. = FALSE)
    }

    return(as.character(labels))
  }

  labels <- match.arg(
    labels,
    c("numbers", "letters", "LETTERS", "abbreviate", "names")
  )

  switch(
    labels,
    numbers = as.character(seq_len(k)),
    letters = .letterSeq(k, letters),
    LETTERS = .letterSeq(k, LETTERS),
    abbreviate = unname(abbreviate(lvls, minlength = minlength)),
    names = lvls
  )
}




#' Label sequence carrying on with aa, ab, ... beyond the alphabet
#'
#' @keywords internal
#' @noRd
.letterSeq <- function(k, alphabet = letters) {

  n <- length(alphabet)

  if (k <= n) {
    return(alphabet[seq_len(k)])
  }

  # bijective base-n numbering, as spreadsheet columns: after z come aa..zz,
  # then aaa. Pasting the alphabet onto the previous block only would
  # restart at aa after zz
  res <- alphabet
  block <- alphabet

  while (length(res) < k) {
    block <- paste0(rep(block, each = n), alphabet)
    res <- c(res, block)
  }

  res[seq_len(k)]
}
