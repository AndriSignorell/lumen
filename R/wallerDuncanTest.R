
#' Waller-Duncan k-Ratio t Test Following Anova
#'
#' A Bayesian post hoc procedure for all pairwise comparisons of factor
#' level means. Instead of controlling a type I error rate, it minimises
#' the Bayes risk under additive linear loss, given the ratio of the
#' seriousness of type I to type II errors.
#'
#' @details
#' Waller and Duncan (1969) derive a critical value \eqn{t_B} that depends
#' on the k-ratio \eqn{K}, on the observed \eqn{F} statistic of the term, on
#' its degrees of freedom \eqn{q} and on the error degrees of freedom
#' \eqn{f}. Two means are declared different when their difference exceeds
#' the minimum significant difference
#' \deqn{MSD_{ij} = t_B \sqrt{MSE \left(\frac{1}{n_i} + \frac{1}{n_j}\right)}.}
#'
#' The dependence on \eqn{F} is what sets the procedure apart: a large
#' \eqn{F} is evidence that the means differ, and the test becomes more
#' liberal, approaching an unadjusted t test as \eqn{F \to \infty}; a small
#' \eqn{F} makes it conservative. No significance level is chosen. The
#' k-ratio takes its place, and the customary values 50, 100 and 500 behave
#' roughly like comparisonwise levels of 0.10, 0.05 and 0.01.
#'
#' \eqn{t_B} is the root of the Bayes rule equation of Waller and Duncan
#' (1969), in the integral form given by Waller and Kemp (1975). The two
#' integrals are evaluated numerically on a log scale, so that large error
#' degrees of freedom, as in claims or registry data, do not underflow.
#' For balanced designs the result agrees with SAS (`MEANS / WALLER`).
#'
#' One-way models may have any group sizes: the minimum significant
#' difference is then computed for every pair from its own group sizes. SAS
#' uses the harmonic mean of all group sizes instead, so its result differs
#' there.
#'
#' Models with several factors must be orthogonal: proportional cell
#' frequencies for every pair of factors in an additive model, equal counts
#' in all cells when the model contains interactions. Otherwise the
#' marginal means and the standard error above do not belong to the
#' adjusted comparisons, the minimum significant difference can be far too
#' small, and the function stops. In orthogonal designs \eqn{F} is the
#' statistic of the term as reported by [anova()]. Weighted fits are not
#' supported.
#'
#' The procedure is defined for main effects only. Interaction terms are
#' dropped from the default selection and rejected when requested in
#' `which`.
#'
#' The test yields decisions, not p-values or confidence intervals. Use
#' [signifDiff()] to list, per level, the levels from which it differs.
#'
#' @name wallerDuncanTest
#' @aliases wallerDuncanTest wallerDuncanTest.default wallerDuncanTest.formula wallerDuncanTest.aov print.WallerDuncanTest
#'
#' @inheritParams Formulas
#'
#' @param x either a fitted model object, usually an [aov()] fit, or a
#'   numeric response vector, in which case `g` must be given.
#' @param g the grouping variable, used when `x` is a response vector.
#' @param which a character vector listing the main-effect terms of the
#'   fitted model to be compared. Defaults to all main-effect factor terms.
#' @param kRatio the ratio of the seriousness of a type I error to that of a
#'   type II error, a single number greater than 1. Defaults to 100
#' @param digits the number of significant digits to print.
#' @param \dots further arguments, currently not used.
#'
#' @return An object of class `"WallerDuncanTest"`, a list with one data
#'   frame per term. Each holds one row per pair of levels, in the order of
#'   [postHocTest()], with the columns
#'   \item{level1, level2}{the two levels compared.}
#'   \item{diff}{the difference in the means, `level1` minus `level2`.}
#'   \item{msd}{the minimum significant difference for this pair.}
#'   \item{signif}{`TRUE` when `abs(diff) > msd`.}
#'   Each data frame carries the attributes `levels`, `means`, `n`,
#'   `statistic` (the \eqn{F} statistic of the term), `df` (\eqn{q} and
#'   \eqn{f}), `mse` and `tCrit` (\eqn{t_B}). The list carries `kRatio`,
#'   `orig.call` and `method.str`.
#'
#' @seealso [postHocTest()], [scheffeTest()], [signifDiff()]
#'
#' @references
#' Waller, R. A. and Duncan, D. B. (1969): A Bayes rule for the symmetric
#' multiple comparisons problem. *Journal of the American Statistical
#' Association*, 64, 1484--1503.
#'
#' Waller, R. A. and Kemp, K. E. (1975): Computations of Bayesian t-values
#' for multiple comparisons. *Journal of Statistical Computation and
#' Simulation*, 4, 169--171.
#'
#' Steel, R. G. D., Torrie, J. H. and Dickey, D. A. (1997): *Principles
#' and Procedures of Statistics, A Biometrical Approach*. McGraw-Hill.
#'
#' @examples
#' # red clover data, SAS/STAT User's Guide, PROC ANOVA, Example 2
#' clover <- data.frame(
#'   strain = factor(rep(c("3DOK1", "3DOK5", "3DOK4", "3DOK7", "3DOK13",
#'                         "COMPOS"), each = 5)),
#'   nitrogen = c(19.4, 32.6, 27.0, 32.1, 33.0,  17.7, 24.8, 27.9, 25.2, 24.3,
#'                17.0, 19.4,  9.1, 11.9, 15.8,  20.7, 21.0, 20.5, 18.8, 18.6,
#'                14.3, 14.4, 11.8, 11.6, 14.2,  17.3, 19.4, 19.1, 16.9, 20.8))
#'
#' r <- wallerDuncanTest(nitrogen ~ strain, data = clover)
#' r
#' ## critical t 1.919, MSD 4.167 (SAS: 1.91873, 4.1665)
#'
#' signifDiff(r, labels = "names")
#'
#' # a stricter k-ratio
#' wallerDuncanTest(nitrogen ~ strain, data = clover, kRatio = 500)
#'
#' # two-factor model, main effects only
#' wallerDuncanTest(aov(breaks ~ wool + tension, data = warpbreaks),
#'                  which = "tension")
#'
#' @rdname wallerDuncanTest
#' @family test.posthoc
#' @concept post-hoc
#' @concept parametric
#'
#' @export
wallerDuncanTest <- function(x, ...) {
  # also covers the default and formula methods, which fit their own model
  .stopIfWeighted(NULL, ...)
  UseMethod("wallerDuncanTest")
}




#' @rdname wallerDuncanTest
#' @export
wallerDuncanTest.default <- function(x, g = NULL, kRatio = 100, ...) {

  if (is.null(g))
    stop("'g' is missing: the default method needs a grouping vector")
  if (length(x) != length(g))
    stop("'x' and 'g' must have the same length")

  # factor(g): numeric group codes would enter the model as a covariate
  d <- data.frame(x = x, g = factor(g))

  wallerDuncanTest(x = aov(x ~ g, data = d), kRatio = kRatio, ...)
}




#' @rdname wallerDuncanTest
#' @export
wallerDuncanTest.formula <- function(formula, data, subset, na.action, ...) {

  # the model is fitted by a call evaluated in the caller's frame, as in
  # scheffeTest.formula(), so that 'subset' is evaluated in 'data'
  cl <- match.call(expand.dots = FALSE)
  cl <- cl[c(1L, match(c("formula", "data", "subset", "na.action"),
                       names(cl), 0L))]
  cl[[1L]] <- quote(stats::aov)

  wallerDuncanTest(eval(cl, parent.frame()), ...)
}




#' @rdname wallerDuncanTest
#' @export
wallerDuncanTest.aov <- function(x, which = NULL, kRatio = 100, ...) {

  if (length(kRatio) != 1L || !is.numeric(kRatio) || !is.finite(kRatio) ||
      kRatio <= 1)
    stop("'kRatio' must be a single number greater than 1")

  .stopIfCovariates(x)

  # the MSE below comes from unweighted residuals
  .stopIfWeighted(x)

  f <- x$df.residual
  if (f < 1L)
    stop("no residual degrees of freedom")

  MSE <- sum(x$residuals^2) / f
  if (!(MSE > 0))
    stop("the residual mean square is zero, the test is not defined")

  .stopIfNonorthogonal(x)

  mm <- model.tables(x, "means")
  if (is.null(mm$n))
    stop("no factors in the fitted model")

  tabs <- mm$tables[-1L]
  main <- names(tabs)[!grepl(":", names(tabs), fixed = TRUE)]

  if (is.null(which)) {
    which <- main
  } else {
    which <- as.character(which)
    inter <- grepl(":", which, fixed = TRUE)
    if (any(inter))
      stop(gettextf("the Waller-Duncan test is defined for main effects only, not for %s",
                    paste(sQuote(which[inter]), collapse = ", ")),
           domain = NA)
    bad <- which[!which %in% main]
    if (length(bad))
      stop(gettextf("'which' specified the non-factor term(s) %s",
                    paste(sQuote(bad), collapse = ", ")),
           domain = NA)
  }

  if (!length(which))
    stop("the model has no main-effect factor terms")

  aovTab <- anova(x)
  rownames(aovTab) <- trimws(rownames(aovTab))

  out <- setNames(vector("list", length(which)), which)

  for (nm in which) {

    tab <- tabs[[nm]]
    means <- as.vector(tab)
    nms <- names(tab)

    n <- mm$n[[nm]]
    if (length(n) < length(means))
      n <- rep.int(n, length(means))
    n <- as.vector(n)

    Fstat <- aovTab[nm, "F value"]
    q <- aovTab[nm, "Df"]

    tCrit <- .wallerT(kRatio = kRatio, q = q, f = f, Fstat = Fstat)

    # pairs in the order of postHocTest(): diff = mean(level1) - mean(level2)
    idx <- which(lower.tri(diag(length(means))), arr.ind = TRUE)
    i <- idx[, 1L]
    j <- idx[, 2L]

    diffs <- means[i] - means[j]
    msd <- tCrit * sqrt(MSE * (1 / n[i] + 1 / n[j]))

    # the levels are kept apart: a composite "A-B" label can be ambiguous
    # (levels "A-B", "C" vs. "A", "B-C") and is built for display only
    res <- data.frame(level1 = nms[i], level2 = nms[j],
                      diff = diffs, msd = msd, signif = abs(diffs) > msd)

    attr(res, "levels") <- nms
    attr(res, "means") <- setNames(means, nms)
    attr(res, "n") <- setNames(n, nms)
    attr(res, "statistic") <- c(F = Fstat)
    attr(res, "df") <- c(q = q, f = f)
    attr(res, "mse") <- MSE
    attr(res, "tCrit") <- tCrit

    out[[nm]] <- res
  }

  structure(
    out,
    class = "WallerDuncanTest",
    kRatio = kRatio,
    orig.call = x$call,
    method.str = gettextf(
      "\n  Posthoc multiple comparisons of means: Waller-Duncan k-ratio t test (k-ratio = %s)\n",
      format(kRatio))
  )
}




#' @rdname wallerDuncanTest
#' @export
print.WallerDuncanTest <- function(x, digits = getOption("digits", 3), ...) {

  cat(attr(x, "method.str"))

  origCall <- attr(x, "orig.call")
  if (!is.null(origCall)) {
    cat("\nFit: ", deparse(origCall, width.cutoff = 500L), "\n", sep = "")
  }

  for (nm in names(x)) {

    xi <- x[[nm]]
    df <- attr(xi, "df")

    cat("\n$", nm, "\n", sep = "")
    cat(gettextf("F = %s on %d and %d df, critical t = %s\n",
                 fm(attr(xi, "statistic"), digits = 2L),
                 as.integer(df[["q"]]), as.integer(df[["f"]]),
                 fm(attr(xi, "tCrit"), digits = 3L)))

    tab <- data.frame(diff = xi$diff, msd = xi$msd,
                      signif = ifelse(xi$signif, "*", ""))
    # duplicated display labels are possible, print.data.frame() does not
    # need unique row names when they are passed as a matrix
    tab <- as.matrix(format(tab, digits = digits))
    rownames(tab) <- paste(xi$level1, xi$level2, sep = "-")
    print(tab, quote = FALSE, right = TRUE, ...)
  }

  cat("\n---\n")
  cat("'*' the difference exceeds the minimum significant difference\n\n")

  invisible(x)
}




# == internal helper functions ================================================


# The procedure compares the marginal means of model.tables() with the
# standard error sqrt(MSE (1/n_i + 1/n_j)). Both are the right ones only if
# the factors are orthogonal: in an additive model, proportional cell
# frequencies for every pair of factors; with interaction terms, equal
# counts in every cell of the crossing of all factors. A one-way model
# always passes.
#
# The variables are taken from the "factors" attribute of the terms, not
# from the main-effect labels: in y ~ A + A:B, B appears in an interaction
# only. Character and logical predictors are categorical in the model
# matrix as well; numeric ones were rejected by .stopIfCovariates() before.
.stopIfNonorthogonal <- function(x) {

  tt <- terms(x)
  fct <- attr(tt, "factors")
  if (!length(fct))
    return(invisible(NULL))

  mf <- model.frame(x)
  vars <- rownames(fct)[rowSums(fct) > 0L]
  vars <- vars[vapply(vars, function(v) {
    z <- mf[[v]]
    is.factor(z) || is.character(z) || is.logical(z)
  }, NA)]

  if (length(vars) < 2L)
    return(invisible(NULL))

  ok <- if (any(attr(tt, "order") > 1L)) {
    tab <- table(mf[vars])
    all(tab == tab[1L])
  } else {
    all(utils::combn(vars, 2L, function(p) {
      tab <- table(mf[[p[1L]]], mf[[p[2L]]])
      expd <- outer(rowSums(tab), colSums(tab)) / sum(tab)
      isTRUE(all.equal(as.vector(tab), as.vector(expd)))
    }))
  }

  if (!ok)
    stop(paste("the Waller-Duncan test needs orthogonal factors: proportional",
               "cell frequencies in an additive model, equal cell counts with",
               "interactions. In this design the marginal means and their",
               "standard errors do not match the adjusted comparisons"),
         call. = FALSE)

  invisible(NULL)
}




# Bayesian critical t of Waller and Duncan (1969), in the integral form of
# Waller and Kemp (1975): t_B solves
#
#   K = int_1^Inf sqrt(x-1) g(x) h( t b(x)) dx /
#       int_1^Inf sqrt(x-1) g(x) h(-t b(x)) dx
#
# with g(x) = x^(-(q+3)/2) (f + qF/x)^(-(f+q-1)/2),
#      b(x) = sqrt((f+q)(x-1) / (fx + qF)),
#      h(z) = (nu + z^2)/(nu - 1) dt(z, nu) + z pt(z, nu),  nu = f + q,
# h(z) being E[(z - T)^+] for T ~ t_nu.
#
# The integrals are taken in y = log(x - 1) and scaled by the peak of the
# weight, and f^(-(f+q-1)/2) is dropped, as it cancels in the ratio. Without
# this, the weight underflows to zero for large f (agricolae::waller() fails
# from f of a few thousand on). The ratio rises from 1 at t = 0 to Inf, so
# the root exists and is unique for every K > 1.

.wallerT <- function(kRatio, q, f, Fstat) {

  if (!is.finite(Fstat) || Fstat < 0)
    return(NA_real_)

  nu <- f + q

  lw <- function(y) {
    x <- 1 + exp(y)
    1.5 * y - (q + 3) / 2 * log(x) - (f + q - 1) / 2 * log1p(q * Fstat / (f * x))
  }

  b <- function(y) {
    x <- 1 + exp(y)
    sqrt(nu * (x - 1) / (f * x + q * Fstat))
  }

  # the negative branch is written as the upper tail, which keeps it free of
  # cancellation for large |z|
  h <- function(z) {
    a <- abs(z)
    d <- (nu + a^2) / (nu - 1) * dt(a, nu)
    ifelse(z >= 0, d + a * pt(a, nu), d - a * pt(a, nu, lower.tail = FALSE))
  }

  # the weight is unimodal in y; integrate where it exceeds exp(-60) of its
  # peak, which also keeps integrate() from missing a narrow peak
  # the peak moves out with log(qF/f), the search interval with it
  ym <- optimize(lw, c(-50, 50 + log1p(q * Fstat / f)), maximum = TRUE)$maximum
  lw0 <- lw(ym)

  edge <- function(dir) {
    uniroot(function(y) lw(y) - lw0 + 60, sort(c(ym, ym + dir)),
            extendInt = if (dir > 0) "downX" else "upX")$root
  }
  lo <- edge(-1)
  hi <- edge(1)

  I <- function(s) {
    integrate(function(y) exp(lw(y) - lw0) * h(s * b(y)),
              lo, hi, rel.tol = 1e-10, subdivisions = 1000L)$value
  }

  uniroot(function(t) log(I(t)) - log(I(-t)) - log(kRatio),
          c(0, 5), extendInt = "upX", tol = 1e-10)$root
}
