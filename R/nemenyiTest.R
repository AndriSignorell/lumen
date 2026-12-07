
#' Nemenyi Test for Nonparametric All-Pairs Rank Comparisons
#'
#' A nonparametric post hoc test for multiple pairwise comparisons following
#' a significant Kruskal-Wallis test, based on differences in mean ranks.
#'
#' Performs Nemenyi's multiple comparison procedure for independent samples.
#' The test compares all pairs of groups using rank differences and controls
#' the family-wise error rate through the studentized range distribution
#' (Tukey-type approximation) or an asymptotic chi-squared approximation.
#'
#' Nemenyi's test is commonly used as a post hoc procedure after a significant
#' [kruskal.test()] when all pairwise comparisons between groups are
#' of interest. Unlike [dunnTest()] and
#' [conoverTest()], no additional p-value adjustment is applied,
#' since multiplicity control is built into the test statistic.
#'
#' If `x` is a list, its elements are taken as the samples to be compared,
#' and hence have to be numeric data vectors. In this case, `g` is
#' ignored and one can simply use `nemenyiTest(x)`.
#'
#' Otherwise, `x` must be a numeric vector and `g` a grouping factor
#' (or vector coercible to a factor) of the same length.
#'
#' @name nemenyiTest
#' @aliases nemenyiTest nemenyiTest.default nemenyiTest.formula
#'
#' @param x a numeric vector of data values, or a list of numeric data vectors.
#' @param g a grouping factor corresponding to `x`. Ignored if
#'   `x` is a list.
#' @param dist character string specifying the reference distribution used for
#'   the test statistic. One of `"tukey"` (default) or `"chisq"`.
#' @param output character string specifying the output format. One of
#'   `"list"` (default) or `"matrix"`.
#' @param sig.level the significance level used to compile the groups flagged
#'   as significantly different in the label attribute of the p-value
#'   matrix (default is `0.05`).
#' @param formula a formula of the form `response ~ group`.
#' @param data an optional data frame containing the variables in
#'   `formula`.
#' @param subset an optional expression specifying a subset of observations,
#'   evaluated in `data` (`subset = Month != 5`), as in [kruskal.test()].
#' @param na.action a function indicating how missing values are handled.
#'   Defaults to [na.pass()]: the missing values reach the default method,
#'   which drops every observation with a missing value or a missing
#'   group, as [kruskal.test()] does.
#' @param \dots further arguments passed to methods.
#'
#' @return An object of class `"rankTest"` containing:
#' \describe{
#'   \item{res}{pairwise comparison results, either as a list or matrix}
#'   \item{pmat}{symmetric matrix of adjusted p-values}
#' }
#'
#' Additional information is stored in attributes:
#' `method`, `output`, `main`, and `data.name`.
#'
#' @seealso
#' [kruskal.test()]
#'
#' @references
#' Nemenyi, P. B. (1963).
#' *Distribution-Free Multiple Comparisons*.
#' PhD thesis, Princeton University.
#'
#' Hollander, M., Wolfe, D. A. and Chicken, E. (2014).
#' *Nonparametric Statistical Methods*.
#' 3rd ed. Wiley.
#'
#' @examples
#' ## Hollander & Wolfe example
#' x <- c(2.9, 3.0, 2.5, 2.6, 3.2)
#' y <- c(3.8, 2.7, 4.0, 2.4)
#' z <- c(2.8, 3.4, 3.7, 2.2, 2.0)
#'
#' nemenyiTest(list(x, y, z))
#'
#' x <- c(x, y, z)
#' g <- factor(rep(1:3, c(5, 4, 5)))
#'
#' nemenyiTest(x, g)
#'
#' ## Formula interface
#' nemenyiTest(Ozone ~ factor(Month), data = airquality)
#'
#' @rdname nemenyiTest
#' @family test.posthoc
#' @concept post-hoc
#' @concept nonparametric
#'
#' @export
nemenyiTest <- function(x, ...)
  UseMethod("nemenyiTest")


# ======================================================================
# Formula method
# ======================================================================

#' @rdname nemenyiTest
#' @export
nemenyiTest.formula <- function(formula, data, subset, na.action = na.pass,
                                ...) {
  
  # formula, data and subset are forwarded unevaluated, so that 'subset' is
  # evaluated in 'data' as in kruskal.test(); y ~ a:b compares the cells
  pf <- resolveFormulaFromCall(allowed   = "n-sample-independent",
                               na.action = na.action)
  
  y <- nemenyiTest(
    x = pf$x,
    g = pf$group,
    ...
  )
  
  # an attribute, as set by the default method: y$data.name added a list
  # element next to the attribute, which kept its "x and g"
  attr(y, "data.name") <- pf$dataName
  
  y
  
}


#' @rdname nemenyiTest
#' @export
nemenyiTest.default <- function(
    x,
    g,
    dist = c("tukey", "chisq"),
    output = c("list", "matrix"),
    sig.level = 0.05,
    ...
) {
  
  output <- match.arg(output)
  dist   <- match.arg(dist)
  
  gd <- resolveGroups(x, g)
  
  x <- gd$x
  g <- gd$groups
  
  N   <- gd$n
  nms <- gd$groupNames
  # coerce to plain numeric vector to avoid table dimname artefacts in outer()
  n   <- as.numeric(gd$groupSizes)
  names(n) <- nms
  
  rnk  <- rank(x)
  mrnk <- tapply(rnk, g, mean)
  
  tau <- table(rnk[allDuplicated(rnk)])
  
  tiesadj <- min(1, 1 - sum(tau^3 - tau) / (N^3 - N))
  
  mrnkdiff <- outer(mrnk, mrnk, "-")
  
  if (dist == "chisq") {
    
    chi <- mrnkdiff^2 /
      ((N * (N + 1) / 12) * outer(1 / n, 1 / n, "+"))
    
    pvals <- pchisq(tiesadj * chi, df = length(n) - 1,
                    lower.tail = FALSE)
    
  } else {
    
    z <- abs(mrnkdiff) / sqrt(
      (N * (N + 1) / 12) * outer(1 / n, 1 / n, "+"))
    
    pvals <- ptukey(z * sqrt(2), nmeans = length(n),
                    df = Inf, lower.tail = FALSE)
  }
  
  keep      <- lower.tri(pvals)
  pvals_vec <- pvals[keep]
  
  # --- p-value matrix ----------------------------------------------------
  
  pmat <- matrix(
    NA_real_,
    nrow = length(nms),
    ncol = length(nms),
    dimnames = list(nms, nms)
  )
  
  pmat[lower.tri(pmat)] <- pvals_vec
  
  pmatxt <- pmat
  pmatxt[upper.tri(pmatxt)] <- t(pmatxt)[upper.tri(pmatxt)]
  diag(pmatxt) <- 1
  
  attr(pmatxt, "lbl") <- apply(
    pmatxt,
    1,
    function(x)
      paste(rownames(pmatxt)[!is.na(x) & x < sig.level], collapse = ",")
  )
  
  # --- output ------------------------------------------------------------
  
  out <- list()
  
  if (output == "list") {
    
    dnames <- list(
      NULL,
      c("diff", "p.value")
    )
    
    if (!is.null(nms)) {
      dnames[[1L]] <- outer(nms, nms, paste, sep = "-")[keep]
    }
    
    out$res <- array(
      c(mrnkdiff[keep], pvals_vec),
      c(length(mrnkdiff[keep]), 2L),
      dnames
    )
    
  } else {
    out$res <- pmat[-1, -ncol(pmat), drop = FALSE]
  }
  
  out$pmat <- pmatxt
  
  class(out) <- "rankTest"
  
  attr(out, "main")      <- gettextf(
    "Nemenyi's test of multiple comparisons for independent samples (%s)",
    dist
  )
  attr(out, "method")    <- "none"
  attr(out, "output")    <- output
  attr(out, "estimates") <- setNames(as.numeric(mrnk), names(mrnk))
  attr(out, "estimator") <- "mean rank"
  attr(out, "data.name") <- gd$dataName
  
  out
  
}

