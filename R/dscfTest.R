
#' Dwass-Steel-Critchlow-Fligner Test for Nonparametric All-Pairs Group Comparisons
#'
#' Performs the Dwass-Steel-Critchlow-Fligner (DSCF) all-pairs
#' multiple-comparison procedure for independent samples.
#'
#' The DSCF test is a nonparametric all-pairs comparison procedure based
#' on pairwise Wilcoxon rank-sum statistics and provides strong control
#' of the family-wise error rate. It may be viewed as a nonparametric
#' analogue of Tukey's all-pairs procedure and is generally more
#' powerful than the classical Nemenyi test.
#'
#' For each pair of groups, observations are ranked jointly within the
#' two groups being compared, yielding a pairwise Mann-Whitney statistic.
#' Test statistics are transformed according to the
#' Dwass-Steel-Critchlow-Fligner procedure and evaluated using the
#' studentized range distribution.
#'
#' If `x` is a list, its elements are taken as the samples to be
#' compared and hence have to be numeric data vectors. In this case,
#' `g` is ignored and one can simply use `dscfTest(x)`.
#'
#' Otherwise, `x` must be a numeric vector and `g` a grouping
#' factor (or vector coercible to a factor) of the same length.
#'
#' @name dscfTest
#' @aliases dscfTest dscfTest.default dscfTest.formula
#'
#' @param x a numeric vector of observations, or a list of numeric
#'   vectors.
#' @param g a grouping factor corresponding to `x`. Ignored if
#'   `x` is a list.
#' @param output character string specifying the output format. One of
#'   `"list"` (default) or `"matrix"`.
#' @param sig.level the significance level used to compile the groups flagged
#'   as significantly different in the label attribute of the p-value
#'   matrix (default is `0.05`)
#' @param formula a formula of the form `response ~ group`.
#' @param data an optional data frame containing the variables in
#'   `formula`.
#' @param subset an optional expression specifying a subset of
#'   observations, evaluated in `data` (`subset = Month != 5`), as in
#'   [kruskal.test()].
#' @param na.action a function indicating how missing values are handled.
#'   Defaults to [na.pass()]: the missing values reach the default method,
#'   which drops every observation with a missing value or a missing
#'   group, as [kruskal.test()] does.
#' @param \dots further arguments passed to methods.
#'
#' @return An object of class `"rankTest"` containing:
#'   \item{res}{
#'     comparison results. For `output="list"` a matrix with
#'     columns `z` and `p.value`; for
#'     `output="matrix"` a symmetric matrix of adjusted p-values
#'     with diagonal 1.
#'   }
#'   \item{pmat}{
#'     symmetric matrix of adjusted p-values with diagonal 1.
#'   }
#'
#' Additional information is stored in attributes:
#' `method`, `output`, `main`, and
#' `data.name`.
#'
#' @details
#' The DSCF procedure performs all pairwise comparisons using
#' pair-specific rankings. For each pair of groups, a Mann-Whitney-type
#' statistic is computed and standardized using a tie-corrected variance
#' estimate. Adjusted p-values are obtained from the studentized range
#' distribution and control the family-wise error rate across all
#' pairwise comparisons.
#'
#' The implementation reproduces the procedure described by
#' Dwass (1960), Steel (1960), Critchlow and Fligner (1991), and is
#' equivalent to the implementation in
#' `PMCMRplus::dscfAllPairsTest()`.
#'
#' @references
#'
#' Dwass, M. (1960).
#' Some k-sample rank-order tests.
#' In: *Contributions to Probability and Statistics*,
#' Stanford University Press, 198--202.
#'
#' Steel, R. G. D. (1960).
#' A rank sum test for comparing all pairs of treatments.
#' *Technometrics*, **2**, 197--207.
#'
#' Critchlow, D. E., & Fligner, M. A. (1991).
#' On distribution-free multiple comparisons in the one-way analysis of
#' variance.
#' *Communications in Statistics - Theory and Methods*,
#' **20**, 127--139.
#'
#' @seealso
#' [kruskal.test()]
#'
#' @examples
#' ## Hollander & Wolfe style example
#' x <- c(2.9, 3.0, 2.5, 2.6, 3.2)
#' y <- c(3.8, 2.7, 4.0, 2.4)
#' z <- c(2.8, 3.4, 3.7, 2.2, 2.0)
#'
#' dscfTest(list(x, y, z))
#'
#' x <- c(x, y, z)
#' g <- factor(rep(1:3, c(5, 4, 5)))
#'
#' dscfTest(x, g)
#'
#' ## Matrix output
#' dscfTest(x, g, output = "matrix")
#'
#' ## Formula interface
#' dscfTest(Ozone ~ factor(Month), data = airquality)
#'
#' @family test.posthoc
#' @concept multiple-comparisons
#' @concept nonparametric
#' @concept hypothesis-testing
#'
#' @export
dscfTest <- function(x, ...)
  UseMethod("dscfTest")


# ======================================================================
# Formula method
# ======================================================================

#' @rdname dscfTest
#' @export
dscfTest.formula <- function(
    formula,
    data,
    subset,
    na.action = na.pass,
    ...
) {
  
  # formula, data and subset are forwarded unevaluated, so that 'subset' is
  # evaluated in 'data' as in kruskal.test(); y ~ a:b compares the cells
  # (the former check for a single term label rejected it)
  pf <- resolveFormulaFromCall(
    allowed   = "n-sample-independent",
    na.action = na.action
  )
  
  out <- dscfTest(
    x = pf$x,
    g = pf$group,
    ...
  )
  
  # an attribute, as set by the default method and by dunnTest /
  # conoverTest: out$data.name added a list element next to the attribute,
  # which kept its "x and g"
  attr(out, "data.name") <- pf$dataName
  
  out
}


#' @rdname dscfTest
#' @export
dscfTest.default <- function(
    x,
    g,
    output = c(
      "list",
      "matrix"
    ),
    sig.level = 0.05,
    ...
) {
  
  output <- match.arg(output)
  
  DG <- resolveGroups(x, g)
  
  x  <- DG$x
  g  <- DG$groups
  
  gn <- DG$groupNames
  k  <- DG$k
  
  comb  <- utils::combn(seq_len(k), 2L)
  npair <- ncol(comb)
  
  z    <- numeric(npair)
  pval <- numeric(npair)
  lbl  <- character(npair)
  
  for (ii in seq_len(npair)) {
    
    i <- comb[1L, ii]
    j <- comb[2L, ii]
    
    xi <- x[g == gn[i]]
    xj <- x[g == gn[j]]
    
    ni <- length(xi)
    nj <- length(xj)
    
    xx <- c(xi, xj)
    
    r <- rank(xx, ties.method = "average")
    
    Ri <- sum(r[seq_len(ni)])
    Rj <- sum(r[ni + seq_len(nj)])
    
    U <- c(
      ni * nj + ni * (ni + 1L) / 2 - Ri,
      ni * nj + nj * (nj + 1L) / 2 - Rj
    )
    
    Umn <- min(U)
    S   <- ni + nj
    
    tt <- table(r)
    C  <- sum((tt^3 - tt) / 12)
    
    VAR <-
      (ni * nj / (S * (S - 1L))) *
      ((S^3 - S) / 12 - C)
    
    if (VAR <= 0) {
      z[ii]    <- 0
      pval[ii] <- 1
    } else {
      z[ii] <-
        sqrt(2) *
        (Umn - ni * nj / 2) /
        sqrt(VAR)
      
      pval[ii] <-
        ptukey(
          abs(z[ii]),
          nmeans = k,
          df     = Inf,
          lower.tail = FALSE
        )
    }
    
    lbl[ii] <- paste(gn[i], gn[j], sep = "-")
  }
  
  # --- result table -------------------------------------------------------
  
  res.mat <- cbind(z = z, p.value = pval)
  rownames(res.mat) <- lbl
  
  # --- p-value matrix -----------------------------------------------------
  
  pmat <- matrix(
    NA_real_,
    nrow = k,
    ncol = k,
    dimnames = list(gn, gn)
  )
  
  pmat[lower.tri(pmat)] <- pval
  
  pmatxt <- pmat
  pmatxt[upper.tri(pmatxt)] <- t(pmatxt)[upper.tri(pmatxt)]
  diag(pmatxt) <- 1
  
  attr(pmatxt, "lbl") <- apply(
    pmatxt,
    1,
    function(z)
      paste(rownames(pmatxt)[!is.na(z) & z < sig.level], collapse = ",")
  )
  
  # --- output -------------------------------------------------------------
  
  out <- list()
  
  if (output == "list") {
    out$res <- res.mat
  } else {
    # matrix output: return the full symmetric p-value matrix (diagonal = 1)
    out$res <- pmatxt
  }
  
  out$pmat <- pmatxt
  
  class(out) <- "rankTest"
  
  attr(out, "main")      <- "Steel-Dwass-Critchlow-Fligner all-pairs test"
  attr(out, "method")    <- "Dwass-Steel-Critchlow-Fligner"
  attr(out, "output")    <- output
  # the rankings are pair-specific, there are no common mean ranks
  attr(out, "estimates") <- vapply(split(x, factor(g, levels = gn)), median, 0)
  attr(out, "estimator") <- "median"
  attr(out, "data.name") <- DG$dataName
  
  out
}

