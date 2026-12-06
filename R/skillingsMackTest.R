
#' Skillings-Mack Test for Block Designs with Missing Values
#'
#' A Friedman-type rank test for differences between treatments in a block
#' design with an arbitrary pattern of missing observations, missing by
#' design (incomplete block designs) or completely at random. A general
#' missing-at-random mechanism does not guarantee the exchangeability within
#' blocks that the test relies on.
#'
#' @details
#' Within every block the observed values are ranked, using midranks for
#' ties, and the missing cells receive the average rank \eqn{(k_i + 1)/2} of
#' the block, \eqn{k_i} being its number of observations. The centred ranks
#' are weighted by \eqn{\sqrt{12/(k_i + 1)}}, so that blocks with more
#' observations, which carry more information, count more. Summing over the
#' blocks gives an adjusted rank sum \eqn{A_j} per treatment, and the
#' statistic is the quadratic form
#' \deqn{T = A^\top \Sigma^- A,}
#' with \eqn{\Sigma^-} a generalised inverse of the null covariance matrix
#' of \eqn{A}. Under the null hypothesis of no treatment effect, \eqn{T} is
#' asymptotically chi-squared distributed with degrees of freedom equal to
#' the rank of \eqn{\Sigma}. This is \eqn{k - 1} when the groups are
#' connected through informative blocks, i.e. blocks whose observations are
#' not all tied. A completely tied block contributes nothing to
#' \eqn{\Sigma}, so if it is the only link between two sets of groups, the
#' rank drops although the design itself is connected.
#'
#' \eqn{\Sigma} is computed conditionally on the observed ranks, as the
#' permutation covariance within each block. Without ties this is exactly
#' the matrix of Skillings and Mack (1981); with ties it carries the usual
#' tie correction. The test therefore reproduces [friedman.test()],
#' including its tie correction, on complete data, and the test of Durbin
#' (1951) on balanced incomplete block designs.
#'
#' Blocks with fewer than two observations carry no information and are
#' dropped. Groups without any observation are dropped with a warning.
#' Replicated cells, i.e. more than one observation for a combination of
#' block and group, are not allowed.
#'
#' The chi-squared approximation can be poor in small designs and with many
#' ties. `method = "permutation"` then gives a Monte Carlo p-value from
#' `nPerm` independent within-block permutations, computed as
#' \eqn{(b + 1)/(n_{Perm} + 1)} with \eqn{b} the number of permuted
#' statistics at least as large as the observed one, so that it is never 0
#' (Phipson and Smyth, 2010). \eqn{\Sigma} does not depend on the
#' permutation, so every replicate costs one quadratic form.
#'
#' If `y` is a matrix, the blocks are taken from its rows and the groups
#' from its columns, as in [friedman.test()]; missing cells are `NA`.
#'
#' @name skillingsMackTest
#' @aliases skillingsMackTest skillingsMackTest.default skillingsMackTest.formula
#'
#' @param y either a numeric vector of data values, or a data matrix with
#'   the blocks in the rows and the groups in the columns.
#' @param groups a vector giving the group for the corresponding elements of
#'   `y` if this is a vector; ignored if `y` is a matrix. If not a factor
#'   object, it is coerced to one.
#' @param blocks a vector giving the block for the corresponding elements of
#'   `y` if this is a vector; ignored if `y` is a matrix. If not a factor
#'   object, it is coerced to one.
#' @param method the method for the p-value, either `"asymptotic"` (the
#'   default, chi-squared approximation) or `"permutation"` (Monte Carlo)
#' @param nPerm the number of permutations for `method = "permutation"`.
#'   Defaults to 10000
#' @param formula a formula of the form `y ~ groups | blocks`.
#' @param data an optional data frame containing the variables in
#'   `formula`.
#' @param subset an optional expression specifying a subset of observations,
#'   evaluated in `data`, as in [friedman.test()].
#' @param na.action a function which indicates what should happen when the
#'   data contain `NA`s. Defaults to [na.pass()], which keeps missing
#'   responses as missing cells.
#' @param \dots further arguments to be passed to or from methods.
#'
#' @return A list with class `"htest"` containing:
#' \item{statistic}{the Skillings-Mack statistic \eqn{T}.}
#' \item{parameter}{the degrees of freedom of the chi-squared
#'   approximation.}
#' \item{p.value}{the p-value of the test.}
#' \item{method}{the character string `"Skillings-Mack test"`, followed by
#'   the method of the p-value.}
#' \item{data.name}{a character string giving the names of the data.}
#'
#' @seealso [friedman.test()], [pageTest()], [cochranQTest()]
#'
#' @references
#' Skillings, J. H. and Mack, G. A. (1981): On the use of a Friedman-type
#' statistic in balanced and unbalanced block designs. *Technometrics*, 23,
#' 171--177.
#'
#' Durbin, J. (1951): Incomplete blocks in ranking experiments. *British
#' Journal of Statistical Psychology*, 4, 85--90.
#'
#' Phipson, B. and Smyth, G. K. (2010): Permutation p-values should never
#' be zero: calculating exact p-values when permutations are randomly
#' drawn. *Statistical Applications in Genetics and Molecular Biology*,
#' 9(1), Article 39.
#'
#' Chatfield, M. and Mander, A. (2009): The Skillings-Mack test (Friedman
#' test when there are missing data). *The Stata Journal*, 9, 299--305.
#'
#' @examples
#' # Skillings and Mack (1981), Table 1: four methods of assembling a
#' # product (columns), nine blocks (rows), four values missing
#' assembly <- matrix(c(
#'   3.2, 4.1, 3.8, 4.2,
#'   3.1, 3.9, 3.4, 4.0,
#'   4.3, 3.5, 4.6, 4.8,
#'   3.5, 3.6, 3.9, 4.0,
#'   3.6, 4.2, 3.7, 3.9,
#'   4.5, 4.7, 3.7,  NA,
#'    NA, 4.2, 3.4,  NA,
#'   4.3, 4.6, 4.4, 4.9,
#'   3.5,  NA, 3.7, 3.9),
#'   ncol = 4, byrow = TRUE, dimnames = list(NULL, LETTERS[1:4]))
#'
#' skillingsMackTest(assembly)
#'
#' # small design: Monte Carlo p-value
#' skillingsMackTest(assembly, method = "permutation")
#'
#' # long format, missing cells as absent rows
#' d <- na.omit(data.frame(
#'   y      = as.vector(t(assembly)),
#'   method = rep(LETTERS[1:4], times = 9),
#'   block  = rep(1:9, each = 4)))
#' skillingsMackTest(y ~ method | block, data = d)
#'
#' # on complete data the test is Friedman's
#' wa <- warpbreaks[warpbreaks$wool == "A", ]
#' skillingsMackTest(wa$breaks, groups = wa$tension, blocks = rep(1:9, 3))
#' friedman.test(wa$breaks, wa$tension, rep(1:9, 3))
#'
#' @rdname skillingsMackTest
#' @family test.location
#' @concept nonparametric
#' @concept rank-statistic
#'
#' @export
skillingsMackTest <- function(y, ...) UseMethod("skillingsMackTest")




#' @rdname skillingsMackTest
#' @export
skillingsMackTest.default <- function(y, groups, blocks,
                                      method = c("asymptotic", "permutation"),
                                      nPerm = 1e4, ...) {

  method <- match.arg(method)

  DNAME <- deparse1(substitute(y))

  if (method == "permutation")
    checkCount(nPerm, min = 1L)

  if (is.matrix(y) || is.data.frame(y)) {

    Y <- as.matrix(y)
    if (is.null(colnames(Y)))
      colnames(Y) <- seq_len(ncol(Y))
    if (is.null(rownames(Y)))
      rownames(Y) <- seq_len(nrow(Y))

  } else {

    if (length(y) != length(groups) || length(y) != length(blocks))
      stop("'y', 'groups' and 'blocks' must have the same length")

    # checked before the assignment to Y, which would turn a factor
    # silently into its integer codes
    if (!is.numeric(y))
      stop("'y' must be numeric")

    if (anyNA(groups) || anyNA(blocks))
      stop("NA's are not allowed in 'groups' or 'blocks'")

    DNAME <- paste0(DNAME, ", ", deparse1(substitute(groups)), " and ",
                    deparse1(substitute(blocks)))

    # factor() drops unused levels, e.g. of a block removed by 'subset'
    groups <- factor(groups)
    blocks <- factor(blocks)

    if (any(table(blocks, groups) > 1L))
      stop("at most one observation per block and group is allowed")

    Y <- matrix(NA_real_, nrow = nlevels(blocks), ncol = nlevels(groups),
                dimnames = list(levels(blocks), levels(groups)))
    Y[cbind(as.integer(blocks), as.integer(groups))] <- y
  }

  if (!is.numeric(Y))
    stop("'y' must be numeric")

  # NaN as NA; an infinite value can still be ranked
  Y[is.nan(Y)] <- NA

  empty <- colSums(!is.na(Y)) == 0L
  if (any(empty)) {
    warning(gettextf("the group(s) %s have no observations and are dropped",
                     paste(sQuote(colnames(Y)[empty]), collapse = ", ")),
            call. = FALSE, domain = NA)
    Y <- Y[, !empty, drop = FALSE]
  }

  # blocks with fewer than two observations hold no comparison
  Y <- Y[rowSums(!is.na(Y)) >= 2L, , drop = FALSE]

  if (ncol(Y) < 2L)
    stop("at least two groups with observations are needed")
  if (nrow(Y) < 1L)
    stop("no block holds two or more observations")

  sm <- .skillingsMack(Y)

  STATISTIC <- sm$statistic
  PARAMETER <- sm$df

  if (PARAMETER == 0L) {

    warning("all observations are tied within their blocks, the test is not defined",
            call. = FALSE)
    PVAL <- NA_real_

  } else if (method == "asymptotic") {

    PVAL <- pchisq(STATISTIC, df = PARAMETER, lower.tail = FALSE)

  } else {

    Tstar <- .skillingsMackPerm(sm, nPerm = nPerm)
    # tolerance: the permutation reproducing the observed ranks must count.
    # (b + 1)/(B + 1) counts the observed data as one of the permutations,
    # so that a Monte Carlo p-value is never 0 (Phipson and Smyth, 2010)
    hits <- sum(Tstar >= STATISTIC - 1e-8 * max(1, STATISTIC))
    PVAL <- (hits + 1) / (nPerm + 1)
  }

  METHOD <- if (method == "asymptotic") {
    "Skillings-Mack test"
  } else {
    gettextf("Skillings-Mack test (permutation, %d replicates)",
             as.integer(nPerm))
  }

  structure(
    list(
      statistic = c("Skillings-Mack chi-squared" = STATISTIC),
      parameter = c(df = PARAMETER),
      p.value   = PVAL,
      method    = METHOD,
      data.name = DNAME
    ),
    class = "htest"
  )
}




#' @rdname skillingsMackTest
#' @export
skillingsMackTest.formula <- function(formula,
                                      data,
                                      subset,
                                      na.action = na.pass,
                                      ...) {

  # formula, data and subset are forwarded unevaluated, so that 'subset' is
  # evaluated in 'data' as in friedman.test()
  d <- resolveFormulaFromCall(allowed   = "n-sample-dependent",
                              na.action = na.action)

  res <- skillingsMackTest.default(
    y      = d$response,
    groups = d$treatment,
    blocks = d$block,
    ...
  )

  res$data.name <- d$dataName
  res
}




# == internal helper functions ================================================


# Statistic, generalised inverse and the per-block pieces the permutation
# needs. Y: blocks x groups, NA for missing cells, every block with >= 2
# observations.
#
# In block i with k observations and centred midranks c (sum c = 0), a
# within-block permutation gives Var(c_J) = v = mean(c^2) and
# Cov(c_J, c_L) = -v/(k-1). With the weight w = 12/(k+1) and without ties,
# w*v = k-1 and the covariance is -1, the matrix of Skillings and Mack.

.skillingsMack <- function(Y) {

  obs <- !is.na(Y)
  k <- rowSums(obs)
  w <- sqrt(12 / (k + 1))

  ranks <- lapply(seq_len(nrow(Y)), function(i) {
    ri <- rank(Y[i, obs[i, ]])
    w[i] * (ri - (k[i] + 1) / 2)
  })

  A <- matrix(0, nrow(Y), ncol(Y))
  for (i in seq_len(nrow(Y)))
    A[i, obs[i, ]] <- ranks[[i]]
  A <- colSums(A)

  # s = w^2 v / (k - 1), the absolute covariance of two observed cells
  v <- vapply(ranks, function(a) mean(a^2), 0)
  s <- v / (k - 1)
  M <- obs * 1
  S <- diag(colSums(M * (s * k)), ncol(Y)) - crossprod(M, M * s)

  e <- eigen(S, symmetric = TRUE)
  tol <- max(abs(e$values), 0) * ncol(Y) * .Machine$double.eps * 100
  pos <- e$values > tol
  V <- e$vectors[, pos, drop = FALSE]
  G <- V %*% (t(V) / e$values[pos])

  list(statistic = if (any(pos)) drop(crossprod(A, G %*% A)) else NA_real_,
       df = sum(pos), G = G, ranks = ranks, obs = obs)
}


# Monte Carlo distribution under the null: the weighted centred ranks are
# permuted within every block. One order() call per block permutes all
# replicates at once: sorting the replicate index plus a uniform jitter
# shuffles the positions inside every replicate.
.skillingsMackPerm <- function(sm, nPerm) {

  ng <- ncol(sm$obs)
  Astar <- matrix(0, nPerm, ng)

  for (i in seq_along(sm$ranks)) {

    a <- sm$ranks[[i]]
    k <- length(a)

    if (all(a == a[1L]))
      next

    ord <- order(rep(seq_len(nPerm), each = k) + stats::runif(nPerm * k))
    P <- matrix(a[(ord - 1L) %% k + 1L], nrow = nPerm, byrow = TRUE)

    j <- which(sm$obs[i, ])
    Astar[, j] <- Astar[, j] + P
  }

  rowSums((Astar %*% sm$G) * Astar)
}
