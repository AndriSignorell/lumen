
#' Generalized Beta Distribution of the Second Kind
#'
#' Density, distribution function, quantile function and random generation for
#' the generalized beta distribution of the second kind (GB2), a flexible
#' four-parameter distribution for positive, right-skewed data with a heavy
#' tail, such as incomes, insurance claims and health care costs.
#'
#' The GB2 distribution with \eqn{a} = `shape1`, \eqn{b} = `scale`,
#' \eqn{p} = `shape2` and \eqn{q} = `shape3`, all positive, has the density
#' \deqn{f(x) = \frac{a (x/b)^{ap - 1}}{b\,B(p, q)\,[1 + (x/b)^a]^{p + q}}}{f(x)
#' = a (x/b)^(ap - 1) / (b B(p, q) [1 + (x/b)^a]^(p + q))}
#' for \eqn{x > 0}. The lower tail is governed by \eqn{ap}, the upper tail by
#' \eqn{aq}: moments exist up to, but not including the order \eqn{aq}.
#'
#' Several distributions are special cases:
#' \describe{
#'   \item{Burr XII (Singh-Maddala)}{`shape2 = 1`}
#'   \item{Dagum (Burr III)}{`shape3 = 1`}
#'   \item{log-logistic (Fisk)}{`shape2 = 1, shape3 = 1`, the default}
#'   \item{beta prime}{`shape1 = 1`}
#'   \item{Lomax (Pareto II)}{`shape1 = 1, shape2 = 1`, which is the generalized
#'     Pareto distribution [dgpd()] with scale `scale/shape3` and shape
#'     `1/shape3`}
#' }
#' The generalized gamma distribution [dgengamma()] is a limiting case for
#' large \eqn{q}.
#'
#' @name dpqr-gb2
#' @aliases GB2 dgb2 pgb2 qgb2 rgb2
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations. If `length(n) > 1`, the length is
#' taken to be the number required.
#' @param shape1,scale,shape2,shape3 positive parameters, vectorized.
#' @param log,log.p logical; if `TRUE`, probabilities `p` are given as
#' `log(p)` and the density is returned on the log scale.
#' @param lower.tail logical; if `TRUE` (default), probabilities are
#' \verb{P[X <= x]}, otherwise, P\verb{[X > x]}.
#'
#' @return `dgb2()` gives the density, `pgb2()` gives the distribution
#' function, `qgb2()` gives the quantile function, and `rgb2()` generates
#' random deviates.
#'
#' @references
#' McDonald, J. B. (1984) Some generalized functions for the size distribution
#' of income. *Econometrica*, **52**(3), 647--663.
#'
#' Kleiber, C. and Kotz, S. (2003) *Statistical Size Distributions in Economics
#' and Actuarial Sciences*. Wiley.
#'
#' @seealso [distributions-overview]; [mgb2()], [dgengamma()], [dgpd()]
#'
#' @concept distribution-function
#' @concept inequality
#'
#' @examples
#' dgb2(c(0.5, 1, 2), shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#' pgb2(c(0.5, 1, 2), shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#' qgb2(c(0.5, 0.95, 0.99), shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#' rgb2(5, shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#'
#' # Lomax distribution with shape 3 and scale 2
#' all.equal(pgb2(1:3, shape1 = 1, scale = 2, shape2 = 1, shape3 = 3),
#'           pgpd(1:3, scale = 2 / 3, shape = 1 / 3))
#'
#' @rdname dpqr-gb2
#' @export
dgb2 <- function(x, shape1 = 1, scale = 1, shape2 = 1, shape3 = 1,
                 log = FALSE) {

  .assertGB2(shape1, scale, shape2, shape3)
  a <- .recycleArgs(x = x, a = shape1, b = scale, p = shape2, q = shape3)

  d <- with(a, {
    lx <- log(pmax(x, 0))
    ap <- a * p
    # at x = 0 the power is 0, 1 or Inf; 0 * -Inf would be NaN
    pow <- ifelse(ap == 1, 0, (ap - 1) * lx)
    log(a) - ap * log(b) + pow - lbeta(p, q) +
      (p + q) * plogis(a * (lx - log(b)), lower.tail = FALSE, log.p = TRUE)
  })

  d[!is.na(d) & a$x < 0] <- -Inf
  # (ap - 1) * Inf - Inf
  d[!is.na(a$x) & a$x == Inf & !is.na(a$a + a$b + a$p + a$q)] <- -Inf

  if (log) d else exp(d)
}


#' @rdname dpqr-gb2
#' @export
pgb2 <- function(q, shape1 = 1, scale = 1, shape2 = 1, shape3 = 1,
                 lower.tail = TRUE, log.p = FALSE) {

  .assertGB2(shape1, scale, shape2, shape3)
  a <- .recycleArgs(x = q, a = shape1, b = scale, p = shape2, q = shape3)

  # X is b * (U / (1 - U))^(1/a) with U ~ Beta(p, q). Close to 1, U is
  # represented by 1 - U, which keeps the precision of the upper tail.
  z  <- a$a * (log(pmax(a$x, 0)) - log(a$b))
  up <- !is.na(z) & z > 0

  res <- pbeta(plogis(z), a$p, a$q, lower.tail = lower.tail, log.p = log.p)
  res[up] <- pbeta(plogis(z[up], lower.tail = FALSE), a$q[up], a$p[up],
                   lower.tail = !lower.tail, log.p = log.p)

  # U, or 1 - U, below the smallest number need not be improbable, if its
  # shape is small: P(U <= u) = u^p / (p B(p, q)) there
  lo <- which(z < -690 & z > -Inf)
  l  <- .lbetaTail(z[lo], a$p[lo], a$q[lo])
  res[lo] <- .pTail(l, .log1mexp(l), lower.tail, log.p)

  hi <- which(z > 690 & z < Inf)
  l  <- .lbetaTail(-z[hi], a$q[hi], a$p[hi])
  res[hi] <- .pTail(.log1mexp(l), l, lower.tail, log.p)

  res
}


#' @rdname dpqr-gb2
#' @export
qgb2 <- function(p, shape1 = 1, scale = 1, shape2 = 1, shape3 = 1,
                 lower.tail = TRUE, log.p = FALSE) {

  .assertGB2(shape1, scale, shape2, shape3)
  a <- .recycleArgs(pr = p, a = shape1, b = scale, p = shape2, q = shape3)

  lp <- .qLogProb(a$pr, lower.tail, log.p)

  # the logit of u. Close to either end the reverse of .lbetaTail(), as
  # qbeta() underflows
  lb <- lbeta(a$p, a$q)
  zl <-  (lp$lower + log(a$p) + lb) / a$p
  zu <- -(lp$upper + log(a$q) + lb) / a$q

  z <- ifelse(zl < -690, zl, zu)
  i <- which(zl >= -690 & zu <= 690)
  # u and 1 - u separately, for the precision of either tail
  u <- qbeta(a$pr[i], a$p[i], a$q[i], lower.tail = lower.tail, log.p = log.p)
  v <- qbeta(a$pr[i], a$q[i], a$p[i], lower.tail = !lower.tail, log.p = log.p)
  z[i] <- log(u) - log(v)

  # a small scale can bring back what exp(z / a) alone would lose
  exp(log(a$b) + z / a$a)
}


#' @rdname dpqr-gb2
#' @export
rgb2 <- function(n, shape1 = 1, scale = 1, shape2 = 1, shape3 = 1) {

  .assertGB2(shape1, scale, shape2, shape3)
  if (length(n) > 1L) n <- length(n)

  z <- .rlgamma(n, shape2) - .rlgamma(n, shape3)
  exp(log(rep_len(scale, n)) + z / rep_len(shape1, n))
}


# == internal helper functions ===============================================

# log P(U <= u) for U ~ Beta(p, q) and u so small that only the leading term
# of the series is left
#' @noRd
.lbetaTail <- function(logu, p, q)
  pmin(p * logu - log(p) - lbeta(p, q), 0)


#' @noRd
.assertGB2 <- function(shape1, scale, shape2, shape3) {
  .assertPositive(shape1)
  .assertPositive(scale)
  .assertPositive(shape2)
  .assertPositive(shape3)
}
