
#' Zero-Inflated Distributions
#'
#' Density, distribution function, quantile function and random generation for
#' any distribution of non-negative values that is mixed with additional zeros.
#' With a count distribution this gives the zero-inflated Poisson and negative
#' binomial distributions. With a continuous one it describes e.g. costs, if
#' part of the persons do not use any service.
#'
#' With probability \eqn{\pi} = `probZero` the value is zero, otherwise it comes
#' from the specified distribution:
#' \deqn{P(X \le x) = \pi + (1 - \pi) F(x), \quad x \ge 0}{P(X <= x) =
#'   pi + (1 - pi) F(x), x >= 0}
#' A count distribution contributes zeros of its own, so that
#' \eqn{P(X = 0) = \pi + (1 - \pi) F(0)}. If **all** zeros should come from
#' `probZero` (hurdle model), the zeros of the distribution have to be removed
#' with [dtrunc()], see the examples.
#'
#' For a continuous distribution `dzinfl()` gives the *probability* at 0 and
#' the *density* elsewhere. The product of these values is the likelihood.
#'
#' @name dpqr-zinfl
#' @aliases dzinfl pzinfl qzinfl rzinfl
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations. If `length(n) > 1`, the length is
#' taken to be the number required.
#' @param dFun,pFun,qFun,rFun density, distribution and quantile function of
#' the specified distribution, and its random generation. They must have the
#' arguments `log`, respectively `lower.tail` and `log.p`, as all the functions
#' in base R and in this package do.
#' @param \dots parameters of the specified distribution.
#' @param distn a character string, optionally given as an alternative to
#' `dFun`, `pFun`, `qFun` and `rFun` such that the functions are formed upon the
#' addition of the prefixes `d`, `p`, `q` and `r` respectively.
#' @param probZero probability of an additional zero, vectorized. Default is 0.
#' @param log,log.p logical; if `TRUE`, probabilities `p` are given as
#' `log(p)` and the density is returned on the log scale.
#' @param lower.tail logical; if `TRUE` (default), probabilities are
#' \verb{P[X <= x]}, otherwise, P\verb{[X > x]}.
#'
#' @return `dzinfl()` gives the density, `pzinfl()` gives the distribution
#' function, `qzinfl()` gives the quantile function, and `rzinfl()` generates
#' random deviates.
#'
#' @references
#' Lambert, D. (1992) Zero-inflated Poisson regression, with an application to
#' defects in manufacturing. *Technometrics*, **34**(1), 1--14.
#'
#' @seealso [distributions-overview]; [dtrunc()]
#'
#' @concept distribution-function
#'
#' @examples
#' # zero-inflated negative binomial distribution
#' dzinfl(0:4, distn = "nbinom", size = 2, mu = 3, probZero = 0.4)
#' rzinfl(10, distn = "nbinom", size = 2, mu = 3, probZero = 0.4)
#'
#' # costs: 30% without any, the others with a gamma distribution
#' qzinfl(c(0.2, 0.5, 0.9), distn = "gamma", shape = 0.8, scale = 4000,
#'        probZero = 0.3)
#'
#' # hurdle model: 40% zeros altogether
#' dPos <- function(x, ...) dtrunc(x, distn = "pois", ..., lower = 0)
#' pPos <- function(q, ...) ptrunc(q, distn = "pois", ..., lower = 0)
#' dzinfl(0:4, dPos, pPos, lambda = 2, probZero = 0.4)
#'
#' @rdname dpqr-zinfl
#' @export
dzinfl <- function(x, dFun, pFun, ..., distn, probZero = 0, log = FALSE) {

  if (missing(dFun)) dFun <- .distFun("d", distn, parent.frame())
  if (missing(pFun)) pFun <- .distFun("p", distn, parent.frame())
  .checkZinfl(probZero, pFun(-1e-8, ...))

  # The distribution function, not the density, has the probability at 0: they
  # are the same for counts, and for a continuous distribution it is 0
  d  <- log1p(-probZero) + dFun(x, ..., log = TRUE)
  z  <- rep_len(x == 0, length(d)) %in% TRUE
  d0 <- .logSum(log(probZero), log1p(-probZero) + pFun(0, ..., log.p = TRUE))
  d0 <- rep_len(d0, length(d))
  # a missing parameter stays missing
  d[z] <- d0[z]

  if (log) d else exp(d)
}


#' @rdname dpqr-zinfl
#' @export
pzinfl <- function(q, pFun, ..., distn, probZero = 0, lower.tail = TRUE,
                   log.p = FALSE) {

  if (missing(pFun)) pFun <- .distFun("p", distn, parent.frame())
  .checkZinfl(probZero, pFun(-1e-8, ...))

  # the upper tail is simply scaled
  up <- log1p(-probZero) + pFun(q, ..., lower.tail = FALSE, log.p = TRUE)
  lo <- .logSum(log(probZero), log1p(-probZero) + pFun(q, ..., log.p = TRUE))

  # probZero itself without the rounding of log() and exp(): the least bit more
  # is beyond all of the zeros, and qzinfl() would not find back to 0
  pl <- probZero + (1 - probZero) * pFun(q, ...)
  i  <- !is.na(pl) & pl > 1e-300
  lo <- ifelse(i, log(pl), lo)

  # close to 1 the complement has the digits: for the logarithm if the mixture
  # is, for the plain value, which must not touch probZero, if the distribution
  # is in its upper half
  hi <- if (log.p) !is.na(up) & up < log(0.5)
        else       !is.na(up) & (pFun(q, ...) > 0.5 | probZero == 1) %in% TRUE
  lo[hi] <- .log1mexp(up[hi])

  neg <- rep_len(q < 0, length(up)) %in% TRUE & !is.na(up)
  up[neg] <- 0
  lo[neg] <- -Inf

  if (lower.tail && !log.p)
    ifelse(hi | neg | !i, exp(lo), pl)
  else
    .pTail(lo, up, lower.tail, log.p)
}


#' @rdname dpqr-zinfl
#' @export
qzinfl <- function(p, pFun, qFun, ..., distn, probZero = 0, lower.tail = TRUE,
                   log.p = FALSE) {

  if (missing(pFun)) pFun <- .distFun("p", distn, parent.frame())
  if (missing(qFun)) qFun <- .distFun("q", distn, parent.frame())
  .checkZinfl(probZero, pFun(-1e-8, ...))

  lp <- .qLogProb(p, lower.tail, log.p)
  p[is.nan(lp$lower)] <- NaN

  # Probability within the specified distribution; what is left of it falls
  # on the additional zeros. Scale and tail of p are kept, so that for
  # probZero = 0 it is passed on unchanged.
  l1 <- log1p(-probZero)
  pp <- if (!log.p && lower.tail) pmax((p - probZero) / (1 - probZero), 0)
        else if (!log.p)          pmin(p / (1 - probZero), 1)
        else if (lower.tail)      .logDiff(pmax(p, log(probZero)),
                                           log(probZero)) - l1
        else                      pmin(p - l1, 0)

  # probZero = 1, where everything is a zero, see below
  pp[rep_len(probZero == 1, length(pp)) %in% TRUE & !is.na(p + 0 * probZero)] <-
    if (log.p) -Inf else 0

  res <- qFun(pp, ..., lower.tail = lower.tail, log.p = log.p)

  # The rounding of p weighs much more in what probZero leaves of it
  logP <- function(lt)
    function(x) pzinfl(x, pFun, ..., probZero = probZero, lower.tail = lt,
                       log.p = TRUE)
  back <- function(x, lt)
    ifelse(rep_len(probZero > 0, length(x)) %in% TRUE,
           .stepBack(x, logP(lt), if (lt) lp$lower else lp$upper, lt), x)

  res <- back(res, lower.tail)

  # A lower probability very close to 1 has its digits in the upper tail: on the
  # log scale anyway, and a plain one loses them in (p - probZero). The steps
  # are still those of the p given, which is exact on the log scale only.
  if (lower.tail) {
    ps  <- lp$upper - l1
    use <- probZero > 0 & probZero < 1 &
      (if (log.p) lp$upper else ps) < log(1e-8)
    if (any(use, na.rm = TRUE)) {
      up  <- back(qFun(pmin(ps, 0), ..., lower.tail = FALSE, log.p = TRUE),
                  !log.p)
      res <- ifelse(rep_len(use, length(res)) %in% TRUE, up, res)
    }
  }

  # 0 is the quantile of everything up to its probability. Not only to
  # probZero, and calculated as pzinfl() does, so that rounding is the same.
  p0   <- pzinfl(0, pFun, ..., probZero = probZero, lower.tail = lower.tail,
                 log.p = log.p)
  zero <- probZero > 0 & (if (lower.tail) p <= p0 else p >= p0)

  # The upper end is 0 only if there is nothing above, however little: P(X <= 0)
  # can be rounded to 1
  zero <- zero & (lp$upper > -Inf | logP(FALSE)(0) == -Inf)
  res[rep_len(zero, length(res)) %in% TRUE & !is.na(res)] <- 0
  res
}


#' @rdname dpqr-zinfl
#' @export
rzinfl <- function(n, rFun, ..., distn, probZero = 0) {

  if (missing(rFun)) rFun <- .distFun("r", distn, parent.frame())
  .checkZinfl(probZero)
  if (length(n) > 1L) n <- length(n)

  res  <- rFun(n, ...)
  zero <- runif(n) < rep_len(probZero, n)
  res[zero %in% TRUE] <- 0
  res[is.na(zero)] <- NA
  res
}


# == internal helper functions ===============================================

# 'below' is the probability below 0. It is computed by the caller: passing on
# the parameters of the distribution, 'prob' would be taken for 'probZero'.
#' @noRd
.checkZinfl <- function(probZero, below = 0) {

  if (!is.numeric(probZero) || any(probZero < 0 | probZero > 1, na.rm = TRUE))
    stop("'probZero' must be in [0, 1]", call. = FALSE)

  if (any(below > 0, na.rm = TRUE))
    stop("the distribution must not have negative values", call. = FALSE)
}
