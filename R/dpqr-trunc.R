
#' Truncated Distributions
#'
#' Density, distribution function, quantile function and random generation for
#' any distribution that is truncated, i.e. restricted to a part of its
#' support.
#'
#' The distribution is the one of \eqn{X} given that
#' \eqn{`lower` < X \le `upper`}. For continuous distributions it does not
#' matter whether the bounds are included; for discrete distributions the lower
#' bound is excluded and the upper one included. A Poisson distribution without
#' zeros, for example, has `lower = 0`.
#'
#' Truncation from below is also the conditional distribution of a lifetime
#' given survival: the age at death of those who have reached the age of 70 is
#' the distribution of the age at death with `lower = 70`.
#'
#' The probability between the bounds is calculated on the logarithmic scale
#' and in the appropriate tail. It is thus accurate far out in the tails,
#' as far as the function of the specified distribution is. If there is no
#' probability between the bounds, the result is `NaN`, with a warning.
#'
#' @name dpqr-trunc
#' @aliases dtrunc ptrunc qtrunc rtrunc
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations. If `length(n) > 1`, the length is
#' taken to be the number required.
#' @param dFun,pFun,qFun density, distribution and quantile function of the
#' specified distribution. They must have the arguments `log`, respectively
#' `lower.tail` and `log.p`, as all the functions in base R and in this package
#' do.
#' @param \dots parameters of the specified distribution.
#' @param distn a character string, optionally given as an alternative to
#' `dFun`, `pFun` and `qFun` such that the density, distribution and quantile
#' functions are formed upon the addition of the prefixes `d`, `p` and `q`
#' respectively.
#' @param lower,upper the bounds, vectorized. Default are `-Inf` and `Inf`, i.e.
#' no truncation.
#' @param log,log.p logical; if `TRUE`, probabilities `p` are given as
#' `log(p)` and the density is returned on the log scale.
#' @param lower.tail logical; if `TRUE` (default), probabilities are
#' \verb{P[X <= x]}, otherwise, P\verb{[X > x]}.
#'
#' @return `dtrunc()` gives the density, `ptrunc()` gives the distribution
#' function, `qtrunc()` gives the quantile function, and `rtrunc()` generates
#' random deviates.
#'
#' @seealso [distributions-overview]; [dzinfl()] for additional zeros,
#' [dextreme()]
#'
#' @concept distribution-function
#' @concept demographics
#'
#' @examples
#' # normal distribution restricted to positive values
#' dtrunc(0:2, dnorm, pnorm, mean = 1, lower = 0)
#' ptrunc(0:2, distn = "norm", mean = 1, lower = 0)
#'
#' # Poisson distribution without zeros
#' dtrunc(0:3, distn = "pois", lambda = 1.5, lower = 0)
#'
#' # remaining lifetime at the age of 70, if the age at death has a Gompertz
#' # distribution
#' set.seed(1)
#' age <- rtrunc(1000, distn = "gompertz", shape = 0.1, rate = 3e-5, lower = 70)
#' mean(age - 70)
#' qtrunc(c(0.25, 0.5, 0.75), distn = "gompertz", shape = 0.1, rate = 3e-5,
#'        lower = 70) - 70
#'
#' # persons of different age
#' rtrunc(3, distn = "gompertz", shape = 0.1, rate = 3e-5,
#'        lower = c(60, 75, 90))
#'
#' @rdname dpqr-trunc
#' @export
dtrunc <- function(x, dFun, pFun, ..., distn, lower = -Inf, upper = Inf,
                   log = FALSE) {

  if (missing(dFun)) dFun <- .distFun("d", distn, parent.frame())
  if (missing(pFun)) pFun <- .distFun("p", distn, parent.frame())
  .checkTrunc(lower, upper)
  logP <- function(x, lower.tail)
    pFun(x, ..., lower.tail = lower.tail, log.p = TRUE)

  d   <- dFun(x, ..., log = TRUE) - .truncMass(logP, lower, upper)
  out <- rep_len(x <= lower | x > upper, length(d))
  d[out %in% TRUE & !is.na(d)] <- -Inf

  if (log) d else exp(d)
}


#' @rdname dpqr-trunc
#' @export
ptrunc <- function(q, pFun, ..., distn, lower = -Inf, upper = Inf,
                   lower.tail = TRUE, log.p = FALSE) {

  if (missing(pFun)) pFun <- .distFun("p", distn, parent.frame())
  .checkTrunc(lower, upper)
  logP <- function(x, lower.tail)
    pFun(x, ..., lower.tail = lower.tail, log.p = TRUE)

  mass <- .truncMass(logP, lower, upper)
  x    <- q
  q    <- pmin(pmax(q, lower), upper)

  part <- if (lower.tail) .logMass(logP, lower, q)
          else            .logMass(logP, q, upper)
  res  <- pmin(part - mass, 0)

  # close to 1 the complement has the digits
  if (any(hi <- !is.na(res) & res > log(0.5))) {
    other <- if (lower.tail) .logMass(logP, q, upper)
             else            .logMass(logP, lower, q)
    other <- pmin(other - mass, 0)
    res[hi] <- .log1mexp(rep_len(other, length(res))[hi])
  }

  if (!log.p) res <- exp(res)

  # nothing is cut off: the distribution itself
  all <- .nothingCut(logP, lower, upper)
  if (any(all))
    res <- ifelse(rep_len(all, length(res)),
                  pFun(x, ..., lower.tail = lower.tail, log.p = log.p), res)
  res
}


#' @rdname dpqr-trunc
#' @export
qtrunc <- function(p, pFun, qFun, ..., distn, lower = -Inf, upper = Inf,
                   lower.tail = TRUE, log.p = FALSE) {

  if (missing(pFun)) pFun <- .distFun("p", distn, parent.frame())
  if (missing(qFun)) qFun <- .distFun("q", distn, parent.frame())
  .checkTrunc(lower, upper)
  logP <- function(x, lower.tail)
    pFun(x, ..., lower.tail = lower.tail, log.p = TRUE)

  if (!length(p)) return(numeric(0))

  lp   <- .qLogProb(p, lower.tail, log.p)
  mass <- .truncMass(logP, lower, upper)

  # The untruncated probabilities of the quantile, as means of those at the
  # bounds: F(x) = (1 - p) F(lower) + p F(upper), and the same for the upper
  # tail. The tail asked for is used, unless the other one is so small that it
  # would be lost: because all of the distribution left is there, or because
  # of p, which can say so on the log scale only. Not simply the smaller one:
  # p is rounded, and the steps of a discrete distribution can be missed on
  # the other side.
  tailProb <- function(lower.tail)
    pmin(.logSum(
      lp$upper + logP(lower, lower.tail),
      lp$lower + logP(upper, lower.tail)), 0)

  lF <- tailProb(TRUE)
  lS <- tailProb(FALSE)

  viaF <- .stepBack(qFun(lF, ..., log.p = TRUE),
                    function(x) logP(x, TRUE), lF, TRUE)
  viaS <- .stepBack(qFun(lS, ..., lower.tail = FALSE, log.p = TRUE),
                    function(x) logP(x, FALSE), lS, FALSE)

  useF <- if (lower.tail) (if (log.p) lS else logP(lower, FALSE)) > log(1e-8)
          else            (if (log.p) lF else logP(upper, TRUE))  < log(1e-8)
  res  <- ifelse(rep_len(useF, length(viaF)), viaF, viaS)

  # nothing is cut off: p as it is
  p[is.nan(lp$lower)] <- NaN
  all <- .nothingCut(logP, lower, upper)
  if (any(all))
    res <- ifelse(rep_len(all, length(res)),
                  qFun(p, ..., lower.tail = lower.tail, log.p = log.p), res)

  res <- pmin(pmax(res, lower), upper)
  res[rep_len(is.nan(mass), length(res))] <- NaN
  res
}


#' @rdname dpqr-trunc
#' @export
rtrunc <- function(n, pFun, qFun, ..., distn, lower = -Inf, upper = Inf) {

  if (missing(pFun)) pFun <- .distFun("p", distn, parent.frame())
  if (missing(qFun)) qFun <- .distFun("q", distn, parent.frame())
  if (length(n) > 1L) n <- length(n)
  if (n == 0L) return(numeric(0))

  # everything has length n, longer parameters are cut off as in base R
  fit  <- function(v) if (is.atomic(v) && length(v) > 1L) rep_len(v, n) else v
  dots <- lapply(list(...), fit)

  do.call(qtrunc, c(list(runif(n), pFun, qFun), dots,
                    list(lower = fit(lower), upper = fit(upper))))
}


# == internal helper functions ===============================================

#' @noRd
.checkTrunc <- function(lower, upper) {
  if (!is.numeric(lower) || !is.numeric(upper))
    stop("'lower' and 'upper' must be numeric", call. = FALSE)
  if (any(lower >= upper, na.rm = TRUE))
    stop("'lower' must be smaller than 'upper'", call. = FALSE)
}


# log P(a < X <= b), as a difference in the tail in which a is. logP(x,
# lower.tail) includes the parameters of the distribution, whose names could
# otherwise be taken for the arguments here.
#' @noRd
.logMass <- function(logP, a, b) {

  Fa <- logP(a, TRUE)
  Fb <- logP(b, TRUE)
  Sa <- logP(a, FALSE)
  Sb <- logP(b, FALSE)

  # ifelse() has the length of its test
  n <- max(length(Fa), length(Fb))
  ifelse(rep_len(Fa, n) < log(0.5), .logDiff(rep_len(Fb, n), rep_len(Fa, n)),
         .logDiff(rep_len(Sa, n), rep_len(Sb, n)))
}


# do the bounds leave the distribution as it is?
#' @noRd
.nothingCut <- function(logP, lower, upper)
  (logP(lower, TRUE) == -Inf & logP(upper, FALSE) == -Inf) %in% TRUE


# the probability between the bounds, NaN if there is none
#' @noRd
.truncMass <- function(logP, lower, upper) {
  m <- .logMass(logP, lower, upper)
  if (any(m == -Inf, na.rm = TRUE)) {
    warning("no probability between 'lower' and 'upper', NaNs produced",
            call. = FALSE)
    m[m %in% -Inf] <- NaN
  }
  m
}
