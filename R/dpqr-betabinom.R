
#' Beta-Binomial Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the beta-binomial distribution: the number of successes in a cluster, if
#' the probability of success varies between the clusters. Typical
#' applications are prevalences that differ between regions, families or
#' hospitals more than a binomial distribution allows for.
#'
#' The probability of a cluster follows a beta distribution with mean `prob`.
#' The parameter `rho` is the correlation between two members of the same
#' cluster (intraclass correlation). The number of successes has mean
#' \eqn{np} and variance
#' \deqn{n p (1 - p) [1 + (n - 1) \rho]}{n p (1 - p) [1 + (n - 1) rho]}
#' with \eqn{n} = `size`, where the factor in brackets is the design effect of
#' the clusters. For `rho = 0` the distribution is the binomial one.
#'
#' In terms of the shape parameters \eqn{\alpha} and \eqn{\beta} of the beta
#' distribution it is
#' \deqn{p = \frac{\alpha}{\alpha + \beta}, \quad
#'   \rho = \frac{1}{\alpha + \beta + 1}}{p = alpha/(alpha + beta),
#'   rho = 1/(alpha + beta + 1)}
#' and vice versa \eqn{\alpha = p(1 - \rho)/\rho} and
#' \eqn{\beta = (1 - p)(1 - \rho)/\rho}{beta = (1 - p)(1 - rho)/rho}.
#'
#' `pbetabinom()` and `qbetabinom()` sum up the density; the effort is
#' proportional to `size` for each different combination of the parameters.
#' For `rho = 0` the functions of the binomial distribution are used.
#'
#' @name dpqr-betabinom
#' @aliases dbetabinom pbetabinom qbetabinom rbetabinom
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations. If `length(n) > 1`, the length is
#' taken to be the number required.
#' @param size number of trials, a non-negative whole number, vectorized.
#' @param prob mean probability of success, vectorized.
#' @param rho intraclass correlation, in \eqn{[0, 1)}, vectorized.
#' @param log,log.p logical; if `TRUE`, probabilities `p` are given as
#' `log(p)` and the density is returned on the log scale.
#' @param lower.tail logical; if `TRUE` (default), probabilities are
#' \verb{P[X <= x]}, otherwise, P\verb{[X > x]}.
#'
#' @return `dbetabinom()` gives the density, `pbetabinom()` gives the
#' distribution function, `qbetabinom()` gives the quantile function, and
#' `rbetabinom()` generates random deviates.
#'
#' @references
#' Skellam, J. G. (1948) A probability distribution derived from the binomial
#' distribution by regarding the probability of success as variable between the
#' sets of trials. *Journal of the Royal Statistical Society, Series B*,
#' **10**(2), 257--261.
#'
#' @seealso [distributions-overview]; [mbetabinom()], [dbinom()]
#'
#' @concept distribution-function
#' @concept proportion
#'
#' @examples
#' dbetabinom(0:5, size = 5, prob = 0.3, rho = 0.2)
#' pbetabinom(0:5, size = 5, prob = 0.3, rho = 0.2)
#' qbetabinom(c(0.025, 0.975), size = 1000, prob = 0.02, rho = 0.005)
#' rbetabinom(5, size = 1000, prob = 0.02, rho = 0.005)
#'
#' # much wider than the binomial distribution
#' qbinom(c(0.025, 0.975), size = 1000, prob = 0.02)
#'
#' @rdname dpqr-betabinom
#' @export
dbetabinom <- function(x, size, prob, rho = 0, log = FALSE) {

  .assertBetaBinom(size, prob, rho)
  a <- .recycleArgs(x = x, n = size, p = prob, r = rho)

  bad <- is.finite(a$x) & abs(a$x - round(a$x)) > 1e-7
  if (any(bad))
    warning(gettextf("non-integer x = %f", a$x[bad][1L]), domain = NA)
  a$x <- round(a$x)

  res <- rep(NA_real_, length(a$x))
  ok  <- !is.na(a$x + a$n + a$p + a$r)
  out <- ok & (bad | a$x < 0 | a$x > a$n)
  res[out] <- -Inf

  # The binomial density, and what the clusters change: with g = rho/(1 - rho)
  # the factors p, ..., p of the successes become p, p + g, p + 2g, ..., those
  # of the failures likewise, and they are divided by 1, 1 + g, 1 + 2g, ...
  # This has no limit problem for rho to 0, as differences of lbeta() have.
  i <- which(ok & !out)
  res[i] <- dbinom(a$x[i], a$n[i], a$p[i], log = TRUE)

  i <- i[!.isBinom(a$p[i], a$r[i])]
  k <- (1 - a$r[i]) / a$r[i]
  res[i] <- res[i] + .lgammaRatio(k * a$p[i], a$x[i]) +
    .lgammaRatio(k * (1 - a$p[i]), a$n[i] - a$x[i]) - .lgammaRatio(k, a$n[i])

  if (log) res else exp(res)
}


#' @rdname dpqr-betabinom
#' @export
pbetabinom <- function(q, size, prob, rho = 0, lower.tail = TRUE,
                       log.p = FALSE) {

  .assertBetaBinom(size, prob, rho)
  a <- .recycleArgs(x = q, n = size, p = prob, r = rho)

  .betaBinomByPar(a,
    binom = function(x, n, p)
      pbinom(x, n, p, lower.tail = lower.tail, log.p = log.p),
    fun = function(x, lcdf, lsf, n) {
      k <- pmin(pmax(floor(x + 1e-7), -1), n) + 2
      .pTail(c(-Inf, lcdf)[k], c(0, lsf)[k], lower.tail, log.p)
    })
}


#' @rdname dpqr-betabinom
#' @export
qbetabinom <- function(p, size, prob, rho = 0, lower.tail = TRUE,
                       log.p = FALSE) {

  .assertBetaBinom(size, prob, rho)
  lp <- .qLogProb(p, lower.tail, log.p)
  p[is.nan(lp$lower)] <- NaN
  a  <- .recycleArgs(x = p, n = size, p = prob, r = rho)

  res <- .betaBinomByPar(a,
    binom = function(x, n, p)
      qbinom(x, n, p, lower.tail = lower.tail, log.p = log.p),
    fun = function(x, lcdf, lsf, n) {
      # the smallest x with P(X <= x) >= p, resp. P(X > x) <= p; as in base R
      # up to a few units in the last place
      l    <- .qLogProb(x, lower.tail, log.p)
      rlsf <- rev(lsf)
      lo   <- function(l) findInterval(l, lcdf, left.open = TRUE)
      # lsf falls: the number of elements above l
      up   <- function(l) length(lsf) - findInterval(l, rlsf)

      kLo <- pmax(lo(l$lower - .logFuzz(l$lower)), lo(l$lower) - 1)
      kUp <- pmax(up(l$upper + .logFuzz(l$upper)), up(l$upper) - 1)

      # in the tail asked for, unless its logarithm is so close to 0 that only
      # the other one can tell
      k <- if (lower.tail) ifelse(log.p & l$upper < log(1e-8), kUp, kLo)
           else            ifelse(log.p & l$lower < log(1e-8), kLo, kUp)

      k[l$lower == -Inf] <- 0
      k[l$upper == -Inf] <- n
      pmin(k, n)
    })
  res[is.nan(a$x)] <- NaN
  res
}


#' @rdname dpqr-betabinom
#' @export
rbetabinom <- function(n, size, prob, rho = 0) {

  .assertBetaBinom(size, prob, rho)
  if (length(n) > 1L) n <- length(n)

  prob <- rep_len(prob, n)
  rho  <- rep_len(rho, n)
  i    <- !is.na(prob + rho) & rho > 0 & prob > 0 & prob < 1
  s    <- (1 - rho[i]) / rho[i]

  # by way of log gamma variates: rbeta() is NaN for tiny shapes
  l <- .rlgamma(sum(i), prob[i] * s) - .rlgamma(sum(i), (1 - prob[i]) * s)
  prob[i] <- plogis(l)

  ok  <- !is.na(prob + rho)
  res <- rep(NA_integer_, n)
  res[ok] <- rbinom(sum(ok), rep_len(size, n)[ok], prob[ok])
  res
}


# == internal helper functions ===============================================

#' @noRd
.assertBetaBinom <- function(size, prob, rho) {

  chk <- function(x, ok, name, what)
    if (!(is.numeric(x) || all(is.na(x))) || !all(ok(x[!is.na(x)])))
      stop(gettextf("'%s' must be %s", name, what), call. = FALSE, domain = NA)

  chk(size, function(x) is.finite(x) & x >= 0 & x == round(x), "size",
      "a non-negative whole number")
  chk(prob, function(x) x >= 0 & x <= 1, "prob", "in [0, 1]")
  chk(rho,  function(x) x >= 0 & x < 1, "rho", "in [0, 1)")
}


# no variation between the clusters is possible, or wanted
#' @noRd
.isBinom <- function(p, r) r == 0 | p == 0 | p == 1


# Applies fun(x, lcdf, lsf, n) to the elements of x that share the parameters,
# with the logarithms of P(X <= 0:n) and P(X > 0:n), and binom(x, n, p) to
# those with a binomial distribution. Missing values are left out, but not
# infinite ones.
#' @noRd
.betaBinomByPar <- function(a, binom, fun) {

  res <- rep(NA_real_, length(a$x))
  ok  <- which(!is.na(a$x) & !is.na(a$n + a$p + a$r))

  b <- .isBinom(a$p[ok], a$r[ok])
  i <- ok[b]
  res[i] <- binom(a$x[i], a$n[i], a$p[i])

  ok <- ok[!b]
  if (!length(ok)) return(res)

  par <- data.frame(n = a$n, p = a$p, r = a$r)[ok, ]
  o   <- order(par$n, par$p, par$r)
  par <- par[o, ]
  grp <- cumsum(c(TRUE, rowSums(par[-1L, ] != par[-nrow(par), ]) > 0))

  for (i in split(seq_along(o), grp)) {

    n  <- par$n[i[1L]]
    ld <- dbetabinom(0:n, n, par$p[i[1L]], par$r[i[1L]], log = TRUE)

    # Either tail is summed from its end, where it is small. The larger one is
    # the complement of the smaller one.
    lcdf <- .logCumSum(ld)
    lsf  <- c(rev(.logCumSum(rev(ld)))[-1L], -Inf)
    up   <- lcdf > lsf
    lcdf[up] <- .log1mexp(pmin(lsf[up], 0))
    lsf[!up] <- .log1mexp(pmin(lcdf[!up], 0))

    j <- ok[o[i]]
    res[j] <- fun(a$x[j], lcdf, lsf, n)
  }
  res
}


# log(cumsum(exp(x))). Only where the sum underflows, at the beginning, it has
# to be done one by one.
#' @noRd
.logCumSum <- function(x) {
  s   <- cumsum(exp(x))
  res <- log(s)
  acc <- -Inf
  for (i in seq_len(sum(s < 1e-280))) {
    hi  <- max(acc, x[i])
    if (hi > -Inf) acc <- hi + log1p(exp(min(acc, x[i]) - hi))
    res[i] <- acc
  }
  res
}
