
#' Generalized Gamma Distribution
#'
#' Density, distribution function, quantile function and random generation for
#' the generalized gamma distribution, which comprises the gamma, the Weibull
#' and the log-normal distribution. It is used for survival times, durations
#' and costs, in particular to choose between these three.
#'
#' The parametrization is the one of Prentice (1974), which is numerically
#' stable and includes the log-normal distribution as a regular case. With
#' \eqn{Q} = `shape`, \eqn{\mu} = `mu`, \eqn{\sigma} = `sigma`,
#' \eqn{w = (\log x - \mu)/\sigma} and \eqn{k = Q^{-2}} the density is
#' \deqn{f(x) = \frac{|Q|\,k^k}{\sigma x\,\Gamma(k)}
#'   \exp\left[k\,(Qw - e^{Qw})\right]}{f(x) = |Q| k^k / (sigma x Gamma(k))
#'   exp(k (Qw - exp(Qw)))}
#' for \eqn{x > 0}, and for \eqn{Q = 0} the one of the log-normal distribution.
#' Negative values of \eqn{Q} give a heavier upper tail.
#'
#' Special cases:
#' \describe{
#'   \item{log-normal}{`shape = 0`: [dlnorm()] with `meanlog = mu` and
#'     `sdlog = sigma`}
#'   \item{Weibull}{`shape = 1`: [dweibull()] with shape `1/sigma` and scale
#'     `exp(mu)`}
#'   \item{gamma}{`shape = sigma`: [dgamma()] with shape `1/sigma^2` and rate
#'     `exp(-mu)/sigma^2`}
#'   \item{exponential}{`shape = 1, sigma = 1`, the default: [dexp()] with rate
#'     `exp(-mu)`}
#'   \item{inverse Weibull (Fréchet)}{`shape = -1`}
#' }
#' As these are nested, they can be compared by likelihood ratio tests. The
#' parametrization agrees with `flexsurv::dgengamma()`.
#'
#' @name dpqr-gengamma
#' @aliases dgengamma pgengamma qgengamma rgengamma
#'
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations. If `length(n) > 1`, the length is
#' taken to be the number required.
#' @param mu,sigma location and scale on the logarithmic scale, vectorized.
#' `sigma` must be positive.
#' @param shape shape parameter \eqn{Q}, any real number, vectorized.
#' @param log,log.p logical; if `TRUE`, probabilities `p` are given as
#' `log(p)` and the density is returned on the log scale.
#' @param lower.tail logical; if `TRUE` (default), probabilities are
#' \verb{P[X <= x]}, otherwise, P\verb{[X > x]}.
#'
#' @return `dgengamma()` gives the density, `pgengamma()` gives the
#' distribution function, `qgengamma()` gives the quantile function, and
#' `rgengamma()` generates random deviates.
#'
#' @references
#' Prentice, R. L. (1974) A log gamma model and its maximum likelihood
#' estimation. *Biometrika*, **61**(3), 539--544.
#'
#' Manning, W. G., Basu, A. and Mullahy, J. (2005) Generalized modeling
#' approaches to risk adjustment of skewed outcomes data. *Journal of Health
#' Economics*, **24**(3), 465--488.
#'
#' @seealso [distributions-overview]; [mgengamma()], [dgb2()], [dgompertz()]
#'
#' @concept distribution-function
#'
#' @examples
#' dgengamma(1:3, mu = 1, sigma = 0.8, shape = 0.5)
#' pgengamma(1:3, mu = 1, sigma = 0.8, shape = 0.5)
#' qgengamma(c(0.5, 0.95), mu = 1, sigma = 0.8, shape = 0.5)
#' rgengamma(5, mu = 1, sigma = 0.8, shape = 0.5)
#'
#' # special cases
#' all.equal(pgengamma(1:3, mu = 1, sigma = 0.8, shape = 0),
#'           plnorm(1:3, meanlog = 1, sdlog = 0.8))
#' all.equal(pgengamma(1:3, mu = 1, sigma = 0.8, shape = 1),
#'           pweibull(1:3, shape = 1 / 0.8, scale = exp(1)))
#' all.equal(pgengamma(1:3, mu = 1, sigma = 0.8, shape = 0.8),
#'           pgamma(1:3, shape = 1 / 0.8^2, rate = exp(-1) / 0.8^2))
#'
#' @rdname dpqr-gengamma
#' @export
dgengamma <- function(x, mu = 0, sigma = 1, shape = 1, log = FALSE) {

  .assertPositive(sigma)
  a <- .recycleArgs(x = x, mu = mu, sigma = sigma, Q = shape)

  lx <- log(pmax(a$x, 0))
  w  <- (lx - a$mu) / a$sigma
  u  <- a$Q * w
  k  <- 1 / a$Q^2

  # log(|Q| k^k / Gamma(k)) - k, where for large k huge terms cancel, is the
  # normal constant minus the error of Stirling's formula
  con <- -0.5 * log(2 * pi) - .stirlingError(k)
  d   <- con - log(a$sigma) - lx + k * (u - expm1(u))

  # the limits at the ends of the support
  zero <- !is.na(a$x + a$Q) & a$x == 0
  if (any(zero)) {
    pow <- 1 / (a$Q * a$sigma) - 1          # exponent of x close to 0
    d[zero] <- ifelse(a$Q[zero] <= 0 | pow[zero] > 0, -Inf,
                      ifelse(pow[zero] < 0, Inf,
                             (con + k - log(a$sigma) -
                                a$mu / (a$Q * a$sigma))[zero]))
  }
  d[!is.na(a$x + a$mu + a$sigma + a$Q) & (a$x < 0 | a$x == Inf)] <- -Inf

  ln <- .isLnorm(a$Q)
  d[ln] <- dlnorm(a$x[ln], a$mu[ln], a$sigma[ln], log = TRUE)

  if (log) d else exp(d)
}


#' @rdname dpqr-gengamma
#' @export
pgengamma <- function(q, mu = 0, sigma = 1, shape = 1, lower.tail = TRUE,
                      log.p = FALSE) {

  .assertPositive(sigma)
  a <- .recycleArgs(x = q, mu = mu, sigma = sigma, Q = shape)

  k  <- 1 / a$Q^2
  lg <- log(k) + a$Q * (log(pmax(a$x, 0)) - a$mu) / a$sigma

  # for negative Q the gamma variate falls in x
  tail <- xor(lower.tail, !is.na(a$Q) & a$Q < 0)
  res  <- rep(NA_real_, length(lg))
  for (lt in c(TRUE, FALSE)) {
    i <- which(tail == lt)
    res[i] <- pgamma(exp(lg[i]), shape = k[i], lower.tail = lt, log.p = log.p)
  }

  # A gamma variate below the smallest number need not be improbable, if k is
  # small: P(G <= g) = g^k / Gamma(k + 1) there
  uf <- which(lg < -690 & lg > -Inf)
  lo <- pmin(k[uf] * lg[uf] - lgamma(k[uf] + 1), 0)
  res[uf] <- ifelse(tail[uf], .pTail(lo, .log1mexp(lo), TRUE, log.p),
                    .pTail(lo, .log1mexp(lo), FALSE, log.p))

  ln <- .isLnorm(a$Q)
  res[ln] <- plnorm(a$x[ln], a$mu[ln], a$sigma[ln], lower.tail = lower.tail,
                    log.p = log.p)
  res
}


#' @rdname dpqr-gengamma
#' @export
qgengamma <- function(p, mu = 0, sigma = 1, shape = 1, lower.tail = TRUE,
                      log.p = FALSE) {

  .assertPositive(sigma)
  a <- .recycleArgs(p = p, mu = mu, sigma = sigma, Q = shape)

  ln  <- .isLnorm(a$Q)
  neg <- !is.na(a$Q) & a$Q < 0
  res <- rep(NA_real_, length(a$p))

  res[ln] <- qlnorm(a$p[ln], a$mu[ln], a$sigma[ln], lower.tail = lower.tail,
                    log.p = log.p)

  for (s in c(FALSE, TRUE)) {
    i <- neg == s & !ln
    if (!any(i)) next
    k    <- 1 / a$Q[i]^2
    tail <- xor(lower.tail, s)
    g    <- qgamma(a$p[i], shape = k, lower.tail = tail, log.p = log.p)
    lg   <- log(g)

    # the reverse of the underflow in pgengamma()
    uf <- !is.na(g) & g < 1e-299
    lp <- .qLogProb(a$p[i][uf], tail, log.p)$lower
    lg[uf] <- (lp + lgamma(k[uf] + 1)) / k[uf]

    res[i] <- exp(a$mu[i] + a$sigma[i] * (lg - log(k)) / a$Q[i])
  }
  res
}


#' @rdname dpqr-gengamma
#' @export
rgengamma <- function(n, mu = 0, sigma = 1, shape = 1) {

  .assertPositive(sigma)
  if (length(n) > 1L) n <- length(n)

  mu    <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  Q     <- rep_len(shape, n)

  ln <- .isLnorm(Q)
  k  <- ifelse(ln, 1, 1 / Q^2)
  w  <- ifelse(ln, 0, (.rlgamma(n, k) - log(k)) / Q)
  w[ln] <- rnorm(sum(ln))

  exp(mu + sigma * w)
}


# == internal helper functions ===============================================

# So close to the log-normal that its limit is the more accurate: the error
# of the limit is of the order Q, the one of the formula of eps/Q.
#' @noRd
.isLnorm <- function(Q) !is.na(Q) & abs(Q) < 1e-8
