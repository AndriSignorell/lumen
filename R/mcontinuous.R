
#' Mean and Variance of Continuous Distributions
#'
#' Computes the mean and variance of common continuous distributions given
#' their parameters.
#'
#' @param mean mean of the normal distribution.
#' @param sd standard deviation of the normal distribution.
#' @param rate rate parameter (1/mean) of the exponential distribution.
#' @param shape shape parameter of the gamma and the generalized gamma
#'   distribution.
#' @param mu,sigma location and scale parameter of the generalized gamma
#'   distribution, see [dgengamma()].
#' @param scale,shape3 scale and third shape parameter of the GB2
#'   distribution, see [dgb2()].
#' @param shape1,shape2 shape parameters of the beta distribution 
#'   (\eqn{\alpha} and \eqn{\beta}), and of the GB2 distribution.
#' @param meanlog,sdlog mean and standard deviation on the log scale 
#'   (log-normal distribution).
#' @param df degrees of freedom (chi-squared and t-distribution).
#' @param df1,df2 numerator and denominator degrees of freedom 
#'   (F-distribution).
#' @param min lower limit of the triangular distribution.
#' @param max upper limit of the triangular distribution.
#' @param mode mode of the triangular distribution.
#'
#' @return A named numeric vector with elements `mean` and
#'   `variance`. Returns `NA` where moments do not exist.
#'
#' @details
#' \tabular{lll}{
#'   \strong{Distribution \verb{    } } \tab \strong{Mean \verb{               }} \tab **Variance   ** \cr
#'   Normal \tab
#'     \eqn{\mu} \tab
#'     \eqn{\sigma^2} \cr
#'   Exponential \tab
#'     \eqn{\frac{1}{\lambda}} \tab
#'     \eqn{\frac{1}{\lambda^2}} \cr
#'   Gamma \tab
#'     \eqn{\frac{\alpha}{\beta}} \tab
#'     \eqn{\frac{\alpha}{\beta^2}} \cr
#'   Log-normal \tab
#'     \eqn{\exp(\mu_{log} + \frac{1}{2}\sigma_{log}^2)} \tab
#'     \eqn{(\exp(\sigma_{log}^2) - 1)
#'       \exp(2\mu_{log} + \sigma_{log}^2)} \cr
#'   Beta \tab
#'     \eqn{\frac{\alpha}{\alpha + \beta}} \tab
#'     \eqn{\frac{\alpha\beta}
#'       {(\alpha+\beta)^2(\alpha+\beta+1)}} \cr
#'   Chi-squared \tab
#'     \eqn{\nu} \tab
#'     \eqn{2\nu} \cr
#'   t-distribution \tab
#'     \eqn{0 \quad (\nu > 1)} \tab
#'     \eqn{\frac{\nu}{\nu-2} \quad (\nu > 2)} \cr
#'   F-distribution \tab
#'     \eqn{\frac{n_2}{n_2-2} \quad (n_2 > 2)} \tab
#'     \eqn{\frac{2n_2^2(n_1+n_2-2)}
#'       {n_1(n_2-2)^2(n_2-4)} \quad (n_2 > 4)} \cr
#'   Triangular \tab
#'     \eqn{\frac{a + b + c}{3}} \tab
#'     \eqn{\frac{a^2 + b^2 + c^2 - ab - ac - bc}{18}} \cr
#'  \tab   where \eqn{a} = `min`, \eqn{b} = `max` and \eqn{c} = `mode`\cr
#' }
#'
#' 
#'
#' The moments of the GB2 distribution with \eqn{a} = `shape1`, \eqn{b} =
#' `scale`, \eqn{p} = `shape2` and \eqn{q} = `shape3` are
#' \deqn{E(X^k) = b^k\,\frac{B(p + k/a,\, q - k/a)}{B(p, q)}, \quad k < aq}
#' and those of the generalized gamma distribution with \eqn{Q} = `shape` and
#' \eqn{m = Q^{-2}}
#' \deqn{E(X^k) = e^{k\mu}\,\frac{\Gamma(m + k\sigma/Q)}{\Gamma(m)}\,
#'   m^{-k\sigma/Q}, \quad k\sigma Q > -1}
#'
#' @seealso [dnorm()], [dexp()],
#'   [dgamma()], [dlnorm()],
#'   [dbeta()], [dchisq()],
#'   [dt()], [df()], [distributions-overview]
#'
#' @references
#' Casella, G. and Berger, R. L. (2002) *Statistical Inference*.
#' Duxbury.
#'
#' Johnson, N. L., Kotz, S. and Balakrishnan, N. (1994)
#' *Continuous Univariate Distributions*, Vol. 1. Wiley.
#'
#' Johnson, N. L., Kotz, S. and Balakrishnan, N. (1995)
#' *Continuous Univariate Distributions*, Vol. 2. Wiley.
#'
#' @concept distribution-summary
#' @concept moment
#'
#' @examples
#' mnorm(mean = 0, sd = 1)
#' mexp(rate = 0.5)
#' mgamma(shape = 2, rate = 0.5)
#' mlnorm(meanlog = 0, sdlog = 1)
#' mbeta(shape1 = 2, shape2 = 3)
#' mchisq(df = 4)
#' mt(df = 5)
#' mf(df1 = 5, df2 = 10)
#' mtri(min = 0, max = 1, mode = 0.5)
#' mtri(min = 2, max = 10, mode = 4)
#' mgb2(shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#' mgengamma(mu = 1, sigma = 0.8, shape = 0.5)
#'
#' @name cont-moments
NULL

#' @rdname cont-moments
#' @export
mnorm <- function(mean = 0, sd = 1) {

  .assertScalar(mean)
  .assertScalar(sd, lower = 0)

  c(mean     = mean,
    variance = sd^2)
}

#' @rdname cont-moments
#' @export
mexp <- function(rate = 1) {

  .assertScalar(rate, lower = 0, strictLower = TRUE)

  c(mean     = 1 / rate,
    variance = 1 / rate^2)
}

#' @rdname cont-moments
#' @export
mgamma <- function(shape, rate = 1) {

  .assertScalar(shape, lower = 0, strictLower = TRUE)
  .assertScalar(rate,  lower = 0, strictLower = TRUE)

  c(mean     = shape / rate,
    variance = shape / rate^2)
}

#' @rdname cont-moments
#' @export
mlnorm <- function(meanlog = 0, sdlog = 1) {

  .assertScalar(meanlog)
  .assertScalar(sdlog, lower = 0)

  c(mean     = exp(meanlog + 0.5 * sdlog^2),
    variance = (exp(sdlog^2) - 1) * exp(2 * meanlog + sdlog^2))
}

#' @rdname cont-moments
#' @export
mbeta <- function(shape1, shape2) {

  .assertScalar(shape1, lower = 0, strictLower = TRUE)
  .assertScalar(shape2, lower = 0, strictLower = TRUE)

  c(mean     = shape1 / (shape1 + shape2),
    variance = (shape1 * shape2) /
      ((shape1 + shape2)^2 * (shape1 + shape2 + 1)))
}

#' @rdname cont-moments
#' @export
mchisq <- function(df) {

  .assertScalar(df, lower = 0, strictLower = TRUE)

  c(mean     = df,
    variance = 2 * df)
}

#' @rdname cont-moments
#' @export
mt <- function(df) {

  .assertScalar(df, lower = 0, strictLower = TRUE)

  c(mean     = if (df > 1) 0 else NA_real_,
    variance = if (df > 2) df / (df - 2) else NA_real_)
}

#' @rdname cont-moments
#' @export
mf <- function(df1, df2) {

  .assertScalar(df1, lower = 0, strictLower = TRUE)
  .assertScalar(df2, lower = 0, strictLower = TRUE)

  c(mean     = if (df2 > 2) df2 / (df2 - 2) else NA_real_,
    variance = if (df2 > 4)
      2 * df2^2 * (df1 + df2 - 2) /
      (df1 * (df2 - 2)^2 * (df2 - 4))
    else NA_real_)
}

#' @rdname cont-moments
#' @export
mtri <- function(min = 0, max = 1, mode = 0.5) {

  .assertScalar(min)
  .assertScalar(max)
  .assertScalar(mode)

  if (!(min < mode && mode < max))
    stop("'min', 'mode' and 'max' must satisfy min < mode < max",
         call. = FALSE)

  c(mean     = (min + max + mode) / 3,
    variance = (min^2 + max^2 + mode^2 - 
                  min*max - min*mode - max*mode) / 18)
}


#' @rdname cont-moments
#' @export
mgb2 <- function(shape1 = 1, scale = 1, shape2 = 1, shape3 = 1) {

  .assertScalar(shape1, lower = 0, strictLower = TRUE)
  .assertScalar(scale,  lower = 0, strictLower = TRUE)
  .assertScalar(shape2, lower = 0, strictLower = TRUE)
  .assertScalar(shape3, lower = 0, strictLower = TRUE)

  m <- function(k)
    if (k < shape1 * shape3)
      exp(k * log(scale) + lbeta(shape2 + k / shape1, shape3 - k / shape1) -
            lbeta(shape2, shape3))
    else
      NA_real_

  c(mean     = m(1),
    variance = m(2) - m(1)^2)
}


#' @rdname cont-moments
#' @export
mgengamma <- function(mu = 0, sigma = 1, shape = 1) {

  .assertScalar(mu)
  .assertScalar(sigma, lower = 0, strictLower = TRUE)
  .assertScalar(shape)

  if (.isLnorm(shape))
    return(mlnorm(mu, sigma))

  k <- 1 / shape^2

  # log E(X^j)
  lm <- function(j) {
    h <- j * sigma / shape
    if (k + h <= 0) return(NA_real_)
    j * mu + .lgammaRatio(k, h)
  }

  # expm1: the variance is the small difference of large numbers for a
  # small sigma
  c(mean     = exp(lm(1)),
    variance = exp(2 * lm(1)) * expm1(lm(2) - 2 * lm(1)))
}
