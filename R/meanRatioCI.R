
#' Confidence Interval for the Ratio of Two Means
#'
#' Calculates the confidence interval for the ratio of two means, such as the
#' relative costs of two groups, for independent or paired samples.
#'
#' The estimate is \eqn{\hat\theta = \bar{x}/\bar{y}}, for paired samples as
#' well: it is the ratio of the means, not the mean of the individual ratios.
#' The variances of the samples are not assumed to be equal.
#'
#' **Fieller** (default):
#' The set of all \eqn{\theta} for which \eqn{\bar{x} - \theta\bar{y}} does not
#' differ significantly from 0 (Fieller, 1954). For independent samples the
#' degrees of freedom are those of Satterthwaite, evaluated at
#' \eqn{\hat\theta}. If \eqn{\bar{y}} does not differ significantly from 0, this
#' set is not an interval; the bounds are `NA`, with a warning.
#'
#' **Wald-log**:
#' The delta method on the logarithmic scale, for positive means only.
#'
#' **Boot**:
#' Bootstrap intervals, see [boot::boot.ci()]. Independent samples are drawn
#' separately, paired ones by pairs. The default type is `"bca"`. If the
#' mean of `y` is 0 in a bootstrap sample, as can happen with few users of a
#' service, the bounds are `NA`, with a warning.
#'
#' Costs are typically very skewed. In large samples the first two methods
#' are still reliable, as they require normality of the means only. With a
#' few hundred observations or less and a heavy tail, all of the methods tend
#' to fall below the nominal coverage.
#'
#' @param x,y numeric vectors of data values. The mean of `y` is the
#' denominator.
#' @param conf.level confidence level of the interval.
#' @param sides a character string specifying the side of the confidence
#' interval, must be one of `"two.sided"` (default), `"left"` or
#' `"right"`. `"left"` reports the lower limit and opens the upper one to
#' `Inf`. `"right"` reports the upper limit and opens the lower one to 0, or
#' to `-Inf` if there are negative values.
#' @param method character string specifying which method to use; this can be
#' one out of: `"fieller"` (default), `"wald-log"` and `"boot"`. See details.
#' @param paired logical, are the samples paired? Defaults to `FALSE`.
#' @param na.rm logical. Should missing values be removed? In paired samples
#' this applies to the pairs. Defaults to `FALSE`, in which case a missing
#' value gives `NA`.
#' @param \dots bootstrap arguments `R`, `type`, `parallel` and `ncpus` for
#' the method `"boot"`.
#'
#' @return A named numeric vector with elements:
#' \describe{
#'   \item{`est`}{ratio of the means, mean(x)/mean(y).}
#'   \item{`lci`}{lower confidence interval bound.}
#'   \item{`uci`}{upper confidence interval bound.}
#' }
#'
#' @references
#' Fieller, E. C. (1954) Some problems in interval estimation. *Journal of the
#' Royal Statistical Society, Series B*, **16**(2), pp. 175-185.
#'
#' @seealso [meanDiffCI()], [meanCI()], [madRatioCI()]
#'
#' @examples
#'
#' set.seed(1)
#' cases    <- rgamma(400, shape = 0.8, scale = 15000)
#' controls <- rgamma(400, shape = 0.8, scale = 10000)
#'
#' meanRatioCI(cases, controls)
#' meanRatioCI(cases, controls, method = "wald-log")
#' meanRatioCI(cases, controls, method = "boot", R = 499)
#'
#' # 1:1 matched pairs
#' meanRatioCI(cases, controls, paired = TRUE)
#'
#' @family ci.location
#' @concept confidence-interval
#' @concept location
#'
#' @export
meanRatioCI <- function(x, y,
                        conf.level = 0.95,
                        sides = c("two.sided", "left", "right"),
                        method = c("fieller", "wald-log", "boot"),
                        paired = FALSE,
                        na.rm = FALSE,
                        ...) {

  sides  <- match.arg(sides)
  method <- match.arg(method)
  .checkSidedLevel(conf.level, sides)
  checkFlag(paired)
  checkFlag(na.rm)

  if (is.logical(x) && all(is.na(x))) x <- as.numeric(x)
  if (is.logical(y) && all(is.na(y))) y <- as.numeric(y)
  if (!is.numeric(x) || !is.numeric(y))
    stop("'x' and 'y' must be numeric")
  if (any(is.infinite(x)) || any(is.infinite(y)))
    stop("'x' and 'y' must be finite")
  if (paired && length(x) != length(y))
    stop("paired samples must have the same length")

  if (method == "boot")
    args <- .extractBootArgs(list(...),
                             types = c("norm", "basic", "perc", "bca"))

  res <- c(est = NA_real_, lci = NA_real_, uci = NA_real_)

  if (anyNA(x) || anyNA(y)) {
    if (!na.rm) return(res)
    if (paired) {
      ok <- complete.cases(x, y)
      x <- x[ok]
      y <- y[ok]
    } else {
      x <- x[!is.na(x)]
      y <- y[!is.na(y)]
    }
  }

  nx <- length(x)
  ny <- length(y)
  if (nx == 0L || ny == 0L) return(res)

  mx <- mean(x)
  my <- mean(y)

  noCI <- function(msg) {
    warning(msg, "; no interval computed", call. = FALSE)
    res
  }

  if (my == 0)
    return(noCI("the mean of 'y' is 0"))

  res["est"] <- est <- mx / my

  if (nx < 2L || ny < 2L)
    return(noCI("at least two observations per sample are needed"))

  level <- if (sides == "two.sided") conf.level else 2 * conf.level - 1
  p     <- (1 + level) / 2

  # variances and covariance of the two means
  vx  <- stats::var(x) / nx
  vy  <- stats::var(y) / ny
  cxy <- if (paired) stats::cov(x, y) / nx else 0

  if (vx == 0 && vy == 0)
    return(noCI("the data are constant"))

  if (method == "fieller") {

    # a constant 0 in the numerator leaves the variance of y only
    df <- if (paired) nx - 1
          else if (vx == 0 && est == 0) ny - 1
          else (vx + est^2 * vy)^2 /
            (vx^2 / (nx - 1) + est^4 * vy^2 / (ny - 1))
    q  <- stats::qt(p, df)^2

    # qa * theta^2 - 2 * qb * theta + qc <= 0
    qa <- my^2 - q * vy
    qb <- mx * my - q * cxy
    qc <- mx^2 - q * vx

    if (qa <= 0)
      return(noCI("the mean of 'y' does not differ significantly from 0"))

    ci <- (qb + c(-1, 1) * sqrt(max(qb^2 - qa * qc, 0))) / qa

  } else if (method == "wald-log") {

    if (mx <= 0 || my <= 0)
      return(noCI("method \"wald-log\" needs positive means"))

    s  <- sqrt(max(vx / mx^2 + vy / my^2 - 2 * cxy / (mx * my), 0))
    ci <- est * exp(c(-1, 1) * stats::qnorm(p) * s)

  } else {

    b <- if (paired)
      boot::boot(cbind(x, y),
                 function(d, i) mean(d[i, 1L]) / mean(d[i, 2L]),
                 R = args$R, parallel = args$parallel, ncpus = args$ncpus)
    else {
      # the grouping is fixed, strata keep the sample sizes
      g <- rep(1:2, c(nx, ny))
      boot::boot(c(x, y),
                 function(v, i) {
                   v <- v[i]
                   mean(v[g[i] == 1L]) / mean(v[g[i] == 2L])
                 },
                 strata = g,
                 R = args$R, parallel = args$parallel, ncpus = args$ncpus)
    }

    # a resample whose denominator is 0: the ratio is unbounded, as in
    # Fieller's case. Leaving these out would cut off the upper tail.
    nbad <- sum(!is.finite(b$t))
    if (nbad > 0L)
      return(noCI(gettextf(
        "the mean of 'y' is 0 in %d of %d bootstrap samples", nbad, args$R)))

    # Influence values for "bca". boot.ci() would estimate them by a
    # regression, which fails with fewer replicates than observations.
    L <- if (paired) (x - est * y) / my
         else c((x - mx) / nx, -est * (y - my) / ny) / my

    # all replicates equal: the interval is a point, boot.ci() has none
    ci <- if (all(b$t == est)) c(est, est)
          else .bootCIBounds(
            boot::boot.ci(b, conf = level, type = args$type, L = L), args$type)
  }

  lo <- if (min(x) >= 0 && min(y) >= 0) 0 else -Inf

  c(est = est, applySides(ci, sides, lo = lo, hi = Inf))
}
