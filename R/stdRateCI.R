
#' Confidence Intervals for Directly Standardized Rates
#'
#' `stdRateCI()` computes directly standardized event rates, such as age and
#' sex standardized incidence, prevalence or mortality, with confidence
#' intervals. The same calculation extrapolates counts from a stratified
#' sample to a population of known structure.
#'
#' Each element of `x`, `n` and `std` describes one stratum, e.g. one
#' combination of age class and sex. The counts are assumed to be independent
#' with \eqn{X_i \sim \mathrm{Poisson}(n_i\lambda_i)}. The standardized rate is
#' the weighted sum
#' \deqn{\hat{\theta} = \sum_i w_i x_i, \quad
#'   w_i = \frac{s_i}{n_i \sum_j s_j}}{sum(w * x), w = std / (n * sum(std))}
#' with the standard population \eqn{s_i}. With `output = "count"` the result
#' is multiplied by \eqn{\sum_j s_j}. If `std` is the target population, this
#' is the number of events to be expected there,
#' \eqn{\sum_i x_i s_i / n_i}.
#'
#' **Fay-Feuer** (default):
#' The gamma interval of Fay and Feuer (1997). With a single stratum it is the
#' exact Garwood interval, see [poissonCI()]. It retains at least the nominal
#' coverage in all known cases, and is conservative if the weights vary a lot.
#'
#' **Tiwari**:
#' The modification by Tiwari, Clegg and Zou (2006). The upper limit uses the
#' average instead of the largest weight, which gives a shorter interval. The
#' lower limit is that of Fay and Feuer.
#'
#' **Wald**:
#' The normal approximation with variance \eqn{\sum_i w_i^2 x_i}, adequate for
#' large counts only.
#'
#' @section Population or process?:
#' By default the interval refers to the underlying rate, the observed
#' population being one realization of it. This is the usual view in
#' epidemiology, and the appropriate one for comparing regions or years.
#'
#' With `fpc = TRUE` the interval refers to the number of cases that actually
#' exist in the finite population `std`, of which the `n` are a sample drawn
#' without replacement. Only the unobserved remainder is uncertain. This
#' applies to persons with at most one event each, as for a prevalence: `x`,
#' `n` and `std` must be whole numbers with `x <= n <= std`, and `std` the real
#' population, not a standard population.
#'
#' With a single stratum, strata observed completely apart, this is the exact
#' hypergeometric interval of [hyperCI()], method `"clopper-pearson"`. With
#' several strata the number of unobserved cases is described by a negative
#' binomial distribution, the discrete counterpart of the gamma distribution
#' of Fay and Feuer: every case is taken to be observed with probability
#' \eqn{n_i/s_i}, the moments are summed over the strata, and the upper limit
#' allows for one more case in the stratum with the largest weight. There
#' is no proof that this retains the nominal coverage. It did so in all the
#' scenarios examined, by calculation for two and by simulation for up to 20
#' strata, with 95% intervals, sampling fractions from 3% to 100% and mostly
#' rare conditions. There the intervals tended to be too wide.
#' `"tiwari"` and `"wald"` are not available, as they can fall far
#' below the nominal coverage here.
#'
#' In both cases the observed are taken to be a random sample of their
#' stratum. Selection within the strata, e.g. by choice of the insurer, is not
#' covered by the interval.
#'
#' @param x number of events per stratum, non-negative integers.
#' @param n population or person-time per stratum, positive numbers.
#' @param std standard population per stratum, non-negative numbers. Only
#' the proportions matter for a rate. A single set of strata is recycled over
#' all `groups`, provided that these list the strata in the same order.
#' @param groups optional vector, as long as `x`, defining the groups (e.g.
#' regions or years) for which separate rates are computed.
#' @param conf.level confidence level, defaults to 0.95.
#' @param sides a character string specifying the side of the confidence
#' interval, must be one of `"two.sided"` (default), `"left"` or
#' `"right"`. `"left"` reports the lower limit and opens the upper one to
#' `Inf`, `"right"` reports the upper limit and opens the lower one to 0. With
#' `fpc` the open side ends at what the sample leaves possible: at least the
#' cases observed, at most these and all persons not observed.
#' @param method character string specifying which method to use; this can be
#' one out of: `"fay-feuer"` (default), `"tiwari"` and `"wald"`. See details.
#' @param fpc logical, should a finite population correction be applied?
#' Defaults to `FALSE`. See section Population or process.
#' @param output one of `"rate"` (default) or `"count"`, the latter for the
#' number of events in the population `std`.
#'
#' @return Without `groups`, a named numeric vector with elements:
#' \describe{
#'   \item{`est`}{standardized rate or extrapolated count.}
#'   \item{`lci`}{lower confidence interval bound.}
#'   \item{`uci`}{upper confidence interval bound.}
#' }
#' With `groups`, a data frame with one row per group and the columns `est`,
#' `lci`, `uci`, `groups`, and the totals `x` and `n` of the group. The result
#' for a group with missing values is `NA`.
#'
#' @references
#' Fay, M. P. and Feuer, E. J. (1997) Confidence intervals for directly
#' standardized rates: a method based on the gamma distribution. *Statistics
#' in Medicine*, **16**(7), pp. 791-801.
#'
#' Tiwari, R. C., Clegg, L. X. and Zou, Z. (2006) Efficient interval
#' estimation for age-adjusted cancer rates. *Statistical Methods in Medical
#' Research*, **15**(6), pp. 547-569.
#'
#' @seealso [poissonCI()] for crude rates, and for indirectly standardized
#' ones (SMR) with the expected count as `n`, [poissonRatioCI()]
#'
#' @examples
#'
#' d <- data.frame(
#'   age = c("<60", "60-69", "70-79", "80+"),
#'   x   = c(12, 85, 240, 190),             # cases
#'   n   = c(90000, 18000, 12000, 6000),    # insured persons
#'   std = c(6.6e6, 1.0e6, 7.5e5, 4.8e5)    # whole population
#' )
#'
#' # standardized prevalence per 100'000
#' with(d, stdRateCI(x, n / 1e5, std))
#'
#' # number of cases in the whole population
#' with(d, stdRateCI(x, n, std, output = "count"))
#'
#' # ... as a fixed, finite population
#' with(d, stdRateCI(x, n, std, output = "count", fpc = TRUE))
#'
#' # several regions
#' dd <- rbind(cbind(d, region = "A"),
#'             transform(d, x = c(8, 40, 150, 160), region = "B"))
#' with(dd, stdRateCI(x, n, std, groups = region))
#'
#' @family ci.proportion
#' @concept confidence-interval
#' @concept rate
#' @concept standardization
#'
#' @export
stdRateCI <- function(x, n, std, groups = NULL,
                      conf.level = 0.95,
                      sides = c("two.sided", "left", "right"),
                      method = c("fay-feuer", "tiwari", "wald"),
                      fpc = FALSE,
                      output = c("rate", "count")) {

  sides  <- match.arg(sides)
  method <- match.arg(method)
  output <- match.arg(output)
  checkFlag(fpc)
  .checkSidedLevel(conf.level, sides)

  len <- length(x)
  if (len == 0L)
    stop("'x' must not be empty")
  if (length(n) != len)
    stop("'x' and 'n' must have the same length")
  if (!is.null(groups)) {
    if (length(groups) != len)
      stop("'groups' must have the same length as 'x'")
    if (anyNA(groups))
      stop("'groups' must not contain missing values")
  }

  # std is recycled over complete sets of strata only: recycling within a
  # group would standardize to something the caller did not supply
  if (length(std) != len) {
    if (is.null(groups) || length(std) == 0L ||
        any(tabulate(match(groups, unique(groups))) != length(std)) ||
        any(rep(groups[seq(1L, len, by = length(std))],
                each = length(std)) != groups))
      stop("'std' must have the same length as 'x', or hold one set of ",
           "strata that is complete and contiguous in every group")
    std <- rep(std, length.out = len)
  }

  .checkStrata <- function(v, name, ok, what) {
    if (is.logical(v) && all(is.na(v))) v <- as.numeric(v)
    if (!is.numeric(v) || !all(ok(v[!is.na(v)])) || any(is.infinite(v)))
      stop(gettextf("'%s' must contain %s", name, what),
           call. = FALSE, domain = NA)
    as.double(v)
  }

  x   <- .checkStrata(x, "x", function(v) v >= 0 & v == round(v),
                      "non-negative integers")
  n   <- .checkStrata(n, "n", function(v) v > 0, "positive finite numbers")
  std <- .checkStrata(std, "std", function(v) v >= 0,
                      "non-negative finite numbers")

  if (fpc) {
    if (method != "fay-feuer")
      stop("with 'fpc' only method \"fay-feuer\" is available")
    if (any(n != round(n), std != round(std), na.rm = TRUE))
      stop("with 'fpc' the numbers of persons 'n' and 'std' must be whole")
    if (any(x > n, n > std, na.rm = TRUE))
      stop("with 'fpc' every stratum needs 'x' <= 'n' <= 'std'")
  }

  fun <- function(i)
    .stdRateCI(x[i], n[i], std[i], conf.level, sides, method, fpc, output)

  if (is.null(groups))
    return(fun(seq_len(len)))

  idx <- split(seq_len(len), groups, drop = TRUE)
  res <- t(vapply(idx, fun, numeric(3)))

  data.frame(res,
             groups = if (is.factor(groups))
                        factor(names(idx), levels = levels(groups))
                      else sort(unique(groups)),
             x = vapply(idx, function(i) sum(x[i]), numeric(1)),
             n = vapply(idx, function(i) sum(n[i]), numeric(1)),
             row.names = NULL)
}


# == internal helper functions ==============================================

# one group; arguments are validated
#' @noRd
.stdRateCI <- function(x, n, std, conf.level, sides, method, fpc, output) {

  if (anyNA(x) || anyNA(n) || anyNA(std))
    return(c(est = NA_real_, lci = NA_real_, uci = NA_real_))

  if (sum(std) == 0)
    stop("'std' must not be zero in all strata", call. = FALSE)

  # a stratum without standard population does not enter the rate, nor the
  # average weight of the Tiwari limit
  keep <- std > 0
  x <- x[keep]; n <- n[keep]; std <- std[keep]

  w   <- std / n
  est <- sum(w * x)

  a <- if (sides == "two.sided") (1 - conf.level) / 2 else 1 - conf.level

  if (fpc) {

    ci <- .fpcBounds(x, n, std, a)
    # the open side ends at what the observed persons leave possible
    lo <- sum(x)
    hi <- sum(x) + sum(std - n)

  } else {

    v <- sum(w^2 * x)

    # gamma with the given mean and variance; a point mass for variance 0
    qg <- function(p, m, v)
      if (v <= 0) m else stats::qgamma(p, shape = m^2 / v, scale = v / m)

    ci <- switch(method,
      "fay-feuer" = c(qg(a, est, v),
                      qg(1 - a, est + max(w), v + max(w^2))),
      "tiwari"    = c(qg(a, est, v),
                      qg(1 - a, est + mean(w), v + mean(w^2))),
      "wald"      = est + c(-1, 1) * stats::qnorm(1 - a) * sqrt(v))

    lo <- 0
    hi <- Inf
  }

  res <- c(est = est, applySides(ci, sides, lo = lo, hi = hi))

  if (output == "rate") res <- res / sum(std)
  res
}


# Bounds at error a per side for the number of cases in a finite population,
# of which n in every stratum have been drawn without replacement
#' @noRd
.fpcBounds <- function(x, n, std, a) {

  # in a census stratum nothing is unknown
  open  <- n < std
  known <- sum(x[!open])
  x <- x[open]; n <- n[open]; std <- std[open]

  if (!any(open))
    return(c(known, known))

  if (sum(open) == 1L)
    return(known + unname(.hyperCI.exact(x, n, std, alpha = 2 * a)))

  # The unobserved cases U. If a case is observed with probability f = 1/w,
  # inverting Bin(T, f) for the total T of one stratum gives U the quantiles
  # of NegBin(x, f) and NegBin(x + 1, f), with mean x(w - 1) and variance
  # xw(w - 1). A gamma with the same moments is not good enough: with f close
  # to 1 its upper limit is below 1, i.e. it excludes the single case missed.
  # The additional case is put into the stratum with the largest weight. An
  # average over the strata would be diluted by those almost completely
  # observed.
  w <- std / n
  m <- sum(x * (w - 1))
  v <- sum(x * w * (w - 1))

  ci <- known + sum(x) +
    c(.qnbinomMV(a, m, v),
      .qnbinomMV(1 - a, m + max(w - 1), v + max(w * (w - 1))))

  # not more than everybody who was not observed
  pmin(ci, known + sum(x) + sum(std - n))
}


# quantile of the negative binomial with given mean and variance (v >= m)
#' @noRd
.qnbinomMV <- function(p, m, v) {
  if (m <= 0)
    0
  else if (v - m < 1e-9 * m)            # its limit
    stats::qpois(p, m)
  else
    stats::qnbinom(p, size = m^2 / (v - m), prob = m / v)
}
