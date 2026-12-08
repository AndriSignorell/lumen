
# == validation helpers for the distribution and moment functions ============
#
# Three helpers cover everything the d-p-q-r and m functions need to check.
# They are deliberately terse: the logical flags (log, lower.tail, log.p) are
# not validated, matching the base R distribution functions.


# A single value within an admissible range.
#
# The moment functions are scalar throughout (they branch on the parameters
# to decide whether a moment exists), and a few distribution functions
# require a scalar too. The numeric, finite and whole-number checks are
# delegated to isNumeric(), which also supplies the tolerance for the latter.
#
# @param x the value to check.
# @param lower,upper bounds of the admissible range.
# @param strictLower,strictUpper whether the respective bound is excluded.
# @param integerValued whether the value must be a whole number.
# @param name the argument name to report; taken from the call by default.
#
# @return `x`, invisibly. Called for the side effect of raising an error.
#
# @noRd
.assertScalar <- function(x, lower = -Inf, upper = Inf,
                          strictLower = FALSE, strictUpper = FALSE,
                          integerValued = FALSE,
                          name = deparse1(substitute(x))) {

  if (length(x) != 1L || !isNumeric(x))
    stop(gettextf("'%s' must be a single finite numeric value", name),
         call. = FALSE)

  if (integerValued && !isNumeric(x, isIntegerValued = TRUE))
    stop(gettextf("'%s' must be a whole number", name), call. = FALSE)

  if ((if (strictLower) x <= lower else x < lower) ||
      (if (strictUpper) x >= upper else x > upper))
    stop(gettextf("'%s' must lie in %s%s, %s%s", name,
                  if (strictLower) "(" else "[",
                  format(lower), format(upper),
                  if (strictUpper) ")" else "]"),
         call. = FALSE)

  invisible(x)
}


# A parameter that must be positive throughout, possibly a vector.
#
# Missing values are passed on rather than rejected, so that they propagate
# to the result as they do in the base R distribution functions.
#
# @noRd
.assertPositive <- function(x, name = deparse1(substitute(x))) {

  if (!is.numeric(x))
    stop(gettextf("'%s' must be numeric", name), call. = FALSE)

  if (any(x <= 0, na.rm = TRUE))
    stop(gettextf("'%s' must be positive", name), call. = FALSE)

  invisible(x)
}


# Bring the 'p' of a quantile function onto the lower-tail probability scale.
#
# The boundary values 0 and 1 are admissible and yield the end points of the
# support; values outside [0, 1] give NaN with a warning, as in base R.
#
# @noRd
.qProb <- function(p, lower.tail = TRUE, log.p = FALSE) {

  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p

  if (any(bad <- !is.na(p) & (p < 0 | p > 1))) {
    warning("NaNs produced")
    p[bad] <- NaN
  }

  p
}


# Recycle named arguments to the length of the longest. As in base R the result
# is empty if one of them is.
#
# @noRd
.recycleArgs <- function(...) {
  args <- list(...)
  len  <- lengths(args)
  n    <- if (any(len == 0L)) 0L else max(len)
  # a vector of NA only is logical
  lapply(args, function(v) rep_len(as.double(v), n))
}


# The function of a distribution, given by prefix and name, e.g. "d" and "norm".
# Looked up where the user would find it, and then in this package, which need
# not be attached.
#
# @noRd
.distFun <- function(prefix, distn, envir) {
  nm  <- paste0(prefix, distn)
  fun <- get0(nm, envir = envir, mode = "function")
  if (is.null(fun)) get(nm, mode = "function") else fun
}


# == arithmetic with logarithms of probabilities ==============================

# log(exp(a) + exp(b))
#
# @noRd
.logSum <- function(a, b) {
  hi <- pmax(a, b)
  ifelse(hi == -Inf, -Inf, hi + log1p(exp(pmin(a, b) - hi)))
}


# log(exp(a) - exp(b)) for a >= b
#
# @noRd
.logDiff <- function(a, b)
  ifelse(a == -Inf, -Inf, a + .log1mexp(pmin(b - a, 0)))


# log(1 - exp(x)) for x <= 0: the logarithm of the complement
#
# @noRd
.log1mexp <- function(x) {
  res <- log1p(-exp(x))
  s   <- !is.na(x) & x > -log(2)
  res[s] <- log(-expm1(x[s]))
  res
}


# The 'p' of a quantile function as the logarithms of both tail probabilities,
# neither of which loses what p had. Out of range gives NaN with a warning.
#
# @noRd
.qLogProb <- function(p, lower.tail = TRUE, log.p = FALSE) {

  bad <- !is.na(p) & (if (log.p) p > 0 else p < 0 | p > 1)
  if (any(bad)) {
    warning("NaNs produced", call. = FALSE)
    p[bad] <- NaN
  }

  this  <- if (log.p) p else log(p)
  other <- if (log.p) .log1mexp(p) else log1p(-p)

  if (lower.tail) list(lower = this, upper = other)
  else            list(lower = other, upper = this)
}


# A probability as requested, given the logarithms of both tails
#
# @noRd
.pTail <- function(lower, upper, lower.tail = TRUE, log.p = FALSE) {
  res <- if (lower.tail) lower else upper
  if (log.p) res else exp(res)
}


# log(Gamma(k + h) / Gamma(k)) - h * log(k), for whole h the sum of
# log(1 + i/k), i = 0, ..., h - 1. Stirling's formula and its error avoid the
# huge terms that cancel in lgamma() for large k.
#
# @noRd
.lgammaRatio <- function(k, h) {
  res <- (k + h - 0.5) * log1p(h / k) - h + .stirlingError(k + h) -
    .stirlingError(k)
  res[h == 0 | k == Inf] <- 0
  res
}


# lgamma(k) minus Stirling's (k - 1/2) log(k) - k + log(2 pi)/2
#
# @noRd
.stirlingError <- function(k) {
  i   <- 1 / k
  res <- i * (1/12 - i^2 * (1/360 - i^2 * (1/1260 - i^2 / 1680)))
  s   <- !is.na(k) & k < 15
  res[s] <- lgamma(k[s]) - ((k[s] - 0.5) * log(k[s]) - k[s] + 0.5 * log(2 * pi))
  res
}


# The logarithm of gamma variates, without the underflow of rgamma() for
# small shapes
#
# @noRd
.rlgamma <- function(n, shape) {
  shape <- rep_len(shape, n)
  log(rgamma(n, shape + 1)) + log(runif(n)) / shape
}


# Some units in the last place of the logarithm of a probability
#
# @noRd
.logFuzz <- function(l)
  8 * .Machine$double.eps * ifelse(is.finite(l), pmax(1, abs(l)), 0)


# Corrects the quantiles x of a discrete distribution, if the rounding of p has
# carried it beyond the step it belongs to: the preceding whole number is
# taken, if it reaches p up to rounding. Continuous distributions are left
# alone, recognized by having probability between the whole numbers.
#
# @param x the quantiles.
# @param logP function(x) for the log probability of the tail in use.
# @param l the log probability that x was determined from.
# @param lower.tail the tail in use.
#
# @noRd
.stepBack <- function(x, logP, l, lower.tail) {

  x1 <- x - 1
  l1 <- logP(x1)

  reached <- if (lower.tail) l1 >= l - .logFuzz(l) else l1 <= l + .logFuzz(l)
  # p = 0 and 1 are not rounded
  isStep <- is.finite(x) & x == round(x) & is.finite(l) & l < 0 &
    l1 == logP(x - 0.5)

  ifelse(isStep %in% TRUE & reached %in% TRUE, x1, x)
}
