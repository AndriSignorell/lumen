
#' Confidence Interval for Any Quantile 
#' 
#' Calculates the confidence interval for any quantile. Although bootstrapping
#' might be a good approach for getting senisble confidence intervals there's
#' sometimes need to have a nonparameteric alternative. This function offers
#' one. 
#' 
#' The `"exact"` method searches the order statistics near the binomial
#' quantiles for the interval whose coverage is closest to, but not below,
#' `conf.level`; the achieved coverage is reported. \cr The boot confidence interval type is
#' calculated by means of [boot::boot.ci()] with default type
#' `"bca"`, or `"perc"` if there are more observations than replicates `R`.
#'
#' `method = "hd"` uses the Harrell-Davis estimator (Harrell & Davis 1982)
#' instead of the sample quantile, both for the point estimate in `est`
#' and for the interval. The estimator is a weighted average of all order
#' statistics, see `DescToolsX::quantileX(type = "hd")`. The interval is
#' the bootstrap distribution of the estimator, by default the percentile
#' interval (Wilcox's `qcipb()`, which he recommends for all levels and
#' in particular with tied values; Wilcox 2022, sec. 4.5). The weights of
#' the order statistics depend only on \eqn{n} and `probs`, so they are
#' computed once and each resample costs one sort. `type` may be `"perc"`
#' (default), `"basic"`, `"norm"` or `"bca"`; `R` defaults to 999.
#' At `probs` 0 and 1 the estimate is the sample extreme and no bootstrap
#' interval exists; `lci` and `uci` are `NA` there.
#'
#' With `weights` the estimate is the weighted quantile, i.e. the smallest
#' value at which the weighted empirical distribution function reaches
#' `probs` (type 2 of [quantile()], averaging at the steps). The interval is
#' that of Woodruff (1952): an interval for the distribution function at the
#' quantile is translated to the scale of `x`. As in the unweighted
#' `"exact"` method the interval for the distribution function is the binomial
#' one, with the sample size replaced by the effective one. The effective
#' sample size is \eqn{F(1-F)/V}, with \eqn{V} the linearized variance of the
#' weighted proportion \eqn{F}. If the weights are unrelated to `x`, this is
#' about Kish's \eqn{(\sum w)^2/\sum w^2}, otherwise it differs between the
#' quantiles. Note that the weights are taken as sampling weights,
#' i.e. inverse selection probabilities, and only their proportions matter;
#' they are not frequencies. Clusters and strata are not accounted for. If the
#' weights have been calibrated to known population totals, the interval is
#' mostly somewhat too wide. `method = "boot"` resamples the observations
#' together with their weights; `"hd"` does not support weights.
#' 
#' @param x a (non-empty) numeric vector of data values.
#' @param conf.level confidence level of the interval.
#' @param sides a character string specifying the side of the confidence
#' interval, must be one of `"two.sided"` (default), `"left"` or
#' `"right"` (abbreviations allowed). \cr`"left"` would be analogue
#' to a `"greater"` hypothesis in a `t.test`.
#' @param method defining the type of interval that should be calculated (one
#' out of `"exact"`, `"boot"`, `"hd"`, `"woodruff"`). Default is `"exact"`,
#' with `weights` it is `"woodruff"`. See Details.
#' @param probs numeric vector of probabilities with values in \emph{\verb{[0,1]}}.
#' Values up to `2e-14` outside that range are accepted and moved to the
#' nearby endpoint.
#' @param weights optional numeric vector of non-negative sampling weights,
#' as long as `x`. See Details.
#' @param na.rm logical. Should missing values be removed? Defaults to
#' `FALSE`.
#' @param \dots bootstrap arguments for the methods `"boot"` and `"hd"`:
#' `R`, `type`, `parallel` and `ncpus`. See [boot::boot.ci()] for details.
#' 
#' @return A numeric matrix with one row per element of `probs` and
#' columns:
#' \describe{
#'   \item{`est`}{estimated quantile: the sample quantile (type 7 of
#'     [quantile()]), with `method = "hd"` the Harrell-Davis estimate.}
#'   \item{`lci`}{lower confidence interval bound.}
#'   \item{`uci`}{upper confidence interval bound.}
#' }
#' 
#' For the `"exact"` method, the attribute
#' `conf.level` reports the achieved coverage (which may differ from the
#' requested level). With `weights` the attribute `nEff` holds the effective
#' sample size for each element of `probs` (method `"woodruff"` only).
#'  
#' @examples
#' 
#' x <- mtcars$mpg
#' quantileCI(x, probs=0.25, na.rm=TRUE)
#' 
#' quantileCI(x, na.rm=TRUE)
#' quantileCI(x, conf.level=0.99, na.rm=TRUE)
#' 
#' # multiple probs
#' quantileCI(1:100, method="exact" , probs = c(0.25, 0.75, .80, 0.95))
#' quantileCI(1:100, method="boot" , probs = c(0.25, 0.75, .80, 0.95))
#'
#' # Harrell-Davis estimator with percentile bootstrap interval
#' set.seed(1)
#' quantileCI(x, method = "hd", probs = c(0.1, 0.5, 0.9))
#'
#' # works with ties, where the exact interval is conservative
#' set.seed(1)
#' quantileCI(round(x), method = "hd", probs = 0.5, R = 1999)
#'
#' # sampling weights
#' set.seed(1)
#' w <- runif(length(x), 1, 10)
#' quantileCI(x, probs = c(0.25, 0.5, 0.75), weights = w)
#'
#' @references
#' Harrell, F. E. and Davis, C. E. (1982). A new distribution-free quantile
#' estimator. *Biometrika*, 69(3), 635–640. \doi{10.1093/biomet/69.3.635}
#'
#' Wilcox, R. R. (2022) *Introduction to Robust Estimation and Hypothesis
#' Testing*, 5th ed. Academic Press.
#'
#' Woodruff, R. S. (1952). Confidence intervals for medians and other position
#' measures. *Journal of the American Statistical Association*, 47(260),
#' 635-646.
#'
#' @seealso `DescToolsX::quantileX`, [quantile()],
#' 
#' @family ci.location  
#' @concept confidence-interval  
#' @concept quantile
#'
#'
#'
#' @export
quantileCI <- function(x,
                       conf.level = 0.95,
                       sides = c("two.sided", "left", "right"),
                       method = c("exact", "boot", "hd", "woodruff"),
                       probs = seq(0, 1, .25),
                       na.rm = FALSE,
                       ...,
                       weights = NULL) {
  
  # resolved here, as the default depends on the weights
  method <- .quantileCIMethod(method, missing(method), weights)

  if (!is.null(weights))
    .checkSamplingWeights(weights, x)

  if (na.rm) {
    if (is.null(weights)) {
      x <- na.omit(x)
    } else {
      ok <- complete.cases(x, weights)
      x <- x[ok]
      weights <- weights[ok]
    }
  }
  
  if (anyNA(x) || anyNA(weights))
    stop(
      "missing values and NaN's not allowed if 'na.rm' is FALSE"
    )
  
  if (!is.numeric(x))
    stop("'x' must be numeric")
  
  if (length(x) < 2)
    stop("Need at least two observations")
  
  if (any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1))
    stop("'probs' must contain values in [0, 1]")
  
  sides <- match.arg(
    sides,
    choices = c("two.sided", "left", "right"),
    several.ok = FALSE
  )

  .checkSidedLevel(conf.level, sides)
  
  if (!is.null(weights))
    return(.quantileCI.weighted(x, weights, probs, conf.level, sides,
                                method, ...))

  r <- switch(
    
    method,
    
    exact = {
      
      rr <- lapply(
        
        probs,
        
        function(p)
          .quantileCI.exact(
            x,
            prob = p,
            conf.level = conf.level,
            sides = sides
          )
      )
      
      coverage <- sapply(
        rr,
        function(z)
          attr(z, "conf.level")
      )
      
      rr <- do.call(rbind, rr)
      
      attr(rr, "conf.level") <- coverage
      
      rr
    },
    
    boot = {
      
      .quantileCI.boot(
        x,
        probs = probs,
        conf.level = conf.level,
        sides = sides,
        ...
      )
    },

    hd = {

      .quantileCI.hd(
        x,
        probs = probs,
        conf.level = conf.level,
        sides = sides,
        ...
      )
    }
  )

  qq <- if (method == "hd")
    setNames(.hdQuantile(x, probs),
             names(quantile(0, probs = probs, names = TRUE)))
  else
    quantile(
      x,
      probs = probs,
      na.rm = FALSE
    )
  
  res <- cbind(est = qq, r)
  
  colnames(res) <- c("est", "lci", "uci")
  
  # report the conf.level which can deviate from the required one
  if (method == "exact")
    attr(res, "conf.level") <- attr(r, "conf.level")
  
  res
}



# == internal helper functions ==============================================

.quantileCI.exact <- function(x,
                              prob,
                              conf.level = 0.95,
                              sides = c("two.sided", "left", "right")) {
  
  # Near-symmetric distribution-free confidence interval
  # for a quantile `q`.
  
  # https://stats.stackexchange.com/questions/99829/
  # how-to-obtain-a-confidence-interval-for-a-percentile
  
  # Search over a small range of upper and lower order
  # statistics for the closest coverage to 1-alpha
  # (but not less than it, if possible).
  
  n <- length(x)
  
  alpha <- 1 - conf.level
  
  if (sides == "two.sided") {
    
    u <- qbinom(
      p = 1 - alpha / 2,
      size = n,
      prob = prob
    ) + (-2:2) + 1
    
    l <- qbinom(
      p = alpha / 2,
      size = n,
      prob = prob
    ) + (-2:2)
    
    # order statistic 0 resp. n + 1 is the open end of the support; its
    # coverage term pbinom(0 - 1) = 0 resp. pbinom(n) = 1 is already right,
    # only the value must not be looked up (s[0] is numeric(0))
    u[u > n] <- Inf
    l[l < 1] <- -Inf
    
    coverage <- outer(
      l,
      u,
      function(a, b)
        pbinom(b - 1, n, prob = prob) -
        pbinom(a - 1, n, prob = prob)
    )
    
    if (max(coverage) < 1 - alpha) {
      
      i <- which(coverage == max(coverage))
      
    } else {
      
      i <- which(
        coverage ==
          min(coverage[coverage >= 1 - alpha])
      )
    }
    
    # minimal difference
    i <- i[1]
    
    # order statistics and the actual coverage
    u <- rep(u, each = 5)[i]
    l <- rep(l, 5)[i]
    
    coverage <- coverage[i]
    
  } else if (sides == "left") {

    # X_(l) <= q  <=>  Bin(n, prob) >= l
    l <- qbinom(p = alpha, size = n, prob = prob)
    u <- Inf

    coverage <- 1 - pbinom(q = l - 1, size = n, prob = prob)

    if (l < 1) l <- -Inf

  } else if (sides == "right") {

    # X_(u) >= q  <=>  Bin(n, prob) <= u - 1. The upper index was one
    # short (u = qbinom(1 - alpha)) and the coverage was reported as
    # pbinom(u) - the bound fell below the requested level while the
    # attribute claimed otherwise (n = 20, median: 0.942 vs 0.979).
    l <- -Inf
    u <- qbinom(p = 1 - alpha, size = n, prob = prob) + 1

    coverage <- pbinom(q = u - 1, size = n, prob = prob)

    if (u > n) u <- Inf
  }

  # get the values; an infinite index stands for the open end itself
  idx <- c(l, u)
  fin <- is.finite(idx)

  s <- if (prob %notin% c(0, 1) && any(fin))
    sort(x, partial = idx[fin])
  else
    sort(x)

  val <- idx
  val[fin] <- s[idx[fin]]

  res <- c(lci = val[1L], uci = val[2L])

  attr(res, "conf.level") <- coverage
  
  if (sides == "left") {
    
    res[2] <- Inf
    
  } else if (sides == "right") {
    
    res[1] <- -Inf
  }
  
  res
}


.quantileCI.boot <- function(x,
                             probs,
                             conf.level = 0.95,
                             sides = c("two.sided", "left", "right"),
                             ...) {
  
  if (sides != "two.sided")
    conf.level <- 1 - 2 * (1 - conf.level)
  
  args <- .extractBootArgs(list(...), n = length(x))
  
  res <- t(sapply(
    
    probs,
    
    function(p) {
      
      boot.fun <- boot::boot(
        
        x,
        
        function(x, d)
          quantile(
            x[d],
            probs = p,
            na.rm = FALSE
          ),
        
        R        = args$R,
        parallel = args$parallel,
        ncpus    = args$ncpus
      )
      
      ci <- boot::boot.ci(
        boot.fun,
        conf = conf.level,
        type = args$type,
        L    = .bootInfluence(boot.fun, args$type)
      )
      
      bnd <- .bootCIBounds(ci, args$type)

      c(lci = bnd[1L], uci = bnd[2L])
    }
  ))
  
  # .quantileCI.exact() clips one side to +-Inf internally for one-sided
  # requests; do the same here for consistency (boot.ci() only ever
  # returns a proper two-sided-style interval, even at the doubled
  # conf.level used above)
  if (sides == "left") {
    res[, "uci"] <- Inf
  } else if (sides == "right") {
    res[, "lci"] <- -Inf
  }
  
  res
}



# Percentile (or other) bootstrap interval of the Harrell-Davis estimator,
# all probs from ONE set of resamples. The weight matrix is computed once:
# the HD weights depend on n and p only, so a replicate costs a sort and a
# crossprod. A statistic called with a different sample size - the
# jackknife inside boot.ci(type = "bca") - falls back to the full
# computation.
.quantileCI.hd <- function(x,
                           probs,
                           conf.level = 0.95,
                           sides = c("two.sided", "left", "right"),
                           ...) {

  if (sides != "two.sided")
    conf.level <- 1 - 2 * (1 - conf.level)

  args <- .extractBootArgs(list(...),
                           types = c("norm", "basic", "perc", "bca"),
                           default = "perc")

  n <- length(x)
  W <- vapply(probs, function(p) .hdWeights(n, p), numeric(n))
  dim(W) <- c(n, length(probs))

  stat <- function(v, i) {
    y <- sort.int(v[i])
    if (length(y) == n) drop(crossprod(W, y)) else .hdQuantile(y, probs)
  }

  b <- boot::boot(x, stat,
                  R        = args$R,
                  parallel = args$parallel,
                  ncpus    = args$ncpus)

  # At probs 0 and 1 the estimate is the sample extreme, no replicate can
  # fall on its far side, and BCa fails ("estimated adjustment 'w' is
  # infinite"); the other types return an interval that cannot cover the
  # population extreme. Either way: NA. No warning - the default probs
  # include both ends, and a warning on every default call is noise.
  res <- t(vapply(seq_along(probs), function(j) {
    if (probs[j] <= 0 || probs[j] >= 1)
      return(c(NA_real_, NA_real_))
    ci <- boot::boot.ci(b, conf = conf.level, type = args$type, index = j,
                        L = .bootInfluence(b, args$type, j))
    .bootCIBounds(ci, args$type)
  }, numeric(2)))

  colnames(res) <- c("lci", "uci")

  if (sides == "left") {
    res[, "uci"] <- Inf
  } else if (sides == "right") {
    res[, "lci"] <- -Inf
  }

  res
}


# 'exact' and 'hd' have no weighted version and 'woodruff' is one; a method
# that was named is refused, not replaced
#' @noRd
.quantileCIMethod <- function(method, isDefault, weights) {

  if (isDefault)
    return(if (is.null(weights)) "exact" else "woodruff")

  method <- match.arg(method, c("exact", "boot", "hd", "woodruff"))

  if (is.null(weights) && method == "woodruff")
    stop("method \"woodruff\" needs 'weights'", call. = FALSE)
  if (!is.null(weights) && method %in% c("exact", "hd"))
    stop(gettextf("method \"%s\" does not support 'weights'", method),
         call. = FALSE, domain = NA)

  method
}


#' @noRd
.checkSamplingWeights <- function(weights, x) {

  if (!is.numeric(weights) || length(weights) != length(x))
    stop("'weights' must be a numeric vector of the same length as 'x'",
         call. = FALSE)
  if (any(weights < 0, na.rm = TRUE) || any(is.infinite(weights)))
    stop("'weights' must be non-negative and finite", call. = FALSE)

  invisible(weights)
}


# Weighted quantile, type 2 (Eurostat), as DescToolsX::quantileX(type = 2)
#' @noRd
.wtdQuantile <- function(x, w, probs) {

  o  <- order(x)
  x  <- x[o]
  n  <- length(x)
  rw <- cumsum(w[o]) / sum(w)
  rw[n] <- 1                          # not 1 - eps
  x  <- as.double(x)                  # the mean of two large integers

  tol <- 1e-12

  # first position at which the distribution function reaches p
  i <- pmin(findInterval(probs - tol, rw, left.open = TRUE) + 1L, n)

  # exactly on a step: average with the next one
  j <- ifelse(abs(rw[i] - probs) < tol & i < n, i + 1L, i)

  res <- x[i] / 2 + x[j] / 2

  # the ends are the extremes, however small their weight is against tol
  res[probs <= 0] <- x[1L]
  res[probs >= 1] <- x[n]
  res
}


# Kish's effective sample size
#' @noRd
.nEffKish <- function(w) sum(w)^2 / sum(w^2)


# x, w without missing values, arguments validated
#' @noRd
.quantileCI.weighted <- function(x, w, probs, conf.level, sides, method, ...) {

  keep <- w > 0
  x <- as.vector(x)[keep]
  w <- w[keep]

  if (length(x) < 2L)
    stop("Need at least two observations with positive weight", call. = FALSE)

  est <- .wtdQuantile(x, w, probs)

  if (method == "woodruff") {

    sw   <- sum(w)
    kish <- .nEffKish(w)

    nEff <- vapply(seq_along(probs), function(j) {
      I <- x <= est[j]
      f <- sum(w[I]) / sw
      v <- sum(w^2 * (I - f)^2) / sw^2
      # at the extremes the proportion is 0 or 1 and has no variance
      if (f <= 0 || f >= 1 || v <= 0) kish else f * (1 - f) / v
    }, numeric(1))

    a <- if (sides == "two.sided") (1 - conf.level) / 2 else 1 - conf.level

    ci <- t(vapply(seq_along(probs), function(j) {

      p <- probs[j]

      # order statistics in a sample of the effective size, as for
      # unweighted data. The l-th of m covers the probabilities from
      # (l - 1)/m to l/m: its midpoint is looked up.
      m <- max(1, floor(nEff[j] + 1e-8))
      l <- stats::qbinom(a, m, p)
      u <- stats::qbinom(a, m, p, lower.tail = FALSE) + 1

      c(if (l < 1) -Inf else .wtdQuantile(x, w, (l - 0.5) / m),
        if (u > m)  Inf else .wtdQuantile(x, w, (u - 0.5) / m))
    }, numeric(2)))

  } else {

    args  <- .extractBootArgs(list(...),
                              types = c("norm", "basic", "perc", "bca"),
                              n = length(x))
    level <- if (sides == "two.sided") conf.level else 2 * conf.level - 1

    ci <- t(vapply(probs, function(p) {
      # the sample extremes, see .quantileCI.hd()
      if (p <= 0 || p >= 1)
        return(c(NA_real_, NA_real_))
      b <- boot::boot(x, function(v, i) .wtdQuantile(v[i], w[i], p),
                      R = args$R, parallel = args$parallel,
                      ncpus = args$ncpus)
      # no spread: the interval is a point, boot.ci() has none
      if (all(b$t == b$t0))
        return(rep(b$t0, 2L))
      .bootCIBounds(boot::boot.ci(b, conf = level, type = args$type,
                                  L = .bootInfluence(b, args$type)),
                    args$type)
    }, numeric(2)))
  }

  if (sides == "left")
    ci[, 2L] <- Inf
  else if (sides == "right")
    ci[, 1L] <- -Inf

  res <- cbind(est = est, lci = ci[, 1L], uci = ci[, 2L])
  rownames(res) <- names(quantile(0, probs = probs, names = TRUE))

  if (method == "woodruff")
    attr(res, "nEff") <- nEff

  res
}
