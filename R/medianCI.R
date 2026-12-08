
#' Confidence Interval for the Median
#' 
#' Calculate the confidence interval for the median.
#' 
#' The `"exact"` method is the way SAS is said to calculate the confidence
#' interval. This is also implemented in [signTest()]. The boot
#' confidence interval type is calculated by means of [boot::boot.ci()]
#' with default type `"bca"`, or `"perc"` if there are more observations than
#' replicates `R`.\cr `method = "hd"` reports the
#' Harrell-Davis estimate of the median with a percentile bootstrap
#' interval, see [quantileCI()]. \cr With `weights` the weighted median and
#' its Woodruff interval are reported, see [quantileCI()]. \cr Use [sapply()],
#' resp.[apply()], to get the confidence intervals from a data.frame
#' or from a matrix.
#' 
#' @param x a (non-empty) numeric vector of data values.
#' 
#' @param conf.level confidence level of the interval
#' 
#' @param sides a character string specifying the side of the confidence
#' interval, must be one of `"two.sided"` (default), `"left"` or
#' `"right"`. You can specify just the initial letter. `"left"` would
#' be analogue to a hypothesis of `"greater"` in a `t.test`.
#' 
#' @param na.rm logical. Should missing values be removed? Defaults to
#' `FALSE`.
#' 
#' @param method defining the type of interval that should be calculated (one
#' out of `"exact"`, `"boot"`, `"hd"`, `"woodruff"`). Default is `"exact"`,
#' with `weights` it is `"woodruff"`. See Details.
#' 
#' @param weights optional numeric vector of non-negative sampling weights,
#' as long as `x`. See [quantileCI()].
#' 
#' @param \dots the dots are passed on to [boot::boot.ci()]. In particular,
#' the type of bootstrap confidence interval can be defined via this. The
#' defaults are `R=999` and `type="bca"` for `method = "boot"`, `type="perc"`
#' for `method = "hd"`.
#' 
#' @return A named numeric vector with elements:
#' \describe{
#'   \item{`est`}{point estimate}
#'   \item{`lci`}{lower confidence interval bound}
#'   \item{`uci`}{upper confidence interval bound}
#' }
#' 
#' @examples
#' 
#' set.seed(448)
#' x <- c(rnorm(100), NA)
#' 
#' medianCI(x, na.rm=TRUE)
#' medianCI(x, conf.level=0.99, na.rm=TRUE)
#' 
#' medianCI(x, na.rm=TRUE, method="exact")
#' medianCI(x, na.rm=TRUE, method="boot")
#'  
#' x <- x[!is.na(x)]
#' medianCI(x, method="boot")
#' 
#' # ... the same as
#' medianCI(x, method="boot", type="bca")
#' 
#' medianCI(x, method="boot", type="basic")
#' medianCI(x, method="boot", type="perc")
#' medianCI(x, method="boot", type="norm", R=499)
#' # not supported:
#' medianCI(x, method="boot", type="stud")
#' 
#' medianCI(x, method="boot", sides="right")
#'
#' # Harrell-Davis median
#' medianCI(x, method="hd")
#'
#' # sampling weights
#' medianCI(x, weights=runif(length(x), 1, 10))
#' 
#' 
#' @seealso [wilcox.test()], 
#' [median()], `DescToolsX::hodgesLehmann`
#' 
#' @family ci.location
#' @concept confidence-interval
#' @concept descriptive-statistics
#' @concept nonparametric
#'
#' @export
medianCI <- function(x, 
                     conf.level=0.95, sides = c("two.sided","left","right"), 
                     method=c("exact","boot","hd","woodruff"),
                     na.rm=FALSE, ..., weights=NULL) {
  
  method <- .quantileCIMethod(method, missing(method), weights)

  if (!is.null(weights)) {

    .checkSamplingWeights(weights, x)
    sides <- match.arg(sides)
    .checkSidedLevel(conf.level, sides)

    ok <- complete.cases(x, weights)
    if ((!all(ok) && !na.rm) || !any(ok))
      return(c(median = NA_real_, lci = NA_real_, uci = NA_real_))

    r <- .quantileCI.weighted(x[ok], weights[ok], probs = 0.5,
                              conf.level = conf.level, sides = sides,
                              method = method, ...)
    return(setNames(r[1L, ], c("median", "lci", "uci")))
  }

  if(na.rm) x <- na.omit(x)

  sides <- match.arg(sides, choices = c("two.sided","left","right"), several.ok = FALSE)

  .checkSidedLevel(conf.level, sides)

  # note: no top-level sides -> conf.level transform here, unlike
  # meanCI/meanDiffCI/multinomCI: .medianCI.binom() computes one-sided
  # binomial CIs natively (see below), and .medianCI.boot() applies its
  # own transform internally -- applying it here too would double it.

  switch( method
          , "exact" = { # this is the SAS-way to do it
            # https://stat.ethz.ch/pipermail/r-help/2003-September/039636.html
            r <- .medianCI.binom(x, conf.level = conf.level, sides=sides)
          }
          , "boot" = {
            r <- .medianCI.boot(x, conf.level = conf.level, sides=sides, ...)
          }
          , "hd" = {
            # NA without na.rm: undefined, as for the other methods below
            r <- if (anyNA(x)) c(NA_real_, NA_real_) else
              .quantileCI.hd(x, probs = 0.5, conf.level = conf.level,
                             sides = sides, ...)[1L, ]
          } )

  med <- if (method != "hd") median(x, na.rm=na.rm)
         else if (anyNA(x)) NA_real_
         else .hdQuantile(x, 0.5)
  if(is.na(med)) {   # do not report a CI if the median is not defined...
    res <- rep(NA, 3)
    names(res) <- c("median","lci","uci")
    return( res )
  }

  res <- c(median=med, r)
  # report the conf.level which can deviate from the required one
  if(method=="exact")  attr(res, "conf.level") <-  attr(r, "conf.level")
  names(res) <- c("median","lci","uci")

  if(sides=="left")
    res[3] <- Inf
  else if(sides=="right")
    res[2] <- -Inf

  return( res )

}


# == internal helper functions ===============================================

#' @keywords internal
.medianCI.binom <- function( x, conf.level = 0.95,
                            sides = c("two.sided", "left", "right"), na.rm = FALSE ){
  
  # http://www.stat.umn.edu/geyer/old03/5102/notes/rank.pdf
  # http://de.scribd.com/doc/75941305/Confidence-Interval-for-Median-Based-on-Sign-Test
  if(na.rm) x <- na.omit(x)
  n <- length(x)
  switch( match.arg(sides)
          , "two.sided" = {
            k <- qbinom(p = (1 - conf.level) / 2, size=n, prob=0.5, lower.tail=TRUE)
            ci <- sort(x)[c(k, n - k + 1)]
            attr(ci, "conf.level") <- 1 - 2 * pbinom(k-1, size=n, prob=0.5)
          }
          , "left" = {
            k <- qbinom(p = (1 - conf.level), size=n, prob=0.5, lower.tail=TRUE)
            ci <- c(sort(x)[k], Inf)
            attr(ci, "conf.level") <- 1 - pbinom(k-1, size=n, prob=0.5)
          }
          , "right" = {
            k <- qbinom(p = conf.level, size=n, prob=0.5, lower.tail=TRUE)
            ci <- c(-Inf, sort(x)[k])
            attr(ci, "conf.level") <- pbinom(k, size=n, prob=0.5)
          }
  )
  # confints for small samples can be outside the observed range e.g. n < 6
  if(identical(removeAttr(ci), NA_real_)) {
    ci <- c(-Inf, Inf)
    attr(ci, "conf.level") <- 1
  }  
  return(ci)
}



#' @keywords internal
.medianCI.boot <- function(x, conf.level = 0.95, sides = c("two.sided", "left", "right"),
                           na.rm = FALSE, ...) {
  
  sides <- match.arg(sides)
  
  if (sides != "two.sided")
    conf.level <- 1 - 2 * (1 - conf.level)
  
  dots <- list(...)
  boot_args <- .extractBootArgs(dots, n = length(x))
  
  if (!(boot_args$type %in% c("norm", "basic", "perc", "bca"))) {
    warning(gettextf("bootstrap type '%s' is not supported", boot_args$type))
    return(c(NA, NA))
  }
  
  boot.med <- boot::boot(
    x,
    statistic = function(x, d) median(x[d], na.rm = na.rm),
    # note: studentized CI (type = "stud") is intentionally unsupported —
    # it requires a variance estimate per bootstrap replicate, which is not
    # well-defined for the median. Candidates evaluated and rejected:
    #   sqrt(pi/2) * MeanSE(x[d])
    #   mad(x[d], na.rm=na.rm) / sqrt(length(na.omit(x[d])))
    R        = boot_args$R,
    parallel = boot_args$parallel,
    ncpus    = boot_args$ncpus
  )
  
  res <- boot::boot.ci(
    boot.out = boot.med,
    conf     = conf.level,
    type     = boot_args$type,
    L        = .bootInfluence(boot.med, boot_args$type)
  )
  
  # by name, not res[[4]]: boot.ci() drops a component it cannot compute
  res <- .bootCIBounds(res, boot_args$type)
  
  return(res)
  
}



