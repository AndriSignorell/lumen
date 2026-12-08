
#' Confidence Intervals for the True Prevalence
#'
#' `prevCI()` estimates the true prevalence of a condition from the proportion
#' of positives found by an imperfect test or case-finding algorithm, given
#' its sensitivity and specificity.
#'
#' All arguments are vectorized and recycled according to standard R rules.
#'
#' With \eqn{p = x/n} the apparent prevalence, \eqn{Se} the sensitivity and
#' \eqn{Sp} the specificity, the true prevalence is estimated by (Rogan and
#' Gladen, 1978)
#' \deqn{\hat{\pi} = \frac{p + Sp - 1}{Se + Sp - 1}}{(p + Sp - 1)/(Se + Sp - 1)}
#' truncated to \eqn{[0, 1]}. An estimate of 0 says that the positives found
#' are not more than expected from false positives alone.
#'
#' **Lang-Reiczigel** (default):
#' The interval of Lang and Reiczigel (2014), which accounts for the
#' uncertainty of sensitivity and specificity, estimated in validation
#' samples of `nSens` diseased and `nSpec` healthy persons.
#'
#' **Wilson**, **Clopper-Pearson**, **Blaker**:
#' The respective interval of [binomCI()] for the apparent prevalence,
#' transformed as above (Reiczigel et al., 2010). These require sensitivity
#' and specificity to be known exactly, i.e. `nSens` and `nSpec` to be `Inf`.
#'
#' Sensitivity and specificity must hold in the population of the `n` tested.
#' Values from a validation study that compared patients with another patient
#' group, e.g. a differential diagnosis, do not apply to the general
#' population, but only to a corresponding group of candidates.
#'
#' For a rare condition the result depends critically on the specificity:
#' at a prevalence of 0.2%, a specificity of 99.8% instead of 100% already
#' doubles the number of positives.
#'
#' @param x number of positives.
#' @param n number of persons tested.
#' @param sens,spec sensitivity and specificity of the test, with a sum
#' above 1.
#' @param nSens,nSpec number of diseased and of healthy persons in which
#' `sens` and `spec` have been determined. `Inf` (default) means that they are
#' known exactly.
#' @param conf.level confidence level, defaults to 0.95.
#' @param sides a character string specifying the side of the confidence
#' interval, must be one of `"two.sided"` (default), `"left"` or
#' `"right"`. `"left"` reports the lower limit and opens the upper one to 1,
#' `"right"` reports the upper limit and opens the lower one to 0.
#' @param method character string specifying which method to use; this can be
#' one out of: `"lang-reiczigel"` (default), `"wilson"`, `"clopper-pearson"`
#' and `"blaker"`. See details.
#'
#' @return If recycling yields a single case, a named numeric vector with
#' elements:
#' \describe{
#'   \item{`est`}{estimate of the true prevalence.}
#'   \item{`lci`}{lower confidence interval bound.}
#'   \item{`uci`}{upper confidence interval bound.}
#' }
#'
#' If recycling yields multiple cases, a data frame with one row per case is
#' returned. Its first three columns are `est`, `lci`, and `uci`;
#' the remaining columns contain the recycled argument values.
#'
#' @references
#' Lang, Z. and Reiczigel, J. (2014) Confidence limits for prevalence of
#' disease adjusted for estimated sensitivity and specificity. *Preventive
#' Veterinary Medicine*, **113**(1), pp. 13-22.
#'
#' Reiczigel, J., Foldi, J. and Ozsvari, L. (2010) Exact confidence limits for
#' prevalence of a disease with an imperfect diagnostic test. *Epidemiology
#' and Infection*, **138**(11), pp. 1674-1678.
#'
#' Rogan, W. J. and Gladen, B. (1978) Estimating prevalence from the results
#' of a screening test. *American Journal of Epidemiology*, **107**(1),
#' pp. 71-76.
#'
#' @seealso [binomCI()], [stdRateCI()]
#'
#' @examples
#'
#' # 180 positives out of 1000, sensitivity and specificity known
#' prevCI(180, 1000, sens = 0.85, spec = 0.92)
#'
#' # ... estimated in 200 patients and 300 controls: a wider interval
#' prevCI(180, 1000, sens = 0.85, spec = 0.92, nSens = 200, nSpec = 300)
#'
#' # how much does the result depend on the specificity?
#' prevCI(180, 1000, sens = 0.85, spec = c(0.88, 0.92, 0.96))
#'
#' @family ci.proportion
#' @concept confidence-interval
#' @concept proportion
#'
#' @export
prevCI <- function(x, n, sens, spec, nSens = Inf, nSpec = Inf,
                   conf.level = 0.95,
                   sides = c("two.sided", "left", "right"),
                   method = c("lang-reiczigel", "wilson",
                              "clopper-pearson", "blaker")) {

  sides  <- match.arg(sides)
  method <- match.arg(method)

  res <- .recycleApply(.prevCI,
                       x = x, n = n, sens = sens, spec = spec,
                       nSens = nSens, nSpec = nSpec,
                       conf.level = conf.level,
                       sides = sides, method = method)

  if (length(res) == 1L)
    return(res[[1L]])

  data.frame(do.call(rbind, res), as.data.frame(attr(res, "recycle")))
}


# == internal helper functions ==============================================

#' @noRd
.prevCI <- function(x, n, sens, spec, nSens, nSpec,
                    conf.level, sides, method) {

  num <- function(v) is.numeric(v) || (is.logical(v) && is.na(v))
  args <- list(x = x, n = n, sens = sens, spec = spec,
               nSens = nSens, nSpec = nSpec)
  bad <- !vapply(args, num, logical(1))
  if (any(bad))
    stop(gettextf("'%s' must be numeric", names(args)[bad][1L]),
         call. = FALSE, domain = NA)

  .checkSidedLevel(conf.level, sides)

  ok <- function(cond) is.na(cond) || cond

  if (!ok(x >= 0) || !ok(x == round(x)) || !ok(x <= n))
    stop("'x' must be an integer between 0 and 'n'", call. = FALSE)
  if (!ok(n >= 1) || is.infinite(n))
    stop("'n' must be a positive finite number", call. = FALSE)
  if (!ok(sens >= 0 && sens <= 1) || !ok(spec >= 0 && spec <= 1))
    stop("'sens' and 'spec' must be between 0 and 1", call. = FALSE)
  if (!ok(sens + spec > 1))
    stop("the sum of 'sens' and 'spec' must exceed 1", call. = FALSE)
  if (!ok(nSens > 0) || !ok(nSpec > 0))
    stop("'nSens' and 'nSpec' must be positive", call. = FALSE)
  if (method != "lang-reiczigel" &&
      any(is.finite(c(nSens, nSpec))))
    stop(gettextf(
      "method '%s' needs known 'sens' and 'spec', i.e. infinite 'nSens' and 'nSpec'",
      method), call. = FALSE, domain = NA)

  if (anyNA(unlist(args)))
    return(c(est = NA_real_, lci = NA_real_, uci = NA_real_))

  rg  <- function(p, se = sens, sp = spec) (p + sp - 1) / (se + sp - 1)
  est <- min(max(rg(x / n), 0), 1)

  level <- if (sides == "two.sided") conf.level else 2 * conf.level - 1

  if (method == "lang-reiczigel") {

    z  <- stats::qnorm((1 + level) / 2)

    # shrunken estimates and the variance of sens and spec; with an infinite
    # validation sample they are constants
    shrink <- function(p, m) if (is.finite(m)) (m * p + 1) / (m + 2) else p
    varP   <- function(p, m) if (is.finite(m)) p * (1 - p) / (m + 2) else 0

    se <- shrink(sens, nSens)
    sp <- shrink(spec, nSpec)

    # shrinkage pulls both towards 1/2; the sum exceeded 1 before, not
    # necessarily after
    if (se + sp <= 1) {
      warning("validation samples too small for 'sens' and 'spec' to be ",
              "informative; no interval computed", call. = FALSE)
      return(c(est = est, lci = NA_real_, uci = NA_real_))
    }

    vSe <- varP(se, nSens)
    vSp <- varP(sp, nSpec)

    nn <- n + z^2
    p  <- (x + z^2 / 2) / nn
    pr <- rg(p, se, sp)

    shift <- 2 * z^2 * (pr * vSe - (1 - pr) * vSp)
    s  <- sqrt(p * (1 - p) / nn + pr^2 * vSe + (1 - pr)^2 * vSp) / (se + sp - 1)

    ci <- pr + shift + c(-1, 1) * z * s

  } else {

    ci <- rg(unname(binomCI(x, n, conf.level = level,
                            method = method)[c("lci", "uci")]))
  }

  c(est = est, applySides(ci, sides, lo = 0, hi = 1))
}
