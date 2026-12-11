
#' Confidence Intervals for the Ratio of Two Binomial Proportions
#'
#' Computes confidence intervals for the ratio of two independent binomial
#' proportions (relative risk). Several classical and modern methods are
#' available, which may behave quite differently for small samples or extreme
#' proportions.
#'
#' All arguments are vectorized and recycled according to standard R rules.
#'
#' The ratio of proportions is estimated by
#' \deqn{
#' \hat{\theta} =
#' \frac{\hat{p}_1}{\hat{p}_2} =
#' \frac{x_1 / n_1}{x_2 / n_2}.
#' }
#'
#' **Katz-log**:
#' The classical large-sample log-transformed Wald interval described by
#' Katz et al. (1978). This method is simple and widely used but may perform
#' poorly for small sample sizes or proportions close to 0 or 1.
#'
#' **Adjusted-log**:
#' A continuity-adjusted modification of the Katz interval using additive
#' corrections to reduce bias and improve performance in sparse data settings
#' (Walter, 1975; Pettigrew et al., 1986).
#'
#' **Bailey**:
#' A skewness-corrected interval proposed by Bailey (1987) based on a cubic
#' transformation. Often provides improved coverage probabilities relative to
#' standard Wald-type intervals.
#'
#' **Koopman**:
#' An asymptotic score interval obtained by inverting Pearson's chi-square
#' statistic (Koopman, 1984). Confidence limits are determined iteratively via
#' root-finding and the method is generally considered among the most reliable
#' asymptotic procedures.
#'
#' **Noether**:
#' A large-sample interval based directly on the asymptotic variance of the
#' estimated ratio (Noether, 1957).
#'
#' **Inverse hyperbolic sine**:
#' Based on the variance-stabilizing inverse hyperbolic sine transformation
#' proposed by Newcombe (2001).
#'
#' Several methods require special handling in cases where
#' \eqn{x_1 = 0},
#' \eqn{x_2 = 0},
#' \eqn{x_1 = n_1}, or
#' \eqn{x_2 = n_2}.
#' Small continuity corrections are therefore applied internally where needed.
#'
#' Some methods may produce infinite limits when one observed proportion is
#' zero. This is expected behavior for ratio parameters.
#'
#' **Which interval should be used?**\cr
#' The choice of method remains an active topic of discussion. The Koopman
#' interval is often recommended due to its comparatively good coverage
#' properties across a broad range of scenarios.
#'
#' @param x1 number of successes in the first group (numerator).
#' @param n1 number of trials in the first group.
#' @param x2 number of successes in the second group (denominator).
#' @param n2 number of trials in the second group.
#' @param conf.level confidence level, default is 0.95.
#' @param sides a character string specifying the type of confidence interval:
#'   `"two.sided"` (default), `"left"`, or `"right"`.
#'   Partial matching is allowed.
#' @param method one of:
#'   `"koopman"`,
#'   `"bailey"`,
#'   `"adj-log"`,
#'   `"katz-log"`,
#'   `"sinh-1"`,
#'   `"noether"`.
#' @param tol desired accuracy (convergence tolerance) for the iterative
#'   root-finding procedure used by the Koopman interval. The roots are
#'   searched on the log scale, so `tol` is the relative accuracy of a bound.
#'
#' @return If recycling yields a single case, a named numeric vector with
#' elements:
#' \describe{
#'   \item{`est`}{point estimate of the ratio of binomial proportions,
#'     `(x1/n1) / (x2/n2)`.}
#'   \item{`lci`}{lower confidence interval bound.}
#'   \item{`uci`}{upper confidence interval bound.}
#' }
#'
#' If recycling yields multiple cases, a data frame with one row per case is
#' returned. Its first three columns are `est`, `lci`, and `uci`;
#' the remaining columns contain the recycled argument values.
#' 
#'
#' @note Based on code by Ken Aho, adapted to conform to package standards.
#'
#' @references
#' Bailey BJR (1987).
#' Confidence limits to the risk ratio.
#' *Biometrics*, 43(1), 201-205.
#'
#' Katz D, Baptista J, Azen SP, Pike MC (1978).
#' Obtaining confidence intervals for the risk ratio in cohort studies.
#' *Biometrics*, 34, 469-474.
#'
#' Koopman PAR (1984).
#' Confidence intervals for the ratio of two binomial proportions.
#' *Biometrics*, 40, 513-517.
#'
#' Newcombe RG (2001).
#' Logit confidence intervals and the inverse sinh transformation.
#' *The American Statistician*, 55, 200-202.
#'
#' Noether GE (1957).
#' Sample size determination for some common nonparametric tests.
#' *Journal of the American Statistical Association*, 52, 645-647.
#'
#' Pettigrew HM, Gart JJ, Thomas DG (1986).
#' The bias and higher cumulants of the logarithm of a binomial variate.
#' *Biometrika*, 73(2), 425-435.
#'
#' Walter SD (1975).
#' The distribution of Levin's measure of attributable risk.
#' *Biometrika*, 62(2), 371-374.
#'
#' @seealso [binom.test()], [prop.test()]
#'
#' @examples
#'
#' # Example from Koopman (1984)
#' binomRatioCI(
#'   x1 = 36, n1 = 40, 
#'   x2 = 16, n2 = 80,   method = "katz-log")
#'
#' binomRatioCI(
#'   x1 = 36, n1 = 40, 
#'   x2 = 16, n2 = 80,   method = "koopman")
#'
#' # Compare several methods
#' meths <- c("katz-log", "adj-log", "bailey", "koopman", "noether", "sinh-1")
#' binomRatioCI(
#'   x1 = 25, n1 = 100, 
#'   x2 = 10, n2 = 100,   method = meths)
#'
#' # Sparse data
#' binomRatioCI(
#'   x1 = 1, n1 = 20, 
#'   x2 = 0, n2 = 20,   method = meths )
#'   
#'   
#' @family ci.proportion  
#' @concept confidence-interval  
#' @concept proportion  
#' @concept binary-outcome
#'
#'
#' @export
binomRatioCI <- function(
    x1, n1,
    x2, n2,
    conf.level = 0.95,
    sides = c("two.sided", "left", "right"),
    method = c(
      "koopman",
      "bailey",
      "adj-log",
      "katz-log",
      "sinh-1",
      "noether"
    ),
    tol = .Machine$double.eps^0.25
) {
  
  
  if(conf.level <= 0 || conf.level >= 1)
    stop("conf.level must be between 0 and 1 (exclusive).")
  
  sides <- match.arg(sides)
  
  if (missing(method)) {
    method <- eval(formals(sys.function())$method)[1]
  } else {
    method <- .resolveMethod(method, several.ok = TRUE)
  }
  
  res <- .recycleApply(
    .binomRatioCI_engine,
    x1 = x1,
    n1 = n1,
    x2 = x2,
    n2 = n2,
    conf.level = conf.level,
    sides = sides,
    method = method,
    tol = tol
  )
  
  if(length(res) == 1){
    
    out <- res[[1]]
    
  } else {
    
    out <- as.data.frame(attr(res, "recycle"))
    out <- data.frame(do.call(rbind, res), out)
    
  }
  
  return(out)
  
}


# == internal helper functions ===============================================


.binomRatioCI_engine <- function(
    x1, n1,
    x2, n2,
    conf.level,
    sides,
    method,
    tol
) {
  
  if((x1 > n1) || (x2 > n2))
    stop("x cannot be larger than n.")
  
  alpha <- .sidesAlpha(conf.level, sides)
  
  CI <- switch( method,
    
    "katz-log" = { .brci.katzlog(x1, n1, x2, n2, alpha) },
    "adj-log"  = { .brci.adjlog(x1, n1, x2, n2, alpha) },
    "bailey"   = { .brci.bailey(x1, n1, x2, n2, alpha) },
    "koopman"  = { .brci.koopman(x1, n1, x2, n2, alpha, tol) },
    "noether"  = { .brci.noether(x1, n1, x2, n2, alpha) },
    "sinh-1"   = { .brci.sinh1(x1, n1, x2, n2, alpha) },

    stop(gettextf("Unknown method '%s'.", method))
  )
  
  est <- (x1/n1)/(x2/n2)
  
  if(x1 == 0 && x2 == 0)
    est <- 0
  
  if(x1 > 0 && x2 == 0)
    est <- Inf
  
  # clamping to the parameter range and opening the free side happen in one
  # place for the whole suite (design_rules 8.1.4)
  ci <- c(est = unname(est),
          applySides(c(CI[["lci"]], CI[["uci"]]), sides, lo = 0, hi = Inf))
  
  return(ci)
  
}



# ===============================================================
# helper


.brci.z <- function(alpha) {
  qnorm(1 - alpha/2)
}


.brci.rr <- function(x1, n1, x2, n2) {
  (x1/n1)/(x2/n2)
}



# ===============================================================
# katz-log


.brci.katzlog <- function(x1, n1, x2, n2, alpha){
  
  z <- .brci.z(alpha)
  
  if(x1 == 0 && x2 == 0)
    return(c(lci = 0, uci = Inf))
  
  x1a <- ifelse(x1 == 0, 0.5, x1)
  x2a <- ifelse(x2 == 0, 0.5, x2)
  
  if(x1 == n1)
    x1a <- n1 - 0.5
  
  if(x2 == n2)
    x2a <- n2 - 0.5
  
  rr <- .brci.rr(x1a, n1, x2a, n2)
  
  v <- (1/x1a) - (1/n1) +
    (1/x2a) - (1/n2)
  
  lci <- rr * exp(-z * sqrt(v))
  uci <- rr * exp(+z * sqrt(v))
  
  if(x1 == 0 && x2 > 0)
    lci <- 0
  
  if(x1 > 0 && x2 == 0)
    uci <- Inf
  
  c(lci = lci, uci = uci)
  
}




.brci.adjlog <- function(x1, n1, x2, n2, alpha){
  
  z <- .brci.z(alpha)
  
  if(x1 == 0 && x2 == 0)
    return(c(lci = 0, uci = Inf))
  
  x1a <- ifelse(x1 == n1, n1 - 0.5, x1)
  x2a <- ifelse(x2 == n2, n2 - 0.5, x2)
  
  rr <- ((x1a + 0.5)/(n1 + 0.5)) /
    ((x2a + 0.5)/(n2 + 0.5))
  
  v <- (1/(x1a + 0.5)) - (1/(n1 + 0.5)) +
    (1/(x2a + 0.5)) - (1/(n2 + 0.5))
  
  lci <- rr * exp(-z * sqrt(v))
  uci <- rr * exp(+z * sqrt(v))
  
  # NEU: Randfall x1 = 0
  if(x1 == 0 && x2 > 0)
    lci <- 0
  
  # NEU: Randfall x2 = 0
  if(x1 > 0 && x2 == 0)
    uci <- Inf
  
  c(lci = lci, uci = uci)
  
}


.brci.noether <- function(x1, n1, x2, n2, alpha){
  
  z <- .brci.z(alpha)
  
  if(x1 == 0 && x2 == 0)
    return(c(lci = 0, uci = Inf))
  
  x1a <- ifelse(x1 == 0, 0.5, x1)
  x2a <- ifelse(x2 == 0, 0.5, x2)
  
  if(x1 == n1)
    x1a <- n1 - 0.5
  
  if(x2 == n2)
    x2a <- n2 - 0.5
  
  rr <- .brci.rr(x1a, n1, x2a, n2)
  
  se <- rr * sqrt(
    (1/x1a) - (1/n1) +
      (1/x2a) - (1/n2)
  )
  
  lci <- max(0, rr - z * se)
  uci <- rr + z * se
  
  if(x1 > 0 && x2 == 0)
    uci <- Inf
  
  c(lci = lci, uci = uci)
  
}



.brci.sinh1 <- function(x1, n1, x2, n2, alpha){
  
  z <- .brci.z(alpha)
  
  if(x1 == 0 && x2 == 0)
    return(c(lci = 0, uci = Inf))
  
  x1a <- ifelse(x1 == 0, z, x1)
  x2a <- ifelse(x2 == 0, z, x2)
  
  if(x1 == n1)
    x1a <- n1 - 0.5
  
  if(x2 == n2)
    x2a <- n2 - 0.5
  
  rr <- .brci.rr(x1a, n1, x2a, n2)
  
  v <- 2 * asinh(
    (z/2) * sqrt(
      1/x1a + 1/x2a -
        1/n1  - 1/n2
    )
  )
  
  lci <- exp(log(rr) - v)
  uci <- exp(log(rr) + v)
  
  if(x1 == 0 && x2 > 0)
    lci <- 0
  
  if(x1 > 0 && x2 == 0)
    uci <- Inf
  
  c(lci = lci, uci = uci)
  
}



.brci.bailey <- function(x1, n1, x2, n2, alpha){
  
  z <- .brci.z(alpha)
  
  rr <- .brci.rr(x1, n1, x2, n2)
  
  if(x1 == 0 && x2 == 0)
    return(c(lci = 0, uci = Inf))
  
  x1a <- x1
  x2a <- x2
  
  if(x1a == 0)
    x1a <- 0.5
  
  if(x2a == 0)
    x2a <- 0.5
  
  if(x1a == n1)
    x1a <- n1 - 0.5
  
  if(x2a == n2)
    x2a <- n2 - 0.5
  
  rr.adj <- .brci.rr(x1a, n1, x2a, n2)
  
  p1 <- x1a / n1
  p2 <- x2a / n2
  
  q1 <- 1 - p1
  q2 <- 1 - p2
  
  term <- sqrt(
    (q1 / x1a) +
      (q2 / x2a) -
      (z^2 * q1 * q2) /
      (9 * x1a * x2a)
  )
  
  denom <- 1 - (z^2 * q2) / (9 * x2a)
  
  lci <- rr.adj *
    ((1 - z * term / 3) / denom)^3
  
  uci <- rr.adj *
    ((1 + z * term / 3) / denom)^3
  
  if(x1 == 0 && x2 > 0)
    lci <- 0
  
  if(x1 > 0 && x2 == 0)
    uci <- Inf
  
  c(lci = lci, uci = uci)
  
}



.brci.koopman <- function(x1, n1, x2, n2, alpha, tol){
  
  z <- .brci.z(alpha)
  x2q <- qchisq(1 - alpha, 1)
  
  if(x1 == 0 && x2 == 0)
    return(c(lci = 0, uci = Inf))
  
  rr <- .brci.rr(x1, n1, x2, n2)
  
  rr.adj <- rr
  
  if(x1 == 0 && x2 > 0)
    rr.adj <- .brci.rr(x1 + 0.5, n1, x2, n2)
  
  if(x2 == 0 && x1 > 0)
    rr.adj <- .brci.rr(x1, n1, x2 + 0.5, n2)
  
  if(x1 == n1 && x2 == n2)
    rr.adj <- 1
  
  varhat <- (1/max(x1, 0.5)) - (1/n1) +
    (1/max(x2, 0.5)) - (1/n2)
  
  lower.start <- rr.adj * exp(-z * sqrt(varhat)) / 4
  upper.start <- rr.adj * exp(+z * sqrt(varhat)) * 4
  
  # Koopman statistic U(r) = sum_i (x_i - n_i p_i)^2 / (n_i p_i (1 - p_i)) at
  # the restricted MLE p1 = r p2. p1 is the smaller root of
  # (n1 + n2) p^2 - A p + r (x1 + x2), written without the cancellation of
  # A - sqrt(D); it lies in (0, min(1, r)]. U is summed term by term: the
  # shortened single-term form holds only for an interior root and fails at
  # the boundary p1 = 1 (x1 = n1) or p2 = 1 (x2 = n2), where it gave wrong
  # upper bounds and 0/0. For x_i = n_i the term reduces to n_i (1 - p_i) / p_i.
  score.term <- function(x, n, p){
    if (x == n) n * (1 - p) / p
    else if (p >= 1) .Machine$double.xmax
    else (x - n * p)^2 / (n * p * (1 - p))
  }

  score.fun <- function(r){
    A <- r * (n1 + x2) + x1 + n2
    p1 <- 2 * r * (x1 + x2) / (A + sqrt(max(A^2 - 4 * r * (n1 + n2) * (x1 + x2), 0)))
    p1 <- min(p1, 1, r)
    min(score.term(x1, n1, p1) + score.term(x2, n2, p1 / r), .Machine$double.xmax) - x2q
  }

  # U is 0 at rr.adj and increases away from it; the roots are searched on
  # the log scale (relative accuracy tol), and the bracket is widened if the
  # start values do not enclose them.
  root <- function(lo, hi, ext, fail)
    tryCatch(
      exp(uniroot(function(lr) score.fun(exp(lr)), log(c(lo, hi)),
                  extendInt = ext, tol = tol)$root),
      error = function(e) fail
    )

  c(
    lci = if (x1 == 0) 0 else root(lower.start, rr.adj, "downX", 0),
    uci = if (x2 == 0) Inf else root(rr.adj, upper.start, "upX", Inf)
  )

}

