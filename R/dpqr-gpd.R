
#' Generalized Pareto Distribution
#' 
#' The Generalized Pareto Distribution (GPD) is a two-parameter family 
#' of distributions used to model exceedances over a high threshold, 
#' commonly applied in extreme value theory as the limiting distribution 
#' of threshold excesses.
#' 
#' Density function, distribution function, quantile function and random
#' generation for the generalized Pareto distribution (GPD) with location,
#' scale and shape parameters.
#' 
#' The generalized Pareto distribution function (Pickands, 1975) with
#' parameters \eqn{`loc` = a}, \eqn{`scale` = b} and
#' \eqn{`shape` = s} is \deqn{G(z) = 1 - \{1+s(z-a)/b\}^{-1/s}}{ G(z) = 1
#' - {1+s(z-a)/b}^(-1/s)} for \eqn{1+s(z-a)/b > 0} and \eqn{z > a}, where
#' \eqn{b > 0}.  If \eqn{s = 0} the distribution is defined by continuity.
#'
#' The Lomax or Pareto II distribution with shape \eqn{\alpha}{alpha} and scale
#' \eqn{\lambda}{lambda} is the special case `loc = 0`, `scale = lambda/alpha`,
#' `shape = 1/alpha`.
#' 
#' @name dpqr-gpd
#' @aliases dgpd pgpd qgpd rgpd
#' @param x,q vector of quantiles.
#' @param p vector of probabilities.
#' @param n number of observations.
#' @param loc,scale,shape location, scale and shape parameters; the
#' `shape` argument cannot be a vector (must have length one).
#' @param log,log.p logical; if `TRUE`, probabilities `p` are given as
#' `log(p)` and the density is returned on the log scale.
#' @param lower.tail logical; if `TRUE` (default), probabilities are 
#' \verb{P[X <= x]}, otherwise, P\verb{[X > x]}.
#' @return `dgpd()` gives the density function, `pgpd()` gives the
#' distribution function, `qgpd()` gives the quantile function, and
#' `rgpd()` generates random deviates.
#' 
#' @note
#' Based on code by Alec Stephenson previously published in
#' the \pkg{evd} package, adapted to conform to package standards.
#' 
#' @seealso [distributions-overview]; `evd::fpot()` for fitting
#' peaks-over-threshold models
#' 
#' @references Pickands, J. (1975) Statistical inference using extreme order
#' statistics.  *Annals of Statistics*, **3**, 119--131.
#' 
#' @concept distribution-function
#' @concept extreme-value
#' 
#' @examples
#' 
#' dgpd(2:4, 1, 0.5, 0.8)
#' pgpd(2:4, 1, 0.5, 0.8)
#' qgpd(seq(0.9, 0.6, -0.1), 2, 0.5, 0.8)
#' rgpd(6, 1, 0.5, 0.8)
#' p <- (1:9)/10
#' pgpd(qgpd(p, 1, 2, 0.8), 1, 2, 0.8)
#' ## [1] 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9
#' 

#' @rdname dpqr-gpd
#' @export
dgpd <- function(x, loc = 0, scale = 1, shape = 0, log = FALSE)
  {
    .assertPositive(scale)
    .assertScalar(shape)
    d <- (x - loc)/scale
    nn <- length(d)
    scale <- rep(scale, length.out = nn)
    index <- (d > 0 & ((1 + shape * d) > 0)) | is.na(d)
    if(shape == 0) {
      d[index] <- log(1/scale[index]) - d[index]
      d[!index] <- -Inf
    }
    else {
      d[index] <- log(1/scale[index]) - (1/shape + 1) *
        log(1 + shape * d[index])
      d[!index] <- -Inf
    }
    if(!log) d <- exp(d)
    d
  }


#' @rdname dpqr-gpd
#' @export
pgpd <- function(q, loc = 0, scale = 1, shape = 0, lower.tail = TRUE,
                 log.p = FALSE)
  {
    .assertPositive(scale)
    .assertScalar(shape)
    q <- pmax(q - loc, 0)/scale
    if(shape == 0) p <- 1 - exp(-q)
    else {
      p <- pmax(1 + shape * q, 0)
      p <- 1 - p^(-1/shape)
    }
    if(!lower.tail) p <- 1 - p
    if(log.p) log(p) else p
  }

#' @rdname dpqr-gpd
#' @export
qgpd <- function(p, loc = 0, scale = 1, shape = 0, lower.tail = TRUE,
                 log.p = FALSE)
  {
    .assertPositive(scale)
    .assertScalar(shape)
    # the formulae below are stated for the upper tail
    p <- 1 - .qProb(p, lower.tail = lower.tail, log.p = log.p)
    if(shape == 0) return(loc - scale*log(p))
    else return(loc + scale * (p^(-shape) - 1) / shape)
  }


#' @rdname dpqr-gpd
#' @export
rgpd <- function(n, loc = 0, scale = 1, shape = 0)
  {
    .assertPositive(scale)
    .assertScalar(shape)
    if(shape == 0) return(loc + scale*rexp(n))
    else return(loc + scale * (runif(n)^(-shape) - 1) / shape)
  }


