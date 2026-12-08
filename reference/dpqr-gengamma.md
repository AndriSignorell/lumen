# Generalized Gamma Distribution

Density, distribution function, quantile function and random generation
for the generalized gamma distribution, which comprises the gamma, the
Weibull and the log-normal distribution. It is used for survival times,
durations and costs, in particular to choose between these three.

## Usage

``` r
dgengamma(x, mu = 0, sigma = 1, shape = 1, log = FALSE)

pgengamma(q, mu = 0, sigma = 1, shape = 1, lower.tail = TRUE, log.p = FALSE)

qgengamma(p, mu = 0, sigma = 1, shape = 1, lower.tail = TRUE, log.p = FALSE)

rgengamma(n, mu = 0, sigma = 1, shape = 1)
```

## Arguments

- x, q:

  vector of quantiles.

- mu, sigma:

  location and scale on the logarithmic scale, vectorized. `sigma` must
  be positive.

- shape:

  shape parameter \\Q\\, any real number, vectorized.

- log, log.p:

  logical; if `TRUE`, probabilities `p` are given as `log(p)` and the
  density is returned on the log scale.

- lower.tail:

  logical; if `TRUE` (default), probabilities are `P[X <= x]`,
  otherwise, P`[X > x]`.

- p:

  vector of probabilities.

- n:

  number of observations. If `length(n) > 1`, the length is taken to be
  the number required.

## Value

`dgengamma()` gives the density, `pgengamma()` gives the distribution
function, `qgengamma()` gives the quantile function, and `rgengamma()`
generates random deviates.

## Details

The parametrization is the one of Prentice (1974), which is numerically
stable and includes the log-normal distribution as a regular case. With
\\Q\\ = `shape`, \\\mu\\ = `mu`, \\\sigma\\ = `sigma`, \\w = (\log x -
\mu)/\sigma\\ and \\k = Q^{-2}\\ the density is \$\$f(x) =
\frac{\|Q\|\\k^k}{\sigma x\\\Gamma(k)} \exp\left\[k\\(Qw -
e^{Qw})\right\]\$\$ for \\x \> 0\\, and for \\Q = 0\\ the one of the
log-normal distribution. Negative values of \\Q\\ give a heavier upper
tail.

Special cases:

- log-normal:

  `shape = 0`: [`dlnorm()`](https://rdrr.io/r/stats/Lognormal.html) with
  `meanlog = mu` and `sdlog = sigma`

- Weibull:

  `shape = 1`: [`dweibull()`](https://rdrr.io/r/stats/Weibull.html) with
  shape `1/sigma` and scale `exp(mu)`

- gamma:

  `shape = sigma`: [`dgamma()`](https://rdrr.io/r/stats/GammaDist.html)
  with shape `1/sigma^2` and rate `exp(-mu)/sigma^2`

- exponential:

  `shape = 1, sigma = 1`, the default:
  [`dexp()`](https://rdrr.io/r/stats/Exponential.html) with rate
  `exp(-mu)`

- inverse Weibull (Fréchet):

  `shape = -1`

As these are nested, they can be compared by likelihood ratio tests. The
parametrization agrees with
[`flexsurv::dgengamma()`](https://chjackson.github.io/flexsurv/reference/GenGamma.html).

## References

Prentice, R. L. (1974) A log gamma model and its maximum likelihood
estimation. *Biometrika*, **61**(3), 539–544.

Manning, W. G., Basu, A. and Mullahy, J. (2005) Generalized modeling
approaches to risk adjustment of skewed outcomes data. *Journal of
Health Economics*, **24**(3), 465–488.

## See also

[distributions-overview](distributions-overview.md);
[`mgengamma()`](cont-moments.md), [`dgb2()`](dpqr-gb2.md),
[`dgompertz()`](dpqr-gompertz.md)

## Examples

``` r
dgengamma(1:3, mu = 1, sigma = 0.8, shape = 0.5)
#> [1] 0.2572694 0.2279090 0.1615479
pgengamma(1:3, mu = 1, sigma = 0.8, shape = 0.5)
#> [1] 0.1691824 0.4200912 0.6145702
qgengamma(c(0.5, 0.95), mu = 1, sigma = 0.8, shape = 0.5)
#> [1] 2.370578 7.838067
rgengamma(5, mu = 1, sigma = 0.8, shape = 0.5)
#> [1] 1.6331799 1.2162087 1.1160040 1.0649698 0.7596911

# special cases
all.equal(pgengamma(1:3, mu = 1, sigma = 0.8, shape = 0),
          plnorm(1:3, meanlog = 1, sdlog = 0.8))
#> [1] TRUE
all.equal(pgengamma(1:3, mu = 1, sigma = 0.8, shape = 1),
          pweibull(1:3, shape = 1 / 0.8, scale = exp(1)))
#> [1] TRUE
all.equal(pgengamma(1:3, mu = 1, sigma = 0.8, shape = 0.8),
          pgamma(1:3, shape = 1 / 0.8^2, rate = exp(-1) / 0.8^2))
#> [1] TRUE
```
