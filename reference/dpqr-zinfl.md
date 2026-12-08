# Zero-Inflated Distributions

Density, distribution function, quantile function and random generation
for any distribution of non-negative values that is mixed with
additional zeros. With a count distribution this gives the zero-inflated
Poisson and negative binomial distributions. With a continuous one it
describes e.g. costs, if part of the persons do not use any service.

## Usage

``` r
dzinfl(x, dFun, pFun, ..., distn, probZero = 0, log = FALSE)

pzinfl(q, pFun, ..., distn, probZero = 0, lower.tail = TRUE, log.p = FALSE)

qzinfl(
  p,
  pFun,
  qFun,
  ...,
  distn,
  probZero = 0,
  lower.tail = TRUE,
  log.p = FALSE
)

rzinfl(n, rFun, ..., distn, probZero = 0)
```

## Arguments

- x, q:

  vector of quantiles.

- dFun, pFun, qFun, rFun:

  density, distribution and quantile function of the specified
  distribution, and its random generation. They must have the arguments
  `log`, respectively `lower.tail` and `log.p`, as all the functions in
  base R and in this package do.

- ...:

  parameters of the specified distribution.

- distn:

  a character string, optionally given as an alternative to `dFun`,
  `pFun`, `qFun` and `rFun` such that the functions are formed upon the
  addition of the prefixes `d`, `p`, `q` and `r` respectively.

- probZero:

  probability of an additional zero, vectorized. Default is 0.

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

`dzinfl()` gives the density, `pzinfl()` gives the distribution
function, `qzinfl()` gives the quantile function, and `rzinfl()`
generates random deviates.

## Details

With probability \\\pi\\ = `probZero` the value is zero, otherwise it
comes from the specified distribution: \$\$P(X \le x) = \pi + (1 - \pi)
F(x), \quad x \ge 0\$\$ A count distribution contributes zeros of its
own, so that \\P(X = 0) = \pi + (1 - \pi) F(0)\\. If **all** zeros
should come from `probZero` (hurdle model), the zeros of the
distribution have to be removed with [`dtrunc()`](dpqr-trunc.md), see
the examples.

For a continuous distribution `dzinfl()` gives the *probability* at 0
and the *density* elsewhere. The product of these values is the
likelihood.

## References

Lambert, D. (1992) Zero-inflated Poisson regression, with an application
to defects in manufacturing. *Technometrics*, **34**(1), 1–14.

## See also

[distributions-overview](distributions-overview.md);
[`dtrunc()`](dpqr-trunc.md)

## Examples

``` r
# zero-inflated negative binomial distribution
dzinfl(0:4, distn = "nbinom", size = 2, mu = 3, probZero = 0.4)
#> [1] 0.496000 0.115200 0.103680 0.082944 0.062208
rzinfl(10, distn = "nbinom", size = 2, mu = 3, probZero = 0.4)
#>  [1] 0 4 3 0 0 0 6 2 0 0

# costs: 30% without any, the others with a gamma distribution
qzinfl(c(0.2, 0.5, 0.9), distn = "gamma", shape = 0.8, scale = 4000,
       probZero = 0.3)
#> [1]    0.0000  859.2402 6460.4250

# hurdle model: 40% zeros altogether
dPos <- function(x, ...) dtrunc(x, distn = "pois", ..., lower = 0)
pPos <- function(q, ...) ptrunc(q, distn = "pois", ..., lower = 0)
dzinfl(0:4, dPos, pPos, lambda = 2, probZero = 0.4)
#> [1] 0.40000000 0.18782117 0.18782117 0.12521411 0.06260706
```
