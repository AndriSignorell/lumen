# Truncated Distributions

Density, distribution function, quantile function and random generation
for any distribution that is truncated, i.e. restricted to a part of its
support.

## Usage

``` r
dtrunc(x, dFun, pFun, ..., distn, lower = -Inf, upper = Inf, log = FALSE)

ptrunc(
  q,
  pFun,
  ...,
  distn,
  lower = -Inf,
  upper = Inf,
  lower.tail = TRUE,
  log.p = FALSE
)

qtrunc(
  p,
  pFun,
  qFun,
  ...,
  distn,
  lower = -Inf,
  upper = Inf,
  lower.tail = TRUE,
  log.p = FALSE
)

rtrunc(n, pFun, qFun, ..., distn, lower = -Inf, upper = Inf)
```

## Arguments

- x, q:

  vector of quantiles.

- dFun, pFun, qFun:

  density, distribution and quantile function of the specified
  distribution. They must have the arguments `log`, respectively
  `lower.tail` and `log.p`, as all the functions in base R and in this
  package do.

- ...:

  parameters of the specified distribution.

- distn:

  a character string, optionally given as an alternative to `dFun`,
  `pFun` and `qFun` such that the density, distribution and quantile
  functions are formed upon the addition of the prefixes `d`, `p` and
  `q` respectively.

- lower, upper:

  the bounds, vectorized. Default are `-Inf` and `Inf`, i.e. no
  truncation.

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

`dtrunc()` gives the density, `ptrunc()` gives the distribution
function, `qtrunc()` gives the quantile function, and `rtrunc()`
generates random deviates.

## Details

The distribution is the one of \\X\\ given that \\\`lower\` \< X \le
\`upper\`\\. For continuous distributions it does not matter whether the
bounds are included; for discrete distributions the lower bound is
excluded and the upper one included. A Poisson distribution without
zeros, for example, has `lower = 0`.

Truncation from below is also the conditional distribution of a lifetime
given survival: the age at death of those who have reached the age of 70
is the distribution of the age at death with `lower = 70`.

The probability between the bounds is calculated on the logarithmic
scale and in the appropriate tail. It is thus accurate far out in the
tails, as far as the function of the specified distribution is. If there
is no probability between the bounds, the result is `NaN`, with a
warning.

## See also

[distributions-overview](distributions-overview.md);
[`dzinfl()`](dpqr-zinfl.md) for additional zeros,
[`dextreme()`](dpqr-extreme.md)

## Examples

``` r
# normal distribution restricted to positive values
dtrunc(0:2, dnorm, pnorm, mean = 1, lower = 0)
#> [1] 0.0000000 0.4741722 0.2876000
ptrunc(0:2, distn = "norm", mean = 1, lower = 0)
#> [1] 0.0000000 0.4057133 0.8114266

# Poisson distribution without zeros
dtrunc(0:3, distn = "pois", lambda = 1.5, lower = 0)
#> [1] 0.0000000 0.4308254 0.3231190 0.1615595

# remaining lifetime at the age of 70, if the age at death has a Gompertz
# distribution
set.seed(1)
age <- rtrunc(1000, distn = "gompertz", shape = 0.1, rate = 3e-5, lower = 70)
mean(age - 70)
#> [1] 11.67568
qtrunc(c(0.25, 0.5, 0.75), distn = "gompertz", shape = 0.1, rate = 3e-5,
       lower = 70) - 70
#> [1]  6.283101 11.336237 16.513069

# persons of different age
rtrunc(3, distn = "gompertz", shape = 0.1, rate = 3e-5,
       lower = c(60, 75, 90))
#> [1] 79.81361 86.40681 91.81348
```
