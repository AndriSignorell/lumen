# Generalized Beta Distribution of the Second Kind

Density, distribution function, quantile function and random generation
for the generalized beta distribution of the second kind (GB2), a
flexible four-parameter distribution for positive, right-skewed data
with a heavy tail, such as incomes, insurance claims and health care
costs.

## Usage

``` r
dgb2(x, shape1 = 1, scale = 1, shape2 = 1, shape3 = 1, log = FALSE)

pgb2(
  q,
  shape1 = 1,
  scale = 1,
  shape2 = 1,
  shape3 = 1,
  lower.tail = TRUE,
  log.p = FALSE
)

qgb2(
  p,
  shape1 = 1,
  scale = 1,
  shape2 = 1,
  shape3 = 1,
  lower.tail = TRUE,
  log.p = FALSE
)

rgb2(n, shape1 = 1, scale = 1, shape2 = 1, shape3 = 1)
```

## Arguments

- x, q:

  vector of quantiles.

- shape1, scale, shape2, shape3:

  positive parameters, vectorized.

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

`dgb2()` gives the density, `pgb2()` gives the distribution function,
`qgb2()` gives the quantile function, and `rgb2()` generates random
deviates.

## Details

The GB2 distribution with \\a\\ = `shape1`, \\b\\ = `scale`, \\p\\ =
`shape2` and \\q\\ = `shape3`, all positive, has the density \$\$f(x) =
\frac{a (x/b)^{ap - 1}}{b\\B(p, q)\\\[1 + (x/b)^a\]^{p + q}}\$\$ for \\x
\> 0\\. The lower tail is governed by \\ap\\, the upper tail by \\aq\\:
moments exist up to, but not including the order \\aq\\.

Several distributions are special cases:

- Burr XII (Singh-Maddala):

  `shape2 = 1`

- Dagum (Burr III):

  `shape3 = 1`

- log-logistic (Fisk):

  `shape2 = 1, shape3 = 1`, the default

- beta prime:

  `shape1 = 1`

- Lomax (Pareto II):

  `shape1 = 1, shape2 = 1`, which is the generalized Pareto distribution
  [`dgpd()`](dpqr-gpd.md) with scale `scale/shape3` and shape `1/shape3`

The generalized gamma distribution [`dgengamma()`](dpqr-gengamma.md) is
a limiting case for large \\q\\.

## References

McDonald, J. B. (1984) Some generalized functions for the size
distribution of income. *Econometrica*, **52**(3), 647–663.

Kleiber, C. and Kotz, S. (2003) *Statistical Size Distributions in
Economics and Actuarial Sciences*. Wiley.

## See also

[distributions-overview](distributions-overview.md);
[`mgb2()`](cont-moments.md), [`dgengamma()`](dpqr-gengamma.md),
[`dgpd()`](dpqr-gpd.md)

## Examples

``` r
dgb2(c(0.5, 1, 2), shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#> [1] 0.89309771 0.45924138 0.08460519
pgb2(c(0.5, 1, 2), shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#> [1] 0.3721062 0.7125713 0.9307978
qgb2(c(0.5, 0.95, 0.99), shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#> [1] 0.6526258 2.2776472 4.1142303
rgb2(5, shape1 = 2, scale = 1, shape2 = 0.8, shape3 = 1.5)
#> [1] 1.6488503 0.9540925 1.0645041 0.6749582 1.0531882

# Lomax distribution with shape 3 and scale 2
all.equal(pgb2(1:3, shape1 = 1, scale = 2, shape2 = 1, shape3 = 3),
          pgpd(1:3, scale = 2 / 3, shape = 1 / 3))
#> [1] TRUE
```
