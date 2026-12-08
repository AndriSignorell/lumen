# Beta-Binomial Distribution

Density, distribution function, quantile function and random generation
for the beta-binomial distribution: the number of successes in a
cluster, if the probability of success varies between the clusters.
Typical applications are prevalences that differ between regions,
families or hospitals more than a binomial distribution allows for.

## Usage

``` r
dbetabinom(x, size, prob, rho = 0, log = FALSE)

pbetabinom(q, size, prob, rho = 0, lower.tail = TRUE, log.p = FALSE)

qbetabinom(p, size, prob, rho = 0, lower.tail = TRUE, log.p = FALSE)

rbetabinom(n, size, prob, rho = 0)
```

## Arguments

- x, q:

  vector of quantiles.

- size:

  number of trials, a non-negative whole number, vectorized.

- prob:

  mean probability of success, vectorized.

- rho:

  intraclass correlation, in \\\[0, 1)\\, vectorized.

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

`dbetabinom()` gives the density, `pbetabinom()` gives the distribution
function, `qbetabinom()` gives the quantile function, and `rbetabinom()`
generates random deviates.

## Details

The probability of a cluster follows a beta distribution with mean
`prob`. The parameter `rho` is the correlation between two members of
the same cluster (intraclass correlation). The number of successes has
mean \\np\\ and variance \$\$n p (1 - p) \[1 + (n - 1) \rho\]\$\$ with
\\n\\ = `size`, where the factor in brackets is the design effect of the
clusters. For `rho = 0` the distribution is the binomial one.

In terms of the shape parameters \\\alpha\\ and \\\beta\\ of the beta
distribution it is \$\$p = \frac{\alpha}{\alpha + \beta}, \quad \rho =
\frac{1}{\alpha + \beta + 1}\$\$ and vice versa \\\alpha = p(1 -
\rho)/\rho\\ and \\\beta = (1 - p)(1 - \rho)/\rho\\.

`pbetabinom()` and `qbetabinom()` sum up the density; the effort is
proportional to `size` for each different combination of the parameters.
For `rho = 0` the functions of the binomial distribution are used.

## References

Skellam, J. G. (1948) A probability distribution derived from the
binomial distribution by regarding the probability of success as
variable between the sets of trials. *Journal of the Royal Statistical
Society, Series B*, **10**(2), 257–261.

## See also

[distributions-overview](distributions-overview.md);
[`mbetabinom()`](disc-moments.md),
[`dbinom()`](https://rdrr.io/r/stats/Binomial.html)

## Examples

``` r
dbetabinom(0:5, size = 5, prob = 0.3, rho = 0.2)
#> [1] 0.299744 0.264480 0.200640 0.133760 0.073920 0.027456
pbetabinom(0:5, size = 5, prob = 0.3, rho = 0.2)
#> [1] 0.299744 0.564224 0.764864 0.898624 0.972544 1.000000
qbetabinom(c(0.025, 0.975), size = 1000, prob = 0.02, rho = 0.005)
#> [1]  4 46
rbetabinom(5, size = 1000, prob = 0.02, rho = 0.005)
#> [1] 22 13 33 34 12

# much wider than the binomial distribution
qbinom(c(0.025, 0.975), size = 1000, prob = 0.02)
#> [1] 12 29
```
