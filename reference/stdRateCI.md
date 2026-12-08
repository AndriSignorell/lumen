# Confidence Intervals for Directly Standardized Rates

`stdRateCI()` computes directly standardized event rates, such as age
and sex standardized incidence, prevalence or mortality, with confidence
intervals. The same calculation extrapolates counts from a stratified
sample to a population of known structure.

## Usage

``` r
stdRateCI(
  x,
  n,
  std,
  groups = NULL,
  conf.level = 0.95,
  sides = c("two.sided", "left", "right"),
  method = c("fay-feuer", "tiwari", "wald"),
  fpc = FALSE,
  output = c("rate", "count")
)
```

## Arguments

- x:

  number of events per stratum, non-negative integers.

- n:

  population or person-time per stratum, positive numbers.

- std:

  standard population per stratum, non-negative numbers. Only the
  proportions matter for a rate. A single set of strata is recycled over
  all `groups`, provided that these list the strata in the same order.

- groups:

  optional vector, as long as `x`, defining the groups (e.g. regions or
  years) for which separate rates are computed.

- conf.level:

  confidence level, defaults to 0.95.

- sides:

  a character string specifying the side of the confidence interval,
  must be one of `"two.sided"` (default), `"left"` or `"right"`.
  `"left"` reports the lower limit and opens the upper one to `Inf`,
  `"right"` reports the upper limit and opens the lower one to 0. With
  `fpc` the open side ends at what the sample leaves possible: at least
  the cases observed, at most these and all persons not observed.

- method:

  character string specifying which method to use; this can be one out
  of: `"fay-feuer"` (default), `"tiwari"` and `"wald"`. See details.

- fpc:

  logical, should a finite population correction be applied? Defaults to
  `FALSE`. See section Population or process.

- output:

  one of `"rate"` (default) or `"count"`, the latter for the number of
  events in the population `std`.

## Value

Without `groups`, a named numeric vector with elements:

- `est`:

  standardized rate or extrapolated count.

- `lci`:

  lower confidence interval bound.

- `uci`:

  upper confidence interval bound.

With `groups`, a data frame with one row per group and the columns
`est`, `lci`, `uci`, `groups`, and the totals `x` and `n` of the group.
The result for a group with missing values is `NA`.

## Details

Each element of `x`, `n` and `std` describes one stratum, e.g. one
combination of age class and sex. The counts are assumed to be
independent with \\X_i \sim \mathrm{Poisson}(n_i\lambda_i)\\. The
standardized rate is the weighted sum \$\$\hat{\theta} = \sum_i w_i x_i,
\quad w_i = \frac{s_i}{n_i \sum_j s_j}\$\$ with the standard population
\\s_i\\. With `output = "count"` the result is multiplied by \\\sum_j
s_j\\. If `std` is the target population, this is the number of events
to be expected there, \\\sum_i x_i s_i / n_i\\.

**Fay-Feuer** (default): The gamma interval of Fay and Feuer (1997).
With a single stratum it is the exact Garwood interval, see
[`poissonCI()`](poissonCI.md). It retains at least the nominal coverage
in all known cases, and is conservative if the weights vary a lot.

**Tiwari**: The modification by Tiwari, Clegg and Zou (2006). The upper
limit uses the average instead of the largest weight, which gives a
shorter interval. The lower limit is that of Fay and Feuer.

**Wald**: The normal approximation with variance \\\sum_i w_i^2 x_i\\,
adequate for large counts only.

## Population or process?

By default the interval refers to the underlying rate, the observed
population being one realization of it. This is the usual view in
epidemiology, and the appropriate one for comparing regions or years.

With `fpc = TRUE` the interval refers to the number of cases that
actually exist in the finite population `std`, of which the `n` are a
sample drawn without replacement. Only the unobserved remainder is
uncertain. This applies to persons with at most one event each, as for a
prevalence: `x`, `n` and `std` must be whole numbers with
`x <= n <= std`, and `std` the real population, not a standard
population.

With a single stratum, strata observed completely apart, this is the
exact hypergeometric interval of [`hyperCI()`](hyperCI.md), method
`"clopper-pearson"`. With several strata the number of unobserved cases
is described by a negative binomial distribution, the discrete
counterpart of the gamma distribution of Fay and Feuer: every case is
taken to be observed with probability \\n_i/s_i\\, the moments are
summed over the strata, and the upper limit allows for one more case in
the stratum with the largest weight. There is no proof that this retains
the nominal coverage. It did so in all the scenarios examined, by
calculation for two and by simulation for up to 20 strata, with 95%
intervals, sampling fractions from 3% to 100% and mostly rare
conditions. There the intervals tended to be too wide. `"tiwari"` and
`"wald"` are not available, as they can fall far below the nominal
coverage here.

In both cases the observed are taken to be a random sample of their
stratum. Selection within the strata, e.g. by choice of the insurer, is
not covered by the interval.

## References

Fay, M. P. and Feuer, E. J. (1997) Confidence intervals for directly
standardized rates: a method based on the gamma distribution.
*Statistics in Medicine*, **16**(7), pp. 791-801.

Tiwari, R. C., Clegg, L. X. and Zou, Z. (2006) Efficient interval
estimation for age-adjusted cancer rates. *Statistical Methods in
Medical Research*, **15**(6), pp. 547-569.

## See also

[`poissonCI()`](poissonCI.md) for crude rates, and for indirectly
standardized ones (SMR) with the expected count as `n`,
[`poissonRatioCI()`](poissonRatioCI.md)

Other ci.proportion: [`binomCI()`](binomCI.md),
[`binomDiffCI()`](binomDiffCI.md),
[`binomPairedDiffCI()`](binomPairedDiffCI.md),
[`binomRatioCI()`](binomRatioCI.md), [`hyperCI()`](hyperCI.md),
[`multinomCI()`](multinomCI.md), [`prevCI()`](prevCI.md)

## Examples

``` r

d <- data.frame(
  age = c("<60", "60-69", "70-79", "80+"),
  x   = c(12, 85, 240, 190),             # cases
  n   = c(90000, 18000, 12000, 6000),    # insured persons
  std = c(6.6e6, 1.0e6, 7.5e5, 4.8e5)    # whole population
)

# standardized prevalence per 100'000
with(d, stdRateCI(x, n / 1e5, std))
#>      est      lci      uci 
#> 405.4612 371.2522 442.1076 

# number of cases in the whole population
with(d, stdRateCI(x, n, std, output = "count"))
#>      est      lci      uci 
#> 35802.22 32781.57 39038.10 

# ... as a fixed, finite population
with(d, stdRateCI(x, n, std, output = "count", fpc = TRUE))
#>      est      lci      uci 
#> 35802.22 32803.00 39014.00 

# several regions
dd <- rbind(cbind(d, region = "A"),
            transform(d, x = c(8, 40, 150, 160), region = "B"))
with(dd, stdRateCI(x, n, std, groups = region))
#>           est         lci         uci groups   x      n
#> 1 0.004054612 0.003712522 0.004421076      A 527 126000
#> 2 0.002829432 0.002541290 0.003142421      B 358 126000
```
