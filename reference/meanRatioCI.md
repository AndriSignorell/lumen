# Confidence Interval for the Ratio of Two Means

Calculates the confidence interval for the ratio of two means, such as
the relative costs of two groups, for independent or paired samples.

## Usage

``` r
meanRatioCI(
  x,
  y,
  conf.level = 0.95,
  sides = c("two.sided", "left", "right"),
  method = c("fieller", "wald-log", "boot"),
  paired = FALSE,
  na.rm = FALSE,
  ...
)
```

## Arguments

- x, y:

  numeric vectors of data values. The mean of `y` is the denominator.

- conf.level:

  confidence level of the interval.

- sides:

  a character string specifying the side of the confidence interval,
  must be one of `"two.sided"` (default), `"left"` or `"right"`.
  `"left"` reports the lower limit and opens the upper one to `Inf`.
  `"right"` reports the upper limit and opens the lower one to 0, or to
  `-Inf` if there are negative values.

- method:

  character string specifying which method to use; this can be one out
  of: `"fieller"` (default), `"wald-log"` and `"boot"`. See details.

- paired:

  logical, are the samples paired? Defaults to `FALSE`.

- na.rm:

  logical. Should missing values be removed? In paired samples this
  applies to the pairs. Defaults to `FALSE`, in which case a missing
  value gives `NA`.

- ...:

  bootstrap arguments `R`, `type`, `parallel` and `ncpus` for the method
  `"boot"`.

## Value

A named numeric vector with elements:

- `est`:

  ratio of the means, mean(x)/mean(y).

- `lci`:

  lower confidence interval bound.

- `uci`:

  upper confidence interval bound.

## Details

The estimate is \\\hat\theta = \bar{x}/\bar{y}\\, for paired samples as
well: it is the ratio of the means, not the mean of the individual
ratios. The variances of the samples are not assumed to be equal.

**Fieller** (default): The set of all \\\theta\\ for which \\\bar{x} -
\theta\bar{y}\\ does not differ significantly from 0 (Fieller, 1954).
For independent samples the degrees of freedom are those of
Satterthwaite, evaluated at \\\hat\theta\\. If \\\bar{y}\\ does not
differ significantly from 0, this set is not an interval; the bounds are
`NA`, with a warning.

**Wald-log**: The delta method on the logarithmic scale, for positive
means only.

**Boot**: Bootstrap intervals, see
[`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html).
Independent samples are drawn separately, paired ones by pairs. The
default type is `"bca"`. If the mean of `y` is 0 in a bootstrap sample,
as can happen with few users of a service, the bounds are `NA`, with a
warning.

Costs are typically very skewed. In large samples the first two methods
are still reliable, as they require normality of the means only. With a
few hundred observations or less and a heavy tail, all of the methods
tend to fall below the nominal coverage.

## References

Fieller, E. C. (1954) Some problems in interval estimation. *Journal of
the Royal Statistical Society, Series B*, **16**(2), pp. 175-185.

## See also

[`meanDiffCI()`](meanDiffCI.md), [`meanCI()`](meanCI.md),
[`madRatioCI()`](mad-confints.md)

Other ci.location: [`meanCI()`](meanCI.md), [`meanCIn()`](meanCIn.md),
[`meanDiffCI()`](meanDiffCI.md), [`medianCI()`](medianCI.md),
[`medianDiffCI()`](medianDiffCI.md), [`quantileCI()`](quantileCI.md),
[`sumCI()`](sumCI.md)

## Examples

``` r

set.seed(1)
cases    <- rgamma(400, shape = 0.8, scale = 15000)
controls <- rgamma(400, shape = 0.8, scale = 10000)

meanRatioCI(cases, controls)
#>      est      lci      uci 
#> 1.406053 1.202662 1.646168 
meanRatioCI(cases, controls, method = "wald-log")
#>      est      lci      uci 
#> 1.406053 1.203061 1.643296 
meanRatioCI(cases, controls, method = "boot", R = 499)
#>      est      lci      uci 
#> 1.406053 1.205654 1.633882 

# 1:1 matched pairs
meanRatioCI(cases, controls, paired = TRUE)
#>      est      lci      uci 
#> 1.406053 1.210916 1.634954 
```
