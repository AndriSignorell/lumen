# Confidence Intervals for the True Prevalence

`prevCI()` estimates the true prevalence of a condition from the
proportion of positives found by an imperfect test or case-finding
algorithm, given its sensitivity and specificity.

## Usage

``` r
prevCI(
  x,
  n,
  sens,
  spec,
  nSens = Inf,
  nSpec = Inf,
  conf.level = 0.95,
  sides = c("two.sided", "left", "right"),
  method = c("lang-reiczigel", "wilson", "clopper-pearson", "blaker")
)
```

## Arguments

- x:

  number of positives.

- n:

  number of persons tested.

- sens, spec:

  sensitivity and specificity of the test, with a sum above 1.

- nSens, nSpec:

  number of diseased and of healthy persons in which `sens` and `spec`
  have been determined. `Inf` (default) means that they are known
  exactly.

- conf.level:

  confidence level, defaults to 0.95.

- sides:

  a character string specifying the side of the confidence interval,
  must be one of `"two.sided"` (default), `"left"` or `"right"`.
  `"left"` reports the lower limit and opens the upper one to 1,
  `"right"` reports the upper limit and opens the lower one to 0.

- method:

  character string specifying which method to use; this can be one out
  of: `"lang-reiczigel"` (default), `"wilson"`, `"clopper-pearson"` and
  `"blaker"`. See details.

## Value

If recycling yields a single case, a named numeric vector with elements:

- `est`:

  estimate of the true prevalence.

- `lci`:

  lower confidence interval bound.

- `uci`:

  upper confidence interval bound.

If recycling yields multiple cases, a data frame with one row per case
is returned. Its first three columns are `est`, `lci`, and `uci`; the
remaining columns contain the recycled argument values.

## Details

All arguments are vectorized and recycled according to standard R rules.

With \\p = x/n\\ the apparent prevalence, \\Se\\ the sensitivity and
\\Sp\\ the specificity, the true prevalence is estimated by (Rogan and
Gladen, 1978) \$\$\hat{\pi} = \frac{p + Sp - 1}{Se + Sp - 1}\$\$
truncated to \\\[0, 1\]\\. An estimate of 0 says that the positives
found are not more than expected from false positives alone.

**Lang-Reiczigel** (default): The interval of Lang and Reiczigel (2014),
which accounts for the uncertainty of sensitivity and specificity,
estimated in validation samples of `nSens` diseased and `nSpec` healthy
persons.

**Wilson**, **Clopper-Pearson**, **Blaker**: The respective interval of
[`binomCI()`](binomCI.md) for the apparent prevalence, transformed as
above (Reiczigel et al., 2010). These require sensitivity and
specificity to be known exactly, i.e. `nSens` and `nSpec` to be `Inf`.

Sensitivity and specificity must hold in the population of the `n`
tested. Values from a validation study that compared patients with
another patient group, e.g. a differential diagnosis, do not apply to
the general population, but only to a corresponding group of candidates.

For a rare condition the result depends critically on the specificity:
at a prevalence of 0.2%, a specificity of 99.8% instead of 100% already
doubles the number of positives.

## References

Lang, Z. and Reiczigel, J. (2014) Confidence limits for prevalence of
disease adjusted for estimated sensitivity and specificity. *Preventive
Veterinary Medicine*, **113**(1), pp. 13-22.

Reiczigel, J., Foldi, J. and Ozsvari, L. (2010) Exact confidence limits
for prevalence of a disease with an imperfect diagnostic test.
*Epidemiology and Infection*, **138**(11), pp. 1674-1678.

Rogan, W. J. and Gladen, B. (1978) Estimating prevalence from the
results of a screening test. *American Journal of Epidemiology*,
**107**(1), pp. 71-76.

## See also

[`binomCI()`](binomCI.md), [`stdRateCI()`](stdRateCI.md)

Other ci.proportion: [`binomCI()`](binomCI.md),
[`binomDiffCI()`](binomDiffCI.md),
[`binomPairedDiffCI()`](binomPairedDiffCI.md),
[`binomRatioCI()`](binomRatioCI.md), [`hyperCI()`](hyperCI.md),
[`multinomCI()`](multinomCI.md), [`stdRateCI()`](stdRateCI.md)

## Examples

``` r

# 180 positives out of 1000, sensitivity and specificity known
prevCI(180, 1000, sens = 0.85, spec = 0.92)
#>       est       lci       uci 
#> 0.1298701 0.1005137 0.1624073 

# ... estimated in 200 patients and 300 controls: a wider interval
prevCI(180, 1000, sens = 0.85, spec = 0.92, nSens = 200, nSpec = 300)
#>       est       lci       uci 
#> 0.1298701 0.0798876 0.1758086 

# how much does the result depend on the specificity?
prevCI(180, 1000, sens = 0.85, spec = c(0.88, 0.92, 0.96))
#>          est        lci       uci   x    n sens spec nSens nSpec conf.level
#> 1 0.08219178 0.05122675 0.1165118 180 1000 0.85 0.88   Inf   Inf       0.95
#> 2 0.12987013 0.10051367 0.1624073 180 1000 0.85 0.92   Inf   Inf       0.95
#> 3 0.17283951 0.14493275 0.2037699 180 1000 0.85 0.96   Inf   Inf       0.95
#>       sides         method
#> 1 two.sided lang-reiczigel
#> 2 two.sided lang-reiczigel
#> 3 two.sided lang-reiczigel
```
