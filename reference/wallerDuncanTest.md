# Waller-Duncan k-Ratio t Test Following Anova

A Bayesian post hoc procedure for all pairwise comparisons of factor
level means. Instead of controlling a type I error rate, it minimises
the Bayes risk under additive linear loss, given the ratio of the
seriousness of type I to type II errors.

## Usage

``` r
wallerDuncanTest(x, ...)

# Default S3 method
wallerDuncanTest(x, g = NULL, kRatio = 100, ...)

# S3 method for class 'formula'
wallerDuncanTest(formula, data, subset, na.action, ...)

# S3 method for class 'aov'
wallerDuncanTest(x, which = NULL, kRatio = 100, ...)

# S3 method for class 'WallerDuncanTest'
print(x, digits = getOption("digits", 3), ...)
```

## Arguments

- x:

  either a fitted model object, usually an
  [`aov()`](https://rdrr.io/r/stats/aov.html) fit, or a numeric response
  vector, in which case `g` must be given.

- ...:

  further arguments, currently not used.

- g:

  the grouping variable, used when `x` is a response vector.

- kRatio:

  the ratio of the seriousness of a type I error to that of a type II
  error, a single number greater than 1. Defaults to 100

- formula:

  a formula of the form `lhs ~ rhs`, where `lhs` gives the response
  values and `rhs` the corresponding groups or explanatory variables.

- data:

  an optional matrix or data frame (or similar; see
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html))
  containing the variables in the formula. By default the variables are
  taken from `environment(formula)`.

- subset:

  an optional vector specifying a subset of observations to be used in
  the analysis.

- na.action:

  a function which indicates what should happen when the data contain
  `NA`s. Defaults to `getOption("na.action")`.

- which:

  a character vector listing the main-effect terms of the fitted model
  to be compared. Defaults to all main-effect factor terms.

- digits:

  the number of significant digits to print.

## Value

An object of class `"WallerDuncanTest"`, a list with one data frame per
term. Each holds one row per pair of levels, in the order of
[`postHocTest()`](postHoc.md), with the columns

- level1, level2:

  the two levels compared.

- diff:

  the difference in the means, `level1` minus `level2`.

- msd:

  the minimum significant difference for this pair.

- signif:

  `TRUE` when `abs(diff) > msd`.

Each data frame carries the attributes `levels`, `means`, `n`,
`statistic` (the \\F\\ statistic of the term), `df` (\\q\\ and \\f\\),
`mse` and `tCrit` (\\t_B\\). The list carries `kRatio`, `orig.call` and
`method.str`.

## Details

Waller and Duncan (1969) derive a critical value \\t_B\\ that depends on
the k-ratio \\K\\, on the observed \\F\\ statistic of the term, on its
degrees of freedom \\q\\ and on the error degrees of freedom \\f\\. Two
means are declared different when their difference exceeds the minimum
significant difference \$\$MSD\_{ij} = t_B \sqrt{MSE
\left(\frac{1}{n_i} + \frac{1}{n_j}\right)}.\$\$

The dependence on \\F\\ is what sets the procedure apart: a large \\F\\
is evidence that the means differ, and the test becomes more liberal,
approaching an unadjusted t test as \\F \to \infty\\; a small \\F\\
makes it conservative. No significance level is chosen. The k-ratio
takes its place, and the customary values 50, 100 and 500 behave roughly
like comparisonwise levels of 0.10, 0.05 and 0.01.

\\t_B\\ is the root of the Bayes rule equation of Waller and Duncan
(1969), in the integral form given by Waller and Kemp (1975). The two
integrals are evaluated numerically on a log scale, so that large error
degrees of freedom, as in claims or registry data, do not underflow. For
balanced designs the result agrees with SAS (`MEANS / WALLER`).

One-way models may have any group sizes: the minimum significant
difference is then computed for every pair from its own group sizes. SAS
uses the harmonic mean of all group sizes instead, so its result differs
there.

Models with several factors must be orthogonal: proportional cell
frequencies for every pair of factors in an additive model, equal counts
in all cells when the model contains interactions. Otherwise the
marginal means and the standard error above do not belong to the
adjusted comparisons, the minimum significant difference can be far too
small, and the function stops. In orthogonal designs \\F\\ is the
statistic of the term as reported by
[`anova()`](https://rdrr.io/r/stats/anova.html). Weighted fits are not
supported.

The procedure is defined for main effects only. Interaction terms are
dropped from the default selection and rejected when requested in
`which`.

The test yields decisions, not p-values or confidence intervals. Use
[`signifDiff()`](signifDiff.md) to list, per level, the levels from
which it differs.

## References

Waller, R. A. and Duncan, D. B. (1969): A Bayes rule for the symmetric
multiple comparisons problem. *Journal of the American Statistical
Association*, 64, 1484–1503.

Waller, R. A. and Kemp, K. E. (1975): Computations of Bayesian t-values
for multiple comparisons. *Journal of Statistical Computation and
Simulation*, 4, 169–171.

Steel, R. G. D., Torrie, J. H. and Dickey, D. A. (1997): *Principles and
Procedures of Statistics, A Biometrical Approach*. McGraw-Hill.

## See also

[`postHocTest()`](postHoc.md), [`scheffeTest()`](scheffeTest.md),
[`signifDiff()`](signifDiff.md)

Other test.posthoc: [`compactLetters()`](compactLetters.md),
[`conoverTest()`](conoverTest.md), [`dscfTest()`](dscfTest.md),
[`dunnTest()`](dunnTest.md), [`dunnettTest()`](dunnettTest.md),
[`gamesHowellTest()`](gamesHowellTest.md),
[`nemenyiTest()`](nemenyiTest.md),
[`plot.PostHocTest()`](plot.PostHocTest.md), [`postHoc`](postHoc.md),
[`scheffeTest()`](scheffeTest.md), [`signifDiff()`](signifDiff.md),
[`steelTest()`](steelTest.md)

## Examples

``` r
# red clover data, SAS/STAT User's Guide, PROC ANOVA, Example 2
clover <- data.frame(
  strain = factor(rep(c("3DOK1", "3DOK5", "3DOK4", "3DOK7", "3DOK13",
                        "COMPOS"), each = 5)),
  nitrogen = c(19.4, 32.6, 27.0, 32.1, 33.0,  17.7, 24.8, 27.9, 25.2, 24.3,
               17.0, 19.4,  9.1, 11.9, 15.8,  20.7, 21.0, 20.5, 18.8, 18.6,
               14.3, 14.4, 11.8, 11.6, 14.2,  17.3, 19.4, 19.1, 16.9, 20.8))

r <- wallerDuncanTest(nitrogen ~ strain, data = clover)
r
#> 
#>   Posthoc multiple comparisons of means: Waller-Duncan k-ratio t test (k-ratio = 100)
#> 
#> Fit: stats::aov(formula = nitrogen ~ strain, data = clover)
#> 
#> $strain
#> F = 14.37 on 5 and 24 df, critical t = 1.919
#>                 diff      msd signif
#> 3DOK13-3DOK1  -15.56 4.166544      *
#> 3DOK4-3DOK1   -14.18 4.166544      *
#> 3DOK5-3DOK1    -4.84 4.166544      *
#> 3DOK7-3DOK1    -8.90 4.166544      *
#> COMPOS-3DOK1  -10.12 4.166544      *
#> 3DOK4-3DOK13    1.38 4.166544       
#> 3DOK5-3DOK13   10.72 4.166544      *
#> 3DOK7-3DOK13    6.66 4.166544      *
#> COMPOS-3DOK13   5.44 4.166544      *
#> 3DOK5-3DOK4     9.34 4.166544      *
#> 3DOK7-3DOK4     5.28 4.166544      *
#> COMPOS-3DOK4    4.06 4.166544       
#> 3DOK7-3DOK5    -4.06 4.166544       
#> COMPOS-3DOK5   -5.28 4.166544      *
#> COMPOS-3DOK7   -1.22 4.166544       
#> 
#> ---
#> '*' the difference exceeds the minimum significant difference
#> 
## critical t 1.919, MSD 4.167 (SAS: 1.91873, 4.1665)

signifDiff(r, labels = "names")
#> 
#>   Posthoc multiple comparisons of means: Waller-Duncan k-ratio t test (k-ratio = 100)
#>     levels a level differs from, at k-ratio = 100
#> 
#> $strain
#>        label  diff                                    
#> 3DOK1  3DOK1  3DOK13+, 3DOK4+, 3DOK5+, 3DOK7+, COMPOS+
#> 3DOK13 3DOK13 3DOK1-, 3DOK5-, 3DOK7-, COMPOS-         
#> 3DOK4  3DOK4  3DOK1-, 3DOK5-, 3DOK7-                  
#> 3DOK5  3DOK5  3DOK1-, 3DOK13+, 3DOK4+, COMPOS+        
#> 3DOK7  3DOK7  3DOK1-, 3DOK13+, 3DOK4+                 
#> COMPOS COMPOS 3DOK1-, 3DOK13+, 3DOK5-                 
#> 
#> ---
#> Sign codes:  '+' mean of the row level is higher than the listed one, '-' lower
#> 

# a stricter k-ratio
wallerDuncanTest(nitrogen ~ strain, data = clover, kRatio = 500)
#> 
#>   Posthoc multiple comparisons of means: Waller-Duncan k-ratio t test (k-ratio = 500)
#> 
#> Fit: stats::aov(formula = nitrogen ~ strain, data = clover)
#> 
#> $strain
#> F = 14.37 on 5 and 24 df, critical t = 2.560
#>                 diff      msd signif
#> 3DOK13-3DOK1  -15.56 5.558173      *
#> 3DOK4-3DOK1   -14.18 5.558173      *
#> 3DOK5-3DOK1    -4.84 5.558173       
#> 3DOK7-3DOK1    -8.90 5.558173      *
#> COMPOS-3DOK1  -10.12 5.558173      *
#> 3DOK4-3DOK13    1.38 5.558173       
#> 3DOK5-3DOK13   10.72 5.558173      *
#> 3DOK7-3DOK13    6.66 5.558173      *
#> COMPOS-3DOK13   5.44 5.558173       
#> 3DOK5-3DOK4     9.34 5.558173      *
#> 3DOK7-3DOK4     5.28 5.558173       
#> COMPOS-3DOK4    4.06 5.558173       
#> 3DOK7-3DOK5    -4.06 5.558173       
#> COMPOS-3DOK5   -5.28 5.558173       
#> COMPOS-3DOK7   -1.22 5.558173       
#> 
#> ---
#> '*' the difference exceeds the minimum significant difference
#> 

# two-factor model, main effects only
wallerDuncanTest(aov(breaks ~ wool + tension, data = warpbreaks),
                 which = "tension")
#> 
#>   Posthoc multiple comparisons of means: Waller-Duncan k-ratio t test (k-ratio = 100)
#> 
#> Fit: aov(formula = breaks ~ wool + tension, data = warpbreaks)
#> 
#> $tension
#> F = 7.54 on 2 and 50 df, critical t = 1.927
#>           diff     msd signif
#> M-L -10.000000 7.46372      *
#> H-L -14.722222 7.46372      *
#> H-M  -4.722222 7.46372       
#> 
#> ---
#> '*' the difference exceeds the minimum significant difference
#> 
```
