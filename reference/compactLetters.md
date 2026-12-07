# Compact Letter Display of Pairwise Comparisons

Summarises all pairwise comparisons of a post hoc test by letters. Two
levels sharing a letter are not significantly different, two levels
without a common letter are.

## Usage

``` r
compactLetters(x, ...)

# S3 method for class 'PostHocTest'
compactLetters(x, sig.level = NULL, decreasing = TRUE, ...)

# S3 method for class 'rankTest'
compactLetters(x, sig.level = 0.05, decreasing = TRUE, ...)

# S3 method for class 'WallerDuncanTest'
compactLetters(x, decreasing = TRUE, ...)

# S3 method for class 'pairwise.htest'
compactLetters(x, sig.level = 0.05, estimate = NULL, decreasing = TRUE, ...)

# S3 method for class 'matrix'
compactLetters(x, sig.level = 0.05, estimate = NULL, decreasing = TRUE, ...)

# S3 method for class 'compactLetters'
print(x, legend = TRUE, ...)
```

## Arguments

- x:

  an object of class `PostHocTest` as returned by
  [`postHocTest()`](postHoc.md), [`scheffeTest()`](scheffeTest.md) or
  [`gamesHowellTest()`](gamesHowellTest.md), of class `rankTest` as
  returned by [`dunnTest()`](dunnTest.md),
  [`conoverTest()`](conoverTest.md), [`nemenyiTest()`](nemenyiTest.md)
  or [`dscfTest()`](dscfTest.md), of class `WallerDuncanTest` as
  returned by [`wallerDuncanTest()`](wallerDuncanTest.md), of class
  `pairwise.htest` as returned by
  [`pairwise.t.test()`](https://rdrr.io/r/stats/pairwise.t.test.html)
  and friends, or a symmetric matrix of either p-values or logical
  values, `TRUE` denoting a significant difference. In a matrix the
  diagonal is ignored and one of the triangles may be `NA`.

- ...:

  further arguments, not used so far.

- sig.level:

  the significance level; defaults to `1 - conf.level` of a
  `PostHocTest` object, and to 0.05 where no confidence level is stored.
  Not used for `WallerDuncanTest` objects and logical matrices.

- decreasing:

  logical; if `TRUE` (default), the letter `a` is given to the level
  with the largest estimate, otherwise to the one with the smallest.

- estimate:

  a numeric vector with the location estimates of the levels, used for
  sorting. If named, it is matched by name, otherwise it must be in the
  order of the levels.

- legend:

  logical; if `TRUE`, the meaning of the letters is printed as a footer,
  separated by a rule.

## Value

a list of class `"compactLetters"` with one data frame per term, each
holding the columns `estimate` (omitted if not available) and `letters`,
with the levels as row names. The significance level is kept in the
attribute `sig.level`. Beyond 26 letters the upper case letters are
used, followed by `a1`, `b1` and so on.

## Details

A shared letter means that the null hypothesis was *not rejected* for
this pair. It does not mean that the two levels are equal, and the
relation is not transitive: with the letters `a`, `ab` and `b`, the
second level is distinguishable from neither of the others, yet these
differ from each other. Were a shared letter to mean equality, the first
and the third level would have to be equal, too.

The letters are built from the decisions alone, so the display is valid
for any pattern of significances, including those which occur with
unequal group sizes or variances and cannot be drawn by underlining
sorted means. They are found by the insert-and-absorb algorithm with
subsequent sweeping (Piepho, 2004). The result always reproduces the
decisions, and no letter in it can be left out. The smallest possible
number of letters is not guaranteed in rare cases, as finding it is an
NP-hard problem (Gramm et al., 2007).

The levels are sorted by the location estimate the test is based on: the
mean for `PostHocTest` and `WallerDuncanTest` objects, the mean rank for
[`dunnTest()`](dunnTest.md), [`conoverTest()`](conoverTest.md) and
[`nemenyiTest()`](nemenyiTest.md). [`dscfTest()`](dscfTest.md) ranks
each pair separately, there the group medians are used. Where no
estimate is available, the order of the levels is kept.

The display is only defined for complete sets of two-sided comparisons.
The function stops for comparisons with a control
([`dunnettTest()`](dunnettTest.md), [`steelTest()`](steelTest.md)), for
user-defined contrasts in [`scheffeTest()`](scheffeTest.md), for
one-sided tests and if any comparison is missing, as a shared letter
would suggest a comparison which was never made. Note that
`pairwise.htest` objects do not hold the alternative, so it cannot be
checked for them.

## References

Piepho, H.-P. (2004): An algorithm for a letter-based representation of
all-pairwise comparisons. *Journal of Computational and Graphical
Statistics*, 13(2), 456–466.

Gramm, J., Guo, J., Hüffner, F., Niedermeier, R., Piepho, H.-P. and
Schmid, R. (2007): Algorithms for compact letter displays: Comparison
and evaluation. *Computational Statistics & Data Analysis*, 52(2),
725–736.

## See also

[`signifDiff()`](signifDiff.md), [`postHocTest()`](postHoc.md),
[`pairwise.t.test()`](https://rdrr.io/r/stats/pairwise.t.test.html)

Other test.posthoc: [`conoverTest()`](conoverTest.md),
[`dscfTest()`](dscfTest.md), [`dunnTest()`](dunnTest.md),
[`dunnettTest()`](dunnettTest.md),
[`gamesHowellTest()`](gamesHowellTest.md),
[`nemenyiTest()`](nemenyiTest.md),
[`plot.PostHocTest()`](plot.PostHocTest.md), [`postHoc`](postHoc.md),
[`scheffeTest()`](scheffeTest.md), [`signifDiff()`](signifDiff.md),
[`steelTest()`](steelTest.md),
[`wallerDuncanTest()`](wallerDuncanTest.md)

## Examples

``` r
r.aov <- aov(breaks ~ tension, data = warpbreaks)
res <- postHocTest(r.aov, method = "hsd")

compactLetters(res)
#> 
#>   Posthoc multiple comparisons of means : Tukey HSD 
#>     compact letter display, at sig.level = 0.05
#> 
#> $tension
#>    mean letters
#> L 36.39 a      
#> M 26.39 b      
#> H 21.67 b      
#> 
#> ---
#> Levels sharing a letter are not significantly different, which does not mean they are equal
#> 

# M shares a letter with both L and H, which differ from each other
compactLetters(res, sig.level = 0.01)
#> 
#>   Posthoc multiple comparisons of means : Tukey HSD 
#>     compact letter display, at sig.level = 0.01
#> 
#> $tension
#>    mean letters
#> L 36.39 a      
#> M 26.39 ab     
#> H 21.67 b      
#> 
#> ---
#> Levels sharing a letter are not significantly different, which does not mean they are equal
#> 

# the same decisions, listed as differences
signifDiff(res, sig.level = 0.01)
#> 
#>   Posthoc multiple comparisons of means : Tukey HSD 
#>     levels a level differs from, at sig.level = 0.01
#> 
#> $tension
#>   label diff
#> L 1     3+  
#> M 2         
#> H 3     1-  
#> 
#> ---
#> Sign codes:  '+' mean of the row level is higher than the listed one, '-' lower
#> 

# rank based procedures
compactLetters(dunnTest(Ozone ~ factor(Month), data = airquality))
#> 
#>   Dunn's test of multiple comparisons using rank sums : holm 
#>     compact letter display, at sig.level = 0.05
#> 
#> $Ozone ~ factor(Month)
#>   mean rank letters
#> 7     77.90 a      
#> 8     75.23 a      
#> 6     48.72 ab     
#> 9     48.69 b      
#> 5     36.69 b      
#> 
#> ---
#> Levels sharing a letter are not significantly different, which does not mean they are equal
#> 

# supply the means for an object which does not hold them
with(warpbreaks,
  compactLetters(pairwise.t.test(breaks, tension),
                 estimate = tapply(breaks, tension, mean)))
#> 
#>   Pairwise comparisons : t tests with pooled SD 
#>     compact letter display, at sig.level = 0.05
#> 
#> $breaks and tension
#>   estimate letters
#> L    36.39 a      
#> M    26.39 b      
#> H    21.67 b      
#> 
#> ---
#> Levels sharing a letter are not significantly different, which does not mean they are equal
#> 

# any other procedure: a matrix of p-values
p <- matrix(c(  NA, 0.20, 0.01,
              0.20,   NA, 0.30,
              0.01, 0.30,   NA), nrow = 3,
            dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
compactLetters(p)
#> 
#>   Pairwise comparisons 
#>     compact letter display, at sig.level = 0.05
#> 
#> $x
#>   letters
#> A a      
#> B ab     
#> C b      
#> 
#> ---
#> Levels sharing a letter are not significantly different, which does not mean they are equal
#> 
```
