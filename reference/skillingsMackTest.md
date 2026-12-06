# Skillings-Mack Test for Block Designs with Missing Values

A Friedman-type rank test for differences between treatments in a block
design with an arbitrary pattern of missing observations, missing by
design (incomplete block designs) or completely at random. A general
missing-at-random mechanism does not guarantee the exchangeability
within blocks that the test relies on.

## Usage

``` r
skillingsMackTest(y, ...)

# Default S3 method
skillingsMackTest(
  y,
  groups,
  blocks,
  method = c("asymptotic", "permutation"),
  nPerm = 10000,
  ...
)

# S3 method for class 'formula'
skillingsMackTest(formula, data, subset, na.action = na.pass, ...)
```

## Arguments

- y:

  either a numeric vector of data values, or a data matrix with the
  blocks in the rows and the groups in the columns.

- ...:

  further arguments to be passed to or from methods.

- groups:

  a vector giving the group for the corresponding elements of `y` if
  this is a vector; ignored if `y` is a matrix. If not a factor object,
  it is coerced to one.

- blocks:

  a vector giving the block for the corresponding elements of `y` if
  this is a vector; ignored if `y` is a matrix. If not a factor object,
  it is coerced to one.

- method:

  the method for the p-value, either `"asymptotic"` (the default,
  chi-squared approximation) or `"permutation"` (Monte Carlo)

- nPerm:

  the number of permutations for `method = "permutation"`. Defaults to
  10000

- formula:

  a formula of the form `y ~ groups | blocks`.

- data:

  an optional data frame containing the variables in `formula`.

- subset:

  an optional expression specifying a subset of observations, evaluated
  in `data`, as in
  [`friedman.test()`](https://rdrr.io/r/stats/friedman.test.html).

- na.action:

  a function which indicates what should happen when the data contain
  `NA`s. Defaults to
  [`na.pass()`](https://rdrr.io/r/stats/na.fail.html), which keeps
  missing responses as missing cells.

## Value

A list with class `"htest"` containing:

- statistic:

  the Skillings-Mack statistic \\T\\.

- parameter:

  the degrees of freedom of the chi-squared approximation.

- p.value:

  the p-value of the test.

- method:

  the character string `"Skillings-Mack test"`, followed by the method
  of the p-value.

- data.name:

  a character string giving the names of the data.

## Details

Within every block the observed values are ranked, using midranks for
ties, and the missing cells receive the average rank \\(k_i + 1)/2\\ of
the block, \\k_i\\ being its number of observations. The centred ranks
are weighted by \\\sqrt{12/(k_i + 1)}\\, so that blocks with more
observations, which carry more information, count more. Summing over the
blocks gives an adjusted rank sum \\A_j\\ per treatment, and the
statistic is the quadratic form \$\$T = A^\top \Sigma^- A,\$\$ with
\\\Sigma^-\\ a generalised inverse of the null covariance matrix of
\\A\\. Under the null hypothesis of no treatment effect, \\T\\ is
asymptotically chi-squared distributed with degrees of freedom equal to
the rank of \\\Sigma\\. This is \\k - 1\\ when the groups are connected
through informative blocks, i.e. blocks whose observations are not all
tied. A completely tied block contributes nothing to \\\Sigma\\, so if
it is the only link between two sets of groups, the rank drops although
the design itself is connected.

\\\Sigma\\ is computed conditionally on the observed ranks, as the
permutation covariance within each block. Without ties this is exactly
the matrix of Skillings and Mack (1981); with ties it carries the usual
tie correction. The test therefore reproduces
[`friedman.test()`](https://rdrr.io/r/stats/friedman.test.html),
including its tie correction, on complete data, and the test of Durbin
(1951) on balanced incomplete block designs.

Blocks with fewer than two observations carry no information and are
dropped. Groups without any observation are dropped with a warning.
Replicated cells, i.e. more than one observation for a combination of
block and group, are not allowed.

The chi-squared approximation can be poor in small designs and with many
ties. `method = "permutation"` then gives a Monte Carlo p-value from
`nPerm` independent within-block permutations, computed as \\(b +
1)/(n\_{Perm} + 1)\\ with \\b\\ the number of permuted statistics at
least as large as the observed one, so that it is never 0 (Phipson and
Smyth, 2010). \\\Sigma\\ does not depend on the permutation, so every
replicate costs one quadratic form.

If `y` is a matrix, the blocks are taken from its rows and the groups
from its columns, as in
[`friedman.test()`](https://rdrr.io/r/stats/friedman.test.html); missing
cells are `NA`.

## References

Skillings, J. H. and Mack, G. A. (1981): On the use of a Friedman-type
statistic in balanced and unbalanced block designs. *Technometrics*, 23,
171–177.

Durbin, J. (1951): Incomplete blocks in ranking experiments. *British
Journal of Statistical Psychology*, 4, 85–90.

Phipson, B. and Smyth, G. K. (2010): Permutation p-values should never
be zero: calculating exact p-values when permutations are randomly
drawn. *Statistical Applications in Genetics and Molecular Biology*,
9(1), Article 39.

Chatfield, M. and Mander, A. (2009): The Skillings-Mack test (Friedman
test when there are missing data). *The Stata Journal*, 9, 299–305.

## See also

[`friedman.test()`](https://rdrr.io/r/stats/friedman.test.html),
[`pageTest()`](pageTest.md), [`cochranQTest()`](cochranQTest.md)

Other test.location: [`brunnerMunzelTest()`](brunnerMunzelTest.md),
[`hotellingT2Test()`](hotellingT2Test.md),
[`moodMedianTest()`](moodMedianTest.md), [`signTest()`](signTest.md),
[`tTestSummary()`](tTestSummary.md),
[`vanDerWaerdenTest()`](vanDerWaerdenTest.md),
[`yuenTTest()`](yuenTTest.md), [`zTest()`](zTest.md)

## Examples

``` r
# Skillings and Mack (1981), Table 1: four methods of assembling a
# product (columns), nine blocks (rows), four values missing
assembly <- matrix(c(
  3.2, 4.1, 3.8, 4.2,
  3.1, 3.9, 3.4, 4.0,
  4.3, 3.5, 4.6, 4.8,
  3.5, 3.6, 3.9, 4.0,
  3.6, 4.2, 3.7, 3.9,
  4.5, 4.7, 3.7,  NA,
   NA, 4.2, 3.4,  NA,
  4.3, 4.6, 4.4, 4.9,
  3.5,  NA, 3.7, 3.9),
  ncol = 4, byrow = TRUE, dimnames = list(NULL, LETTERS[1:4]))

skillingsMackTest(assembly)
#> 
#>  Skillings-Mack test
#> 
#> data:  assembly
#> Skillings-Mack chi-squared = 15.493, df = 3, p-value = 0.00144
#> 

# small design: Monte Carlo p-value
skillingsMackTest(assembly, method = "permutation")
#> 
#>  Skillings-Mack test (permutation, 10000 replicates)
#> 
#> data:  assembly
#> Skillings-Mack chi-squared = 15.493, df = 3, p-value = 2e-04
#> 

# long format, missing cells as absent rows
d <- na.omit(data.frame(
  y      = as.vector(t(assembly)),
  method = rep(LETTERS[1:4], times = 9),
  block  = rep(1:9, each = 4)))
skillingsMackTest(y ~ method | block, data = d)
#> 
#>  Skillings-Mack test
#> 
#> data:  y ~ method | block
#> Skillings-Mack chi-squared = 15.493, df = 3, p-value = 0.00144
#> 

# on complete data the test is Friedman's
wa <- warpbreaks[warpbreaks$wool == "A", ]
skillingsMackTest(wa$breaks, groups = wa$tension, blocks = rep(1:9, 3))
#> 
#>  Skillings-Mack test
#> 
#> data:  wa$breaks, wa$tension and rep(1:9, 3)
#> Skillings-Mack chi-squared = 8.6286, df = 2, p-value = 0.01338
#> 
friedman.test(wa$breaks, wa$tension, rep(1:9, 3))
#> 
#>  Friedman rank sum test
#> 
#> data:  wa$breaks, wa$tension and rep(1:9, 3)
#> Friedman chi-squared = 8.6286, df = 2, p-value = 0.01338
#> 
```
