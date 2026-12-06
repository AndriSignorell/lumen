# Changelog

## lumen (development version)

- New [`skillingsMackTest()`](../reference/skillingsMackTest.md):
  Friedman-type rank test for block designs with an arbitrary pattern of
  missing values (Skillings and Mack, 1981). Reproduces
  [`friedman.test()`](https://rdrr.io/r/stats/friedman.test.html) on
  complete data, including its tie correction, and Durbin’s test on
  balanced incomplete block designs. `method = "permutation"` gives a
  Monte Carlo p-value.
- New [`wallerDuncanTest()`](../reference/wallerDuncanTest.md): Bayesian
  k-ratio t test for all pairwise comparisons of main-effect means
  (Waller and Duncan, 1969). Critical values agree with SAS
  (`MEANS / WALLER`) and stay finite for large error degrees of freedom.
  [`signifDiff()`](../reference/signifDiff.md) accepts its result.
- [`quantileCI()`](../reference/quantileCI.md) and
  [`medianCI()`](../reference/medianCI.md) gain `method = "hd"`:
  Harrell-Davis estimate with a bootstrap interval (percentile by
  default, as Wilcox’s `qcipb()`). The estimator lives in
  `R/hdQuantile.R`, shared byte-for-byte with DescToolsX
  (`quantileX(type = "hd")`).
- Documentation: the default bootstrap type of
  [`quantileCI()`](../reference/quantileCI.md) and
  [`medianCI()`](../reference/medianCI.md) (`method = "boot"`) is
  `"bca"`, not `"basic"` resp. `"perc"` as stated before.

## lumen 0.1.3

First release on CRAN.

lumen is the inferential layer of the DescToolsX package suite. It
brings together classical, robust, nonparametric and specialised
hypothesis tests, confidence intervals for the common estimands, and
probability distributions not available in base R. The package can be
used on its own; it does not require the higher-level packages of the
suite.

### One interface throughout

- All tests return ordinary `"htest"` objects, so they print, extract
  and combine like the procedures in base R.
- Confidence intervals follow one argument convention (`conf.level`,
  `sides`, `method`) across proportions, counts, location, scale and
  correlation, and return the estimate with its bounds `lci` and `uci`.
- Tests with group comparisons offer both a default and a formula
  interface.

### Highlights

- **Location and scale:** Brunner-Munzel with exact and Monte Carlo
  permutation inference
  ([`brunnerMunzelTest()`](../reference/brunnerMunzelTest.md)), Mood’s
  median test, Yuen’s trimmed t-test, Moses, Siegel-Tukey, Levene and
  variance tests. Confidence intervals for the difference of two medians
  ([`medianDiffCI()`](../reference/medianDiffCI.md)) by the
  distribution-free method of Bonett and Price, which does not assume
  equally shaped distributions, or by bootstrap.
- **Trend and order:** Jonckheere-Terpstra with exact inference in the
  presence of ties
  ([`jonckheereTerpstraTest()`](../reference/jonckheereTerpstraTest.md)),
  Cox-Stuart, Page, Cochran-Armitage and Mantel trend tests.
- **Categorical data:** Barnard’s unconditional exact test with its own
  C++ engine ([`barnardTest()`](../reference/barnardTest.md)), G-test,
  Breslow-Day, Woolf, Stuart-Maxwell, Bhapkar, Cochran’s Q and Lehmacher
  tests.
- **Proportions and counts:** [`binomCI()`](../reference/binomCI.md)
  with 18 methods, including Blaker and Wang’s admissible exact
  interval, plus intervals for differences, ratios and paired designs,
  hypergeometric ([`hyperCI()`](../reference/hyperCI.md)), multinomial
  and Poisson rates.
- **Post-hoc comparisons:** [`postHocTest()`](../reference/postHoc.md)
  collects the procedures behind one interface, with a plot method; also
  Games-Howell, Dunn, Conover, Nemenyi, Dunnett, Scheffe, Steel and
  Dwass-Steel-Critchlow-Fligner tests, and
  [`signifDiff()`](../reference/signifDiff.md) for a compact per-level
  summary.
- **Goodness of fit and time series:** Anderson-Darling, Cramer-von
  Mises, Lilliefors, Shapiro-Francia, Jarque-Bera; ADF, KPSS,
  Durbin-Watson, Breusch-Godfrey, Breusch-Pagan, runs and von Neumann
  tests.
- **Bootstrap:** [`bootCI()`](../reference/bootCI.md) for arbitrary
  statistics; confidence intervals for the MAD and its two-sample
  difference and ratio run in parallel C++ (Rcpp, RcppArmadillo,
  RcppParallel).
- **Distributions:** Benford, Dirichlet, Frechet, GEV, GPD, Gompertz,
  Gumbel, reverse Weibull, triangular, order statistics and more, with
  `m*()` functions for the moments of common distributions.

### Acknowledgements

lumen builds on code and ideas from many authors, listed as contributors
in the DESCRIPTION file.

Parts of the code and documentation were reviewed with the help of large
language models (OpenAI Codex, Anthropic Claude). Every suggestion was
assessed, edited and verified by the maintainer, who remains solely
responsible for the content of this package.
