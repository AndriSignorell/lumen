# Changelog

## lumen 0.1.8

### Bug fixes

- `binomRatioCI(method = "koopman")` gave too wide upper bounds when
  `x1 == n1` (e.g. 14/14 vs. 99/478: 10.37 instead of 5.77), could
  return `[0, Inf]` there, and produced NaN warnings in
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) on arm64. The
  score statistic is now summed term by term at the restricted MLE,
  which stays valid at the boundary `p1 = 1` or `p2 = 1`; the roots are
  searched on the log scale with a widening bracket (`1/1 vs. 1/1` now
  gives 0.207–4.84 instead of `[0, Inf]`). Results agree with
  `PropCIs::riskscoreci()`.

### New features

- New distributions: generalized beta of the second kind
  ([`dgb2()`](../reference/dpqr-gb2.md)), generalized gamma
  ([`dgengamma()`](../reference/dpqr-gengamma.md)) and beta-binomial
  ([`dbetabinom()`](../reference/dpqr-betabinom.md)), with the p, q, r
  and m functions.
- [`dtrunc()`](../reference/dpqr-trunc.md) and
  [`dzinfl()`](../reference/dpqr-zinfl.md), with the p, q and r
  functions, truncate any distribution and add zeros to it.
- [`stdRateCI()`](../reference/stdRateCI.md) gives directly standardized
  rates with gamma intervals (Fay-Feuer, Tiwari), and extrapolates
  counts from a stratified sample to a population, optionally as a
  finite one (`fpc`).
- [`prevCI()`](../reference/prevCI.md) estimates the true prevalence
  from the results of an imperfect test (Rogan-Gladen), with the
  interval of Lang and Reiczigel.
- [`meanRatioCI()`](../reference/meanRatioCI.md) gives the ratio of two
  means for independent and paired samples (Fieller, log-Wald,
  bootstrap).
- [`quantileCI()`](../reference/quantileCI.md) and
  [`medianCI()`](../reference/medianCI.md) gain `weights` for sampling
  weights, with the interval of Woodruff.
- Bootstrap intervals no longer fail with “estimated adjustment ‘a’ is
  NA” if there are more observations than replicates. The default type
  is then `"perc"` instead of `"bca"`. An explicit `type = "bca"` is
  computed with jackknife influence values, which is slow for large
  samples.
- [`compactLetters()`](../reference/compactLetters.md) gives the compact
  letter display of pairwise comparisons: levels sharing a letter are
  not significantly different.
- [`signifDiff()`](../reference/signifDiff.md) supports the rank based
  tests [`dunnTest()`](../reference/dunnTest.md),
  [`conoverTest()`](../reference/conoverTest.md),
  [`nemenyiTest()`](../reference/nemenyiTest.md) and
  [`dscfTest()`](../reference/dscfTest.md).

### Bug fixes

- [`signifDiff()`](../reference/signifDiff.md) could return a wrong
  table for user-defined contrasts in
  [`scheffeTest()`](../reference/scheffeTest.md); it now stops, as these
  are no complete pairwise comparisons.
- [`signifDiff()`](../reference/signifDiff.md) failed for
  [`postHocTest()`](../reference/postHoc.md) and
  [`scheffeTest()`](../reference/scheffeTest.md) with two levels and
  `conf.level = NA`.

## lumen 0.1.7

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
