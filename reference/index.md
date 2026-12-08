# Package index

## Package Overview & Interfaces

Package overview and common formula-interface conventions.

- [`lumen-package`](lumen-package.md) : lumen: Tests and Distributions
  for DescToolsX
- [`Formulas`](Formulas.md) : Formula Interface - Common Arguments

## Confidence Intervals for Location

Confidence intervals and sample-size calculations for means, medians,
and quantiles.

- [`bootCI()`](bootCI.md) : Simple Bootstrap Confidence Intervals
- [`meanCI()`](meanCI.md) : Confidence Intervals for the Mean
- [`meanCIn()`](meanCIn.md) : Sample Size for a Given Width of a
  Confidence Interval for a Mean
- [`meanDiffCI()`](meanDiffCI.md) : Confidence Interval For Difference
  of Means
- [`meanRatioCI()`](meanRatioCI.md) : Confidence Interval for the Ratio
  of Two Means
- [`medianDiffCI()`](medianDiffCI.md) : Confidence Interval for the
  Difference of Two Medians
- [`medianCI()`](medianCI.md) : Confidence Interval for the Median
- [`quantileCI()`](quantileCI.md) : Confidence Interval for Any Quantile
- [`sumCI()`](sumCI.md) : Add Up Partial Confidence Intervals to a Total
  CI

## Confidence Intervals for Proportions, Rates & Dispersion

Confidence intervals for categorical outcomes, rates, correlations, and
scale parameters.

- [`binomCI()`](binomCI.md) [`binomCIn()`](binomCI.md) : Confidence
  Intervals for Binomial Proportions
- [`binomDiffCI()`](binomDiffCI.md) : Confidence Intervals for the
  Difference of Two Binomial Proportions
- [`binomPairedDiffCI()`](binomPairedDiffCI.md) : Confidence Intervals
  for the Difference of Two Paired Binomial Proportions
- [`binomRatioCI()`](binomRatioCI.md) : Confidence Intervals for the
  Ratio of Two Binomial Proportions
- [`hyperCI()`](hyperCI.md) : Confidence Intervals for the Number of
  Successes in a Finite Population
- [`multinomCI()`](multinomCI.md) : Confidence Intervals for Multinomial
  Proportions
- [`prevCI()`](prevCI.md) : Confidence Intervals for the True Prevalence
- [`poissonCI()`](poissonCI.md) : Confidence Intervals for a Poisson
  Rate
- [`poissonDiffCI()`](poissonDiffCI.md) : Confidence Intervals for the
  Difference Between Two Poisson Rates
- [`poissonRatioCI()`](poissonRatioCI.md) : Confidence Intervals for the
  Ratio of Two Poisson Rates
- [`stdRateCI()`](stdRateCI.md) : Confidence Intervals for Directly
  Standardized Rates
- [`corCI()`](corCI.md) : Confidence Interval for a Pearson Correlation
- [`madCI()`](mad-confints.md) [`madDiffCI()`](mad-confints.md)
  [`madRatioCI()`](mad-confints.md) : Confidence Intervals for Median
  Absolute Deviations
- [`varCI()`](varCI.md) : Confidence Interval for a Variance

## Location & Correlation Tests

Parametric, nonparametric, robust, multivariate, and correlation tests.

- [`brunnerMunzelTest()`](brunnerMunzelTest.md) : Brunner-Munzel Test
  for Comparing Stochastic Dominance Between Two Independent Samples
- [`hotellingT2Test()`](hotellingT2Test.md) : Hotelling's T2 Test for
  Comparing Multivariate Mean Vectors
- [`skillingsMackTest()`](skillingsMackTest.md) : Skillings-Mack Test
  for Block Designs with Missing Values
- [`moodMedianTest()`](moodMedianTest.md) : Mood's Median Test for
  Comparing Medians Across Independent Groups
- [`signTest()`](signTest.md) : Sign Test for Testing a Median or Paired
  Median Difference
- [`tTestSummary()`](tTestSummary.md) : Student's T-Test Based on Sample
  Statistics for Performing T-Tests From Summary Statistics
- [`vanDerWaerdenTest()`](vanDerWaerdenTest.md) : Van Der Waerden Test
  for Comparing Group Locations Using Normal Scores
- [`yuenTTest()`](yuenTTest.md) : Yuen T-Test for Robust Comparison of
  Trimmed Means
- [`zTest()`](zTest.md) : Z-Test for Testing Means With Known Population
  Standard Deviations
- [`corTest()`](corTest.md) : Fast Correlation Test for Testing Pairwise
  Correlations in a Matrix

## Categorical Data Tests

Tests for proportions, contingency tables, marginal homogeneity, and
ordinal trends.

- [`barnardTest()`](barnardTest.md) : Barnard's Unconditional Test for
  Comparing Two Independent Proportions in a 2 x 2 Table
- [`bhapkarTest()`](bhapkarTest.md) : Bhapkar Marginal Homogeneity Test
  for Comparing Paired Marginal Distributions Across Multiple Categories
- [`breslowDayTest()`](breslowDayTest.md) : Breslow-Day Test for
  Comparing Odds Ratios Across Strata
- [`cochranArmitageTest()`](cochranArmitageTest.md) : Cochran-Armitage
  Test for Detecting Trends in Proportions Across Ordered Groups
- [`cochranQTest()`](cochranQTest.md) : Cochran's Q Test for Comparing
  Matched Binary Responses Across Multiple Conditions
- [`gTest()`](gTest.md) : G-Test for Likelihood-Ratio Testing of Count
  Data
- [`lehmacherTest()`](lehmacherTest.md)
  [`print(`*`<MHTest>`*`)`](lehmacherTest.md) : Lehmacher's Test for
  Locating Asymmetry in Paired Multicategory Data
- [`mantelTrendTest()`](mantelTrendTest.md) : Mantel Linear-by-Linear
  Association Test for Detecting Linear Association Between Ordinal
  Variables
- [`stuartMaxwellTest()`](stuartMaxwellTest.md) : Stuart-Maxwell Test
  for Testing Marginal Homogeneity in Paired Multicategory Data
- [`woolfTest()`](woolfTest.md) : Woolf Test for Comparing Odds Ratios
  Across Stratified 2×2 Tables

## Variance & Dispersion Tests

Parametric, robust, and rank-based comparisons of variability.

- [`leveneTest()`](leveneTest.md) : Levene's Test for Comparing
  Variances Across Groups
- [`mosesTest()`](mosesTest.md)
  [`print(`*`<mosesTestResult>`*`)`](mosesTest.md) : Moses Test of
  Extreme Reactions for Comparing Extreme-Value Behaviour Between Two
  Groups
- [`siegelTukeyTest()`](siegelTukeyTest.md) : Siegel-Tukey Test for
  Comparing Dispersion Between Two Independent Groups
- [`varTest()`](varTest.md) : Variance Test for Testing One Variance or
  Comparing Two Variances

## Normality & Goodness-of-Fit Tests

Tests for normality and distributional goodness of fit.

- [`andersonDarlingTest()`](andersonDarlingTest.md) : Anderson-Darling
  Test for Assessing Distributional Fit, Especially in the Tails
- [`cramerVonMisesTest()`](cramerVonMisesTest.md) : Cramer-Von Mises
  Test for Assessing Deviations From Normality
- [`jarqueBeraTest()`](jarqueBeraTest.md) : (Robust) Jarque-Bera Test
  for Assessing Normality From Skewness and Kurtosis
- [`lillieforsTest()`](lillieforsTest.md) : Lilliefors
  (Kolmogorov-Smirnov) Test for Assessing Normality With Estimated
  Parameters
- [`pearsonChisqTest()`](pearsonChisqTest.md) : Pearson Chi-Square Test
  for Assessing Normality From Grouped Frequencies
- [`shapiroFranciaTest()`](shapiroFranciaTest.md) : Shapiro-Francia Test
  for Assessing Normality From Normal Scores

## Trend, Randomness & Time Series Tests

Tests for stationarity, trends, serial dependence, and randomness.

- [`adfTest()`](adfTest.md) : Augmented Dickey-Fuller Unit Root Test for
  Detecting Unit Roots in Time Series
- [`bartelsRankTest()`](bartelsRankTest.md) : Bartels Rank Test of
  Randomness for Detecting Non-Random Order in Continuous Sequences
- [`kpssTest()`](kpssTest.md) : Kwiatkowski-Phillips-Schmidt-Shin Test
  for Assessing Level or Trend Stationarity
- [`runsTest()`](runsTest.md) : Runs Test for Detecting Non-Random Order
  in Sequences
- [`vonNeumannTest()`](vonNeumannTest.md) : Von Neumann's Successive
  Difference Test for Detecting Serial Dependence in Continuous
  Sequences
- [`coxStuartTest()`](coxStuartTest.md) : Cox-Stuart Trend Test for
  Detecting Monotonic Trends in Ordered Data
- [`jonckheereTerpstraTest()`](jonckheereTerpstraTest.md) :
  Jonckheere-Terpstra Test for Detecting Ordered Differences Across
  Independent Groups
- [`pageTest()`](pageTest.md) : (Exact) Page Test for Detecting Ordered
  Treatment Effects in Blocked Designs

## Regression Diagnostics

Tests for heteroscedasticity, autocorrelation, calibration, and model
fit.

- [`breuschPaganTest()`](breuschPaganTest.md) : Breusch-Pagan Test for
  Detecting Heteroscedasticity in Regression Models
- [`breuschGodfreyTest()`](breuschGodfreyTest.md) : Breusch-Godfrey Test
  for Detecting Higher-Order Serial Correlation in Regression Residuals
- [`durbinWatsonTest()`](durbinWatsonTest.md) : Durbin-Watson Test for
  Detecting First-Order Autocorrelation in Regression Residuals
- [`hosmerLemeshowTest()`](hosmerLemeshowTest.md)
  [`print(`*`<HosmerLemeshowTest>`*`)`](hosmerLemeshowTest.md) :
  Hosmer-Lemeshow Goodness of Fit Test for Assessing Logistic Regression
  Calibration
- [`leCessieTest()`](leCessieTest.md)
  [`print(`*`<LeCessieTest>`*`)`](leCessieTest.md) : Le Cessie-Van
  Houwelingen-Copas-Hosmer Global Goodness of Fit Test for Assessing
  Global Logistic Regression Fit

## Multiple Comparisons & Post-Hoc Tests

Parametric and nonparametric multiple-comparison procedures and result
helpers.

- [`conoverTest()`](conoverTest.md) : Conover's Test for Pairwise Rank
  Comparisons After a Kruskal–Wallis Test
- [`dscfTest()`](dscfTest.md) : Dwass-Steel-Critchlow-Fligner Test for
  Nonparametric All-Pairs Group Comparisons
- [`dunnettTest()`](dunnettTest.md) : Dunnett's Test for Comparing
  Several Treatments With a Common Control
- [`dunnTest()`](dunnTest.md) : Dunn's Test for Pairwise Rank
  Comparisons After a Kruskal–Wallis Test
- [`gamesHowellTest()`](gamesHowellTest.md) : Games-Howell Post-Hoc Test
  for Pairwise Mean Comparisons Under Unequal Variances
- [`nemenyiTest()`](nemenyiTest.md) : Nemenyi Test for Nonparametric
  All-Pairs Rank Comparisons
- [`postHocTest()`](postHoc.md)
  [`print(`*`<PostHocTest>`*`)`](postHoc.md) : Post Hoc Tests for
  Multiple Comparisons Following Anova
- [`scheffeTest()`](scheffeTest.md) : Scheffé Test for Testing Arbitrary
  Contrasts Following Anova
- [`steelTest()`](steelTest.md) : Steel Test for Nonparametric
  Comparisons With a Common Control
- [`wallerDuncanTest()`](wallerDuncanTest.md)
  [`print(`*`<WallerDuncanTest>`*`)`](wallerDuncanTest.md) :
  Waller-Duncan k-Ratio t Test Following Anova
- [`plot(`*`<PostHocTest>`*`)`](plot.PostHocTest.md) : Plot Routine for
  Posthoc Tests Results
- [`print(`*`<rankTest>`*`)`](print.rankTest.md) : Print Method for
  rankTest Objects
- [`signifDiff()`](signifDiff.md)
  [`print(`*`<signifDiff>`*`)`](signifDiff.md) : Significantly Different
  Levels per Group
- [`compactLetters()`](compactLetters.md)
  [`print(`*`<compactLetters>`*`)`](compactLetters.md) : Compact Letter
  Display of Pairwise Comparisons

## Probability Distributions

Distribution functions, moments, order statistics, and random
compositions.

- [`distributions-overview`](distributions-overview.md) : Distribution
  Functions in lumen
- [`mnorm()`](cont-moments.md) [`mexp()`](cont-moments.md)
  [`mgamma()`](cont-moments.md) [`mlnorm()`](cont-moments.md)
  [`mbeta()`](cont-moments.md) [`mchisq()`](cont-moments.md)
  [`mt()`](cont-moments.md) [`mf()`](cont-moments.md)
  [`mtri()`](cont-moments.md) [`mgb2()`](cont-moments.md)
  [`mgengamma()`](cont-moments.md) : Mean and Variance of Continuous
  Distributions
- [`mbinom()`](disc-moments.md) [`mbetabinom()`](disc-moments.md)
  [`mpois()`](disc-moments.md) [`mgeom()`](disc-moments.md)
  [`mnbinom()`](disc-moments.md) [`mhyper()`](disc-moments.md)
  [`mbenford()`](disc-moments.md) : Mean and Variance of Discrete
  Distributions
- [`mgumbel()`](extreme-value-moments.md)
  [`mrevgumbel()`](extreme-value-moments.md)
  [`mfrechet()`](extreme-value-moments.md)
  [`mrevweibull()`](extreme-value-moments.md)
  [`mgev()`](extreme-value-moments.md)
  [`mgpd()`](extreme-value-moments.md)
  [`mgompertz()`](extreme-value-moments.md) : Mean and Variance of
  Extreme Value Distributions
- [`dbenford()`](dpqr-benford.md) [`pbenford()`](dpqr-benford.md)
  [`qbenford()`](dpqr-benford.md) [`rbenford()`](dpqr-benford.md) :
  Benford's Distribution
- [`dbetabinom()`](dpqr-betabinom.md)
  [`pbetabinom()`](dpqr-betabinom.md)
  [`qbetabinom()`](dpqr-betabinom.md)
  [`rbetabinom()`](dpqr-betabinom.md) : Beta-Binomial Distribution
- [`ddirichlet()`](dpqr-dirichlet.md)
  [`pdirichlet()`](dpqr-dirichlet.md)
  [`rdirichlet()`](dpqr-dirichlet.md)
  [`qdirichlet()`](dpqr-dirichlet.md) : Dirichlet Distribution
- [`dgb2()`](dpqr-gb2.md) [`pgb2()`](dpqr-gb2.md)
  [`qgb2()`](dpqr-gb2.md) [`rgb2()`](dpqr-gb2.md) : Generalized Beta
  Distribution of the Second Kind
- [`dgengamma()`](dpqr-gengamma.md) [`pgengamma()`](dpqr-gengamma.md)
  [`qgengamma()`](dpqr-gengamma.md) [`rgengamma()`](dpqr-gengamma.md) :
  Generalized Gamma Distribution
- [`dgompertz()`](dpqr-gompertz.md) [`pgompertz()`](dpqr-gompertz.md)
  [`qgompertz()`](dpqr-gompertz.md) [`rgompertz()`](dpqr-gompertz.md) :
  Gompertz Distribution
- [`dtri()`](dpqr-tri.md) [`ptri()`](dpqr-tri.md)
  [`qtri()`](dpqr-tri.md) [`rtri()`](dpqr-tri.md) : Triangular
  Distribution
- [`dtrunc()`](dpqr-trunc.md) [`ptrunc()`](dpqr-trunc.md)
  [`qtrunc()`](dpqr-trunc.md) [`rtrunc()`](dpqr-trunc.md) : Truncated
  Distributions
- [`dzinfl()`](dpqr-zinfl.md) [`pzinfl()`](dpqr-zinfl.md)
  [`qzinfl()`](dpqr-zinfl.md) [`rzinfl()`](dpqr-zinfl.md) :
  Zero-Inflated Distributions
- [`dextreme()`](dpqr-extreme.md) [`pextreme()`](dpqr-extreme.md)
  [`qextreme()`](dpqr-extreme.md) [`rextreme()`](dpqr-extreme.md) :
  Distributions of Maxima and Minima
- [`dfrechet()`](dpqr-frechet.md) [`pfrechet()`](dpqr-frechet.md)
  [`qfrechet()`](dpqr-frechet.md) [`rfrechet()`](dpqr-frechet.md) :
  Fréchet Distribution
- [`dgev()`](dpqr-gev.md) [`pgev()`](dpqr-gev.md)
  [`qgev()`](dpqr-gev.md) [`rgev()`](dpqr-gev.md) : Generalized Extreme
  Value Distribution
- [`dgpd()`](dpqr-gpd.md) [`pgpd()`](dpqr-gpd.md)
  [`qgpd()`](dpqr-gpd.md) [`rgpd()`](dpqr-gpd.md) : Generalized Pareto
  Distribution
- [`dgumbel()`](dpqr-gumbel.md) [`pgumbel()`](dpqr-gumbel.md)
  [`qgumbel()`](dpqr-gumbel.md) [`rgumbel()`](dpqr-gumbel.md) : Gumbel
  Distribution
- [`dgumbelx()`](dpqr-gumbelx.md) [`pgumbelx()`](dpqr-gumbelx.md)
  [`qgumbelx()`](dpqr-gumbelx.md) [`rgumbelx()`](dpqr-gumbelx.md) :
  Maxima of Two Gumbel Distributions
- [`drevgumbel()`](dpqr-RevGumbel.md)
  [`prevgumbel()`](dpqr-RevGumbel.md)
  [`qrevgumbel()`](dpqr-RevGumbel.md)
  [`rrevgumbel()`](dpqr-RevGumbel.md)
  [`qrevgumbelExp()`](dpqr-RevGumbel.md) : Reverse Gumbel Distribution
- [`drevweibull()`](dpqr-revweibull.md)
  [`prevweibull()`](dpqr-revweibull.md)
  [`qrevweibull()`](dpqr-revweibull.md)
  [`rrevweibull()`](dpqr-revweibull.md)
  [`dnweibull()`](dpqr-revweibull.md)
  [`pnweibull()`](dpqr-revweibull.md)
  [`qnweibull()`](dpqr-revweibull.md)
  [`rnweibull()`](dpqr-revweibull.md) : Reverse Weibull Distribution
- [`dorder()`](dpqr-order.md) [`porder()`](dpqr-order.md)
  [`rorder()`](dpqr-order.md) : Distributions of Order Statistics
- [`pAD()`](pAD.md) [`qAD()`](pAD.md) : Null Distribution of
  Anderson-Darling Test Statistic
- [`rsum1()`](rsum1.md) : Random proportions summing to 1

## Statistical Utilities & Power

Transformations, scoring, repeated-measures corrections, and power
calculations.

- [`fisherZ()`](fisherZ.md) [`fisherZInv()`](fisherZ.md) : Fisher's
  z-Transformation
- [`scores()`](scores.md) : Compute Scores for Ordinal Contingency
  Tables
- [`powerChisqTest()`](powerChisqTest.md) : Power Calculations for Power
  and Sample-Size Calculations for Chi-Square Tests
- [`sphericityEps()`](sphericityEps.md) : Greenhouse-Geisser And
  Huynh-Feldt Epsilons
