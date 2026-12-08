# Distribution Functions in lumen

lumen provides density (`d`), CDF (`p`), quantile (`q`), and
random-generation (`r`) functions for several distributions not covered
by base R, plus moment (`m`) functions – mean and variance – for those
and for several distributions base R already provides d-p-q-r for. A `-`
marks a combination with no function.

## Extreme value distributions

|  |  |  |
|----|----|----|
| **Distribution** | **d-p-q-r** | **Moments** |
| Generic extreme | [dpqr-extreme](dpqr-extreme.md) | `-` |
| Gen. Extreme Value | [dpqr-gev](dpqr-gev.md) | [`mgev()`](extreme-value-moments.md) |
| Gumbel | [dpqr-gumbel](dpqr-gumbel.md) | [`mgumbel()`](extreme-value-moments.md) |
| Gumbel, maximum of two ` ` | [dpqr-gumbelx](dpqr-gumbelx.md) | `-` |
| Fréchet | [dpqr-frechet](dpqr-frechet.md) | [`mfrechet()`](extreme-value-moments.md) |
| Reverse Weibull | [dpqr-revweibull](dpqr-revweibull.md) | [`mrevweibull()`](extreme-value-moments.md) |
| Reverse Gumbel | [dpqr-revgumbel](dpqr-RevGumbel.md) ` ` | [`mrevgumbel()`](extreme-value-moments.md) |
| Order statistics | [dpqr-order](dpqr-order.md) | `-` |

Order statistics have no quantile function (`qorder()` does not exist).
[`qrevgumbelExp()`](dpqr-RevGumbel.md) is a specialized quantile for the
exponential parametrization of the reverse Gumbel distribution, not a
general-purpose `q` slot – use [`qrevgumbel()`](dpqr-RevGumbel.md) for
that.

## Other distributions

|  |  |  |
|----|----|----|
| **Distribution** | **d-p-q-r** | **Moments** |
| Benford | [dpqr-benford](dpqr-benford.md) | [`mbenford()`](disc-moments.md) |
| Beta-binomial | [dpqr-betabinom](dpqr-betabinom.md) | [`mbetabinom()`](disc-moments.md) |
| Dirichlet | [dpqr-dirichlet](dpqr-dirichlet.md) | `-` |
| Gen. Beta II (GB2) | [dpqr-gb2](dpqr-gb2.md) | [`mgb2()`](cont-moments.md) |
| Gen. Gamma | [dpqr-gengamma](dpqr-gengamma.md) ` ` | [`mgengamma()`](cont-moments.md) |
| Gompertz | [dpqr-gompertz](dpqr-gompertz.md) ` ` | [`mgompertz()`](extreme-value-moments.md) |
| Gen. Pareto ` ` | [dpqr-gpd](dpqr-gpd.md) | [`mgpd()`](extreme-value-moments.md) |
| Triangular | [dpqr-tri](dpqr-tri.md) | [`mtri()`](cont-moments.md) |

The GB2 distribution includes the Burr XII, Dagum and Lomax
distributions, the generalized gamma the Weibull, gamma and log-normal
distributions.

## Modified distributions

These take any other distribution, from lumen, base R or elsewhere.

|                   |                                 |             |
|-------------------|---------------------------------|-------------|
| **Modification**  | **d-p-q-r**                     | **Moments** |
| Truncated         | [dpqr-trunc](dpqr-trunc.md)     | `-`         |
| Zero-inflated ` ` | [dpqr-zinfl](dpqr-zinfl.md) ` ` | `-`         |
| Maximum, minimum  | [dpqr-extreme](dpqr-extreme.md) | `-`         |

## Moments for base R distributions

For these, `d`-`p`-`q`-`r` already exist in stats – lumen only adds the
moments function.

|  |  |  |
|----|----|----|
| **Distribution** | **d-p-q-r** | **Moments** |
| Beta | [Beta](https://rdrr.io/r/stats/Beta.html) | [`mbeta()`](cont-moments.md) |
| Binomial | [Binomial](https://rdrr.io/r/stats/Binomial.html) | [`mbinom()`](disc-moments.md) |
| Chi-squared | [Chisquare](https://rdrr.io/r/stats/Chisquare.html) | [`mchisq()`](cont-moments.md) |
| Exponential | [Exponential](https://rdrr.io/r/stats/Exponential.html) | [`mexp()`](cont-moments.md) |
| F | [FDist](https://rdrr.io/r/stats/Fdist.html) | [`mf()`](cont-moments.md) |
| Gamma | [GammaDist](https://rdrr.io/r/stats/GammaDist.html) | [`mgamma()`](cont-moments.md) |
| Geometric | [Geometric](https://rdrr.io/r/stats/Geometric.html) | [`mgeom()`](disc-moments.md) |
| Hypergeometric | [Hypergeometric](https://rdrr.io/r/stats/Hypergeometric.html) ` ` | [`mhyper()`](disc-moments.md) |
| Log-normal | [Lognormal](https://rdrr.io/r/stats/Lognormal.html) | [`mlnorm()`](cont-moments.md) |
| Negative binomial ` ` | [NegBinomial](https://rdrr.io/r/stats/NegBinomial.html) | [`mnbinom()`](disc-moments.md) |
| Normal | [Normal](https://rdrr.io/r/stats/Normal.html) | [`mnorm()`](cont-moments.md) |
| Poisson | [Poisson](https://rdrr.io/r/stats/Poisson.html) | [`mpois()`](disc-moments.md) |
| Student's t | [TDist](https://rdrr.io/r/stats/TDist.html) | [`mt()`](cont-moments.md) |

## Standalone

[`rsum1()`](rsum1.md) generates a Dirichlet-distributed sample (which
sums to 1 by construction), related to but not part of the
[`ddirichlet()`](dpqr-dirichlet.md)/[`pdirichlet()`](dpqr-dirichlet.md)/[`qdirichlet()`](dpqr-dirichlet.md)/[`rdirichlet()`](dpqr-dirichlet.md)
suite above.

[`pAD()`](pAD.md)/[`qAD()`](pAD.md) are the CDF and quantile function of
the Anderson-Darling test statistic's null distribution – supporting
functions for [`andersonDarlingTest()`](andersonDarlingTest.md), not a
distribution family of their own (no `d`/`r` counterparts).

## See also

[Distributions](https://rdrr.io/r/stats/Distributions.html)
