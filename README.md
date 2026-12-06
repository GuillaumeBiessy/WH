
<!-- README.md is generated from README.Rmd. Please edit that file -->

# WH: Revisiting Whittaker-Henderson Smoothing

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/WH)](https://CRAN.R-project.org/package=WH)
[![R-CMD-check](https://github.com/GuillaumeBiessy/WH/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/GuillaumeBiessy/WH/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`WH` builds experience tables for life insurance risks (mortality,
disability, long-term care, lapse…) by Whittaker-Henderson smoothing of
observed events and exposures, by age or by age and a second variable
such as duration or calendar year. It implements the statistical
framework of Biessy (2025):

- smoothing of the exact Poisson likelihood of the data, or of its
  normal approximation;
- automatic selection of the smoothing parameters by marginal likelihood
  (REML);
- credible intervals for the smoothed values;
- extrapolation beyond the observed ages and durations, with its
  uncertainty;
- banded linear algebra, fast and light in memory even on tables of
  several thousand cells.

## Installation

``` r
# From CRAN
install.packages("WH")

# Latest version from GitHub
# install.packages("remotes")
remotes::install_github("GuillaumeBiessy/WH")
```

## Getting started

The main function `WH()` takes the number of observed events `d` and the
central exposure `ec`, as vectors (one dimension) or matrices (two
dimensions) whose names give the positions of the observations,
typically ages and durations. Two fictive datasets come with the
package: `portfolio_mort` (deaths of an annuity portfolio by age) and
`portfolio_LTC` (deaths of long-term care claimants by age and duration
since the onset of the claim).

``` r
fit_1d <- WH(portfolio_mort$d, portfolio_mort$ec)
Outer procedure completed in 14 iterations, smoothing parameters: 9327, final LAML: 32.1
fit_1d
An object fitted using the WH function
Initial data contains 45 data points:
  Observation positions:  50  to  94 
Smoothing parameter selected: 9327 
Associated degrees of freedom: 6.8 
```

The smoothing parameter was selected by REML. The fitted log-hazard
rates come with their credible intervals:

``` r
plot(fit_1d)
```

<img src="man/figures/README-plot-1d-1.png" alt="" width="100%" style="display: block; margin: auto;" />

`predict()` extrapolates the fit to new positions, here from ages 50–94
to 40–99:

``` r
fit_1d |> predict(newdata = 40:99) |> plot()
```

<img src="man/figures/README-predict-1d-1.png" alt="" width="100%" style="display: block; margin: auto;" />

The same function smooths two-dimensional tables, with one smoothing
parameter per dimension:

``` r
fit_2d <- WH(portfolio_LTC$d, portfolio_LTC$ec)
Outer procedure completed in 63 iterations, smoothing parameters: 1211.41,    1.09, final LAML: 276
plot(fit_2d)
```

<img src="man/figures/README-fit-2d-1.png" alt="" width="100%" style="display: block; margin: auto;" />

## Main options and outputs

- `lambda` fixes the smoothing parameters instead of selecting them;
  `criterion` chooses the selection criterion among `"REML"` (default),
  `"AIC"`, `"BIC"` and `"GCV"`.
- `q` sets the order of the differences penalized (default `2`):
  polynomials of degree `q - 1` are left unpenalized.
- `reg = TRUE` smooths the crude log-rates `log(d / ec)` with weights
  `d` (normal approximation) instead of the exact likelihood;
  observations `y` and weights `wt` may be supplied directly to smooth
  any other quantity.
- A fit holds the fitted values `y_hat`, their standard deviations
  `std_y_hat`, the residuals, the effective degrees of freedom `edf`, a
  `diagnosis` of the fit and a `convergence` report. `plot()` displays
  them, `vcov()` returns the variance-covariance matrix and
  `output_to_df()` converts the results into a data frame, for instance
  for ggplot2.

The vignette, `vignette("WH")`, presents the statistical framework and
the package in detail.

## Performance

Computation times of a fit with each published version of the package,
and with the dense R code distributed on
[ressources-actuarielles.net](https://www.ressources-actuarielles.net)
(functions `W_H` of `WH_1.r` and `WH_2.r`), on the two datasets of the
package and on the table of French women from the [Human Mortality
Database](https://www.mortality.org). Times were measured between
2026-11-30 and 2026-12-06 under R 4.6.2 for Windows, with the reference
BLAS and LAPACK shipped with R, as the median of 3 rounds, each trial in
a fresh R process. Times under one second were measured with the bench
package, which repeats each computation from 30 to more than 10,000
times depending on its duration. WH selects its smoothing parameters by
REML.

**`portfolio_mort` (1D, 45 ages)**

|  | ressources-actuarielles code | WH 1.1.2 | WH 2.0.0 | WH 3.0.0 |
|:---|---:|---:|---:|---:|
| Regression, fixed smoothing parameters | 0.2 ms | 0.9 ms | 0.4 ms | 0.4 ms |
| Regression, selection of the smoothing parameters | 3.2 ms² | 2.5 ms | 1.0 ms | 1.2 ms |
| Maximum likelihood, fixed smoothing parameters | — | 1.3 ms | 0.7 ms | 0.7 ms |
| Maximum likelihood, selection of the smoothing parameters | — | 15 ms | 3.4 ms | 4.1 ms |

**`portfolio_LTC` (2D, 30 ages x 15 durations, 450 cells)**

|  | ressources-actuarielles code | WH 1.1.2 | WH 2.0.0 | WH 3.0.0 |
|:---|---:|---:|---:|---:|
| Regression, fixed smoothing parameters | 151 ms | 100 ms | 6.2 ms | 3.3 ms |
| Regression, selection of the smoothing parameters | 25.5 s² | 287 ms | 24 ms | 24 ms |
| Maximum likelihood, fixed smoothing parameters | — | 491 ms | 8.7 ms | 8.3 ms |
| Maximum likelihood, selection of the smoothing parameters | — | 1.35 s¹ | 66 ms | 69 ms |

**HMD France, women (2D, 100 ages x 40 years, 4,000 cells)**

|  | ressources-actuarielles code | WH 1.1.2 | WH 2.0.0 | WH 3.0.0 |
|:---|---:|---:|---:|---:|
| Regression, fixed smoothing parameters | 2.9 min¹ | 1.7 min¹ | 1.79 s | 274 ms |
| Regression, selection of the smoothing parameters | 8.1 h² | 1.9 min¹ | 3.19 s | 1.36 s |
| Maximum likelihood, fixed smoothing parameters | — | 4.4 min¹ | 3.27 s | 411 ms |
| Maximum likelihood, selection of the smoothing parameters | — | 5.1 min¹ | 6.54 s | 2.75 s |

¹ Single round. ² Estimate: the ressources-actuarielles code does not
select its smoothing parameter; the time shown is that of a selection by
BIC over a grid from $10^{-4}$ to $10^{8}$ by factors of 10, that is 13
fits in 1D and 169 in 2D, each costing the measured time of one fit. — :
not available, as the ressources-actuarielles code has no maximum
likelihood framework. In 2D, the selection of WH 1.1.2 reduces the
problem to 200 parameters by default, an approximation.

On the HMD table, a fit at fixed smoothing parameters with the
ressources-actuarielles code also takes about 1 GB of memory, against 20
MB with WH 3.0.0.

## Reference

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-biessy2025revisiting" class="csl-entry">

Biessy, Guillaume. 2025. “Whittaker-Henderson Smoothing Revisited: A
Modern Statistical Framework for Practical Use.” *ASTIN Bulletin: The
Journal of the IAA*. <https://arxiv.org/abs/2306.06932>.

</div>

</div>
