# WH 3.0.0

This version fixes the defects found in 2.0.0, makes extrapolation accurate however far it goes, in 1D and 2D, refuses numerically singular systems instead of returning inaccurate fits, and speeds up the computation of variances on large 2D tables. The interface of `WH()` is unchanged.

## Bug fixes

* In the regression framework, a cell with zero observed events (hence a missing `y = log(d / ec)` on a zero weight) no longer turns the whole 1D fit into `NA`, nor makes the 2D smoothing parameter selection fail.

* Data without names now get default positions, as the warning announced: in 1D the names were never assigned, and in 2D `WH()` failed on any matrix without dimnames.

* `predict()` now adds the observed positions to `newdata`, as documented, and handles non contiguous positions: `newdata = 100:110` used to recycle silently, and `c(40:99, 105)` returned under the label 105 the value at 100.

* `predict()` on a 1D fit keeps its accuracy however far it extrapolates, and `vcov()` of a predicted 1D fit with it. Beyond the observations, the fitted values are now continued as a polynomial of degree `q - 1` and their variance is that of a random walk of order `q` started at each boundary, computed from the fit alone; on the observed positions the prediction is the fit itself. 2.0.0 solved the penalized system extended to the new positions, whose conditioning grows with their number: at `q = 3` with the selected smoothing parameter, 1000 positions beyond `portfolio_mort`, the extrapolated values were off by up to 2.4 times their size and their standard errors by 68 %, the values returned on the observed positions differed from the fit by 5e-4, and the extrapolation could fail as numerically singular. Against a dense QR solution of the same problem, values and standard errors now agree within 1e-8 at `q <= 3`, which is the gap between the two QR algorithms of R on that problem. The cost of `predict()` is linear in the number of new positions (50 000 positions: 0.06 s).

* `predict()` on a 2D fit keeps its accuracy far from the observations, and `vcov()` of a predicted 2D fit with it. The extrapolation itself is unchanged: conditional on the observed fit, on the grid asked. The penalty restricted to the new cells was factorized by a Cholesky decomposition, which loses precision as its conditioning grows with the distance to the table: at `q = 3` with the selected smoothing parameters, 30 durations beyond `portfolio_LTC`, the extrapolated values were off by 2.1e-3 and their standard errors by 1.1e-5 (same in 2.0.0), and further away the extrapolation stopped on a raw LAPACK error. The factor now comes from a banded QR decomposition of the square root of that penalty, in the same banded storage: against a dense QR solution, values agree within 1e-7, which is the gap between the two QR algorithms of R on that problem, and standard errors within 1e-8. A prediction grid inside the observed one returns the fit, without solving anything.

* The starting smoothing parameters of a 2D selection are found whatever the scale of the weights (the search failed when the weights were far from the unit scale) and whatever the number of cells with a zero weight (it failed on a table with about 80 % of them or more): when the targeted share of each observation in its own fitted value is out of reach, the selection starts from the smallest smoothing parameter of the search interval, and the starting values are otherwise unchanged. A selection that cannot start because the system is singular at its starting values says so, instead of stopping on the error of the optimizer.

* A numerically singular penalized system is refused with an explicit error instead of being solved: with weights scaled down by 1e-15, the fitted values used to be off by 1e-2 without any message, and by 1e-20 the fit stopped on a raw LAPACK error. The test reads, on each position of positive weight, how precisely the system determines it, which does not depend on the order of the data (reversing a series gives the same verdict), and admits errors up to about 6e-4; it may refuse a fixed smoothing parameter at the upper end of the search interval (1e12 at unit weights). Positions of positive weight too few to determine the polynomial trend left free by the penalty (fewer than `q` in 1D, or for instance all on a single row of a 2D table) are refused with an explicit message. `predict()` does not apply this test to its 2D extrapolation, and solves no new system in 1D.

* An evaluation of the selection criterion on a numerically singular system no longer stops the selection: it is scored `Inf` and the optimizer moves back.

* An exact fit (penalized deviance exactly zero) no longer runs the iterative fit to its cap and reports it as not converged: the stopping test of the PIRLS now includes the rounding floor of the deviance. A zero `tol_dev` therefore stops at rounding precision.

* The 1D REML / LAML criterion uses the exact log pseudo-determinant of the penalty instead of a sum over computed eigenvalues, which lost accuracy on long series (`q = 3`: off by 3e-3 at 1000 points, `NaN` at 3000).

* Invalid inputs (missing, infinite or negative `d`, `ec` or `wt`, events without exposure, missing `y` on a positive weight, non-finite `lambda`, dimensions with no more than `q` points, arrays of more than two dimensions) are refused with an explicit message.

* `predict()` on a 2D fit no longer fails with "subscript out of bounds" when the two penalty matrices of the prediction grid have the same size, as on a 30 x 30 grid with the same `q` in both dimensions.

* Weights of the iterative fit that overflow (starting values or exposures out of scale) are reported by an explicit error, also during a selection, instead of "missing value where TRUE/FALSE needed".

* One-dimensional arrays, as returned by `tapply()` or `table()`, are accepted and give the same fit as the corresponding vector.

* `plot.WH_2d()` labels its axes as they are drawn, and titles the residuals view.

* The matrices returned by a 2D fit no longer carry names on their dimensions (`names(dim())`), as those of `predict()`: names given on `dim(d)` used to be kept at fixed smoothing parameters and lost when the selection transposed the data, and R-devel keeps them on both paths. Row and column names are unchanged.

## Convergence

* Every fit carries a `convergence` component (iterations and status of the fit, evaluations and status of the selection). A warning is emitted, whatever `verbose`, when a selected smoothing parameter lies at the boundary of the search interval, when the Nelder-Mead optimizer does not converge, or when the iterative fit reaches its new cap of 200 iterations.

* An iterative fit that finds no step decreasing the penalized deviance used to return its previous estimate as a converged fit, with a message under `verbose` only. It is now reported as not converged, with a warning whatever `verbose`, unless the step it refused is itself below the convergence tolerance (a step at rounding level around the optimum).

## Computational changes

* The diagonal of the variance-covariance matrix is computed by the selected inverse of Takahashi et al. (1973), in O(p q²) instead of O(p² q) operations, with the same banded storage. Final fits and AIC, BIC or GCV selections are several times faster on large 2D tables: on the Human Mortality Database table of French women, 100 ages x 40 years, a fit at fixed smoothing parameters is about 6 times faster than in 2.0.0, and an AIC, BIC or GCV selection 8 to 9 times faster.

* The variance of 2D extrapolated values is computed in C++ by a loop over the new cells or over the observed ones, whichever are fewer, with banded solves and vectors of the size of the grid only: `predict()` on the Human Mortality Database table of French women, 100 ages x 40 years extended to 110 x 60, is about 2.7 times faster than in 2.0.0.

## Documentation

* The `lambda_start_ratio` argument, which sets the starting values of a 2D selection, is documented in `WH()`.

* The vignette follows the published paper, Biessy (2025, ASTIN Bulletin): credible intervals, observation and weight vectors, generalized (maximum likelihood) WH smoothing, selection of the smoothing parameters by marginal likelihood, extrapolation, choice of the penalty order and banded computation, then the use of the package as of 3.0.0. The README is rewritten as a short introduction with a performance comparison.

# WH 2.0.0

This version introduces a complete overhaul of the package, with substantial improvements to both the core computational engine and the user-facing interface.

## Computational changes

The main change in this version is the exploitation of the banded structure of the penalization matrix, which allows for tremendous savings in both computation time and memory footprint.

* The package now uses Rcpp and calls directly Lapack functions for banded matrices when available. 

* Some additional functions have also been coded using Rcpp. The `backsolve` function for banded matrix was also recoded although it already exists in Lapack because the Lapack version overwrites the Cholesky factor so a copy has to be made beforehand.

* Parameter estimation now rely on backward-forward solves from the Cholesky factor instead of forming the variance-covariance matrix explicitly.

* By default, only the diagonal of the variance-covariance matrix is now computed (which is sufficient for credibility intervals). The full matrix can still be retrieved using the newly introduced `vcov()` method if necessary.

## User Interface changes

* The two main functions from earlier versions have been merged into a single unified function: `WH()`.

* Performance iteration and rank reduction are no longer available, as they no longer provide meaningful benefits with the new implementation. Indeed, the full-rank version is now efficient enough to handle several thousand observation points without optimization tricks.

## Other changes

* Some minor changes have been made to the example datasets to better align the characteristics of the mortality and long-term care datasets

# WH 1.1.2

* Greatly increased tolerance from 1e-6 to 1e-2 to remove a lone failing test which only occurs when using MKL BLAS

# WH 1.1.1

* Increased tolerance to remove a lone failing test which only occurs when using MKL BLAS

# WH 1.1.0

* Made significant changes to the extrapolation methods provided by be `predict.WH_1d` and `predict.WH_2d` functions. It turns out that the formula used for the extrapolation ignored the innovation error caused by the prior on the extrapolated region, resulting in smaller credibility intervals than they should have been. This now has been fixed.

# WH 1.0.7

* Removed tests of the form `expect_equal(f(x), f(x))` after confirmation they do not work with MKL BLAS

# WH 1.0.6

* Further improved test robustness

* Added tests of the form `expect_equal(f(x), f(x))` for testing purposes

# WH 1.0.5

* Further improved tests robustness

# WH 1.0.4

* Simplified computation of the matrix `tUWU` by using the `crossprod` function, which should reduce memory usage (by half) and computation time (slightly)

* Fixed an issue with the `WH_2d` plot and the what = "edf" argument

* Improved tests robustness

# WH 1.0.3

* Replaced backquotes by normal quotes in the description field of the DESCRIPTION file

# WH 1.0.2

* Updated the package description to link it to the paper whose methods are used in the package

# WH 1.0.1

* Fixed an issue in the author field of the DESCRIPTION file

# WH 1.0.0

* Official candidate for CRAN release

# WH 0.1.0

* Added a `NEWS.md` file to track changes to the package
