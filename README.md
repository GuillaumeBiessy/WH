
<!-- README.md is generated from README.Rmd. Please edit that file -->

# Revisiting Whittaker-Henderson Smoothing

<!-- badges: start -->

[![R-CMD-check](https://github.com/GuillaumeBiessy/WH/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/GuillaumeBiessy/WH/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

## Installation

``` r
# From CRAN
install.packages("WH")

# Latest version from GitHub
# install.packages("remotes")
remotes::install_github("GuillaumeBiessy/WH")
```

## What is Whittaker-Henderson smoothing?

### Origin

Whittaker-Henderson (WH) smoothing is a graduation method designed to
mitigate the effects of sampling fluctuations in a vector of evenly
spaced discrete observations. Although this method was originally
proposed by Bohlmann (1899), it is named after Whittaker (1923), who
applied it to graduate mortality tables, and Henderson (1924), who
popularized it among actuaries in the United States. The method was
later extended to two dimensions by Knorr (1984). WH smoothing may be
used to build experience tables for a broad spectrum of life insurance
risks, such as mortality, disability, long-term care, lapse, mortgage
default and unemployment.

### The one-dimensional case

Let $\mathbf{y}$ be a vector of observations and $\mathbf{w}$ a vector
of non-negative weights, both of size $n$. The estimator associated with
Whittaker-Henderson smoothing is given by:

$$
\hat{\mathbf{y}} = \underset{\boldsymbol{\theta}}{\text{argmin}}\left\lbrace F(\mathbf{y},\mathbf{w},\boldsymbol{\theta}) + R_{\lambda,q}(\boldsymbol{\theta})\right\rbrace
$$

where:

- $F(\mathbf{y},\mathbf{w},\boldsymbol{\theta}) = \underset{i = 1}{\overset{n}{\sum}} w_i(y_i - \theta_i)^2$
  represents a fidelity criterion with respect to the observations,

- $R_{\lambda,q}(\boldsymbol{\theta}) = \lambda \underset{i = 1}{\overset{n - q}{\sum}} (\Delta^q\boldsymbol{\theta})_i^2$
  represents a smoothness criterion.

In the latter expression, $\lambda \ge 0$ is a smoothing parameter and
$\Delta^q$ denotes the forward difference operator of order $q$, such
that for any $i\in\{1,\dots,n - q\}$:

$$
(\Delta^q\boldsymbol{\theta})_i = \underset{k = 0}{\overset{q}{\sum}} \begin{pmatrix}q \\ k\end{pmatrix}(- 1)^{q - k} \theta_{i + k}.
$$

Define $W = \text{Diag}(\mathbf{w})$, the diagonal matrix of weights,
and $D_{n,q}$ as the order $q$ difference matrix of dimensions
$(n-q) \times n$, such that
$(D_{n,q}\boldsymbol{\theta})_i = (\Delta^q\boldsymbol{\theta})_i$ for
all $i \in [1, n-q]$. The first- and second-order difference matrices
are given by:

$$
D_{n,1} = \begin{bmatrix}
-1 & 1 & 0 & \ldots & 0 \\
0 & -1 & 1 & \ldots & 0 \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
0 & \ldots & 0 & -1 & 1 \\
\end{bmatrix}
\quad\text{and}\quad
D_{n,2} = \begin{bmatrix}
1 & -2 & 1 & 0 & \ldots & 0 \\
0 & 1 & -2 & 1 & \ldots & 0 \\
\vdots & \vdots & \vdots & \vdots & \ddots & \vdots \\
0 & \ldots & 0 & 1 & -2 & 1 \\
\end{bmatrix}
$$

while higher-order difference matrices follow the recursive formula
$D_{n,q} = D_{n - 1,q - 1}D_{n,1}$. The fidelity and smoothness criteria
can be rewritten with matrix notations as:

$$
F(\mathbf{y},\mathbf{w},\boldsymbol{\theta}) = (\mathbf{y} - \boldsymbol{\theta})^TW(\mathbf{y} - \boldsymbol{\theta}) \quad \text{and} \quad R_{\lambda,q}(\boldsymbol{\theta}) = \lambda\boldsymbol{\theta}^TD_{n,q}^TD_{n,q}\boldsymbol{\theta}
$$

and the WH smoothing estimator thus becomes:

$$
\hat{\mathbf{y}} = \underset{\boldsymbol{\theta}}{\text{argmin}} \left\lbrace(\mathbf{y} - \boldsymbol{\theta})^TW(\mathbf{y} - \boldsymbol{\theta}) + \boldsymbol{\theta}^TP_{\lambda}\boldsymbol{\theta}\right\rbrace
$$

where $P_{\lambda} = \lambda D_{n,q}^TD_{n,q}$.

### The two-dimensional case

In the two-dimensional case, consider a matrix $Y$ of observations and a
matrix $\Omega$ of non-negative weights, both of dimensions
$n_x \times n_z$. The WH smoothing estimator solves:

$$
\widehat{Y} = \underset{\Theta}{\text{argmin}}\left\lbrace F(Y,\Omega, \Theta) + R_{\lambda,q}(\Theta)\right\rbrace
$$

where:

- $F(Y,\Omega, \Theta) = \sum_{i = 1}^{n_x}\sum_{j = 1}^{n_z} \Omega_{i,j}(Y_{i,j} - \Theta_{i,j})^2$
  represents a fidelity criterion with respect to the observations,

- $R_{\lambda,q}(\Theta)$ represents a smoothness criterion, with
  $\lambda = (\lambda_x,\lambda_z)$:

$$
R_{\lambda,q}(\Theta) = \lambda_x \sum_{j = 1}^{n_z}\sum_{i = 1}^{n_x - q_x} (\Delta^{q_x}\Theta_{\bullet,j})_i^2 + \lambda_z \sum_{i = 1}^{n_x}\sum_{j = 1}^{n_z - q_z} (\Delta^{q_z}\Theta_{i,\bullet})_j^2.
$$

This latter criterion adds column-wise and row-wise regularization
criteria to $\Theta$, with respective orders $q_x$ and $q_z$, weighted
by non-negative smoothing parameters $\lambda_x$ and $\lambda_z$. In
matrix notation, let $\mathbf{y} = \textbf{vec}(Y)$,
$\mathbf{w} = \textbf{vec}(\Omega)$, and
$\boldsymbol{\theta} = \textbf{vec}(\Theta)$ be the vectors obtained by
stacking the columns of the matrices $Y$, $\Omega$, and $\Theta$,
respectively. Additionally, denote $W = \text{Diag}(\mathbf{w})$ and
$n = n_x \times n_z$. The fidelity and smoothness criteria become:

$$
\begin{aligned}
F(\mathbf{y},\mathbf{w}, \boldsymbol{\theta}) &= (\mathbf{y} - \boldsymbol{\theta})^TW(\mathbf{y} - \boldsymbol{\theta}) \\
R_{\lambda,q}(\boldsymbol{\theta}) &= \boldsymbol{\theta}^{T}(\lambda_x I_{n_z} \otimes D_{n_x,q_x}^{T}D_{n_x,q_x} + \lambda_z D_{n_z,q_z}^{T}D_{n_z,q_z} \otimes I_{n_x}) \boldsymbol{\theta}
\end{aligned}
$$

and the associated estimator takes the same form as in the
one-dimensional case except

$$P_{\lambda} = \lambda_x I_{n_z} \otimes D_{n_x,q_x}^{T}D_{n_x,q_x} + \lambda_z D_{n_z,q_z}^{T}D_{n_z,q_z} \otimes I_{n_x}.$$

### An explicit solution

If $W + P_{\lambda}$ is invertible, the WH smoothing equation admits the
closed-form solution:

$$\hat{\mathbf{y}} = (W + P_{\lambda})^{-1}W\mathbf{y}.$$

Indeed, as a minimum, $\hat{\mathbf{y}}$ satisfies:

$$0 = \left.\frac{\partial}{\partial \boldsymbol{\theta}}\right|_{\hat{\mathbf{y}}}\left\lbrace(\mathbf{y} - \boldsymbol{\theta})^{T}W(\mathbf{y} - \boldsymbol{\theta}) + \boldsymbol{\theta}^{T}P_{\lambda}\boldsymbol{\theta}\right\rbrace = - 2 W(\mathbf{y} - \hat{\mathbf{y}}) +2P_{\lambda} \hat{\mathbf{y}}.$$

It follows that $(W + P_{\lambda})\hat{\mathbf{y}} = W\mathbf{y}$,
proving the above result. If $\lambda \neq 0$, the penalty leaves
unpenalized the polynomials of degree $q - 1$ in the one-dimensional
case, and the products of a polynomial of degree $q_x - 1$ in the first
dimension by a polynomial of degree $q_z - 1$ in the second one in the
two-dimensional case. $W + P_{\lambda}$ is invertible as long as the
positions with a positive weight determine these polynomials: at least
$q$ of them in the one-dimensional case, and at least $q_x \times q_z$
of them, not lying on fewer than $q_x$ rows or $q_z$ columns, in the
two-dimensional case. Real datasets meet these conditions. The package
checks them nonetheless and refuses, with an explicit error, a system
too close to singularity for its solution to be accurate.

## A statistical framework for WH smoothing

The package implements the statistical framework described in Biessy
(2025), which provides credible intervals for the smoothed values, a
natural choice of observations and weights for experience tables, an
extension of WH smoothing to the exact likelihood of the data, and a
principled selection of the smoothing parameters.

### Credible intervals

The smoothing bias introduced by the penalty prevents the construction
of confidence intervals centered on $\mathbb{E}(\mathbf{y})$. WH
smoothing is better interpreted in a Bayesian framework. Suppose that
$\mathbf{y} \mid \boldsymbol{\theta} \sim \mathcal{N}(\boldsymbol{\theta}, W^{-1})$
and that $\boldsymbol{\theta}$ follows the improper prior
$\mathcal{N}(0, P_{\lambda}^{-})$, which expresses a belief about the
smoothness of $\boldsymbol{\theta}$. The mode of the posterior
distribution of $\boldsymbol{\theta}$ is then $\hat{\mathbf{y}}$, and
this posterior distribution is exactly
$\mathcal{N}(\hat{\mathbf{y}}, (W + P_{\lambda})^{-1})$. Credible
intervals at level $1 - \alpha$ follow:

$$\boldsymbol{\theta} \mid \mathbf{y} \in \left[\hat{\mathbf{y}} \pm \Phi^{-1}(1 - \alpha / 2)\sqrt{\textbf{diag}\left\lbrace(W + P_{\lambda})^{-1}\right\rbrace}\right]$$

where $\Phi$ is the cumulative distribution function of the standard
normal distribution. This requires the weights to be the inverses of the
variances of the observations, not chosen empirically. The diagonal of
the hat matrix $H = (W + P_{\lambda})^{-1}W$ gives the effective degrees
of freedom associated with each observation, and its trace those of the
model, which range from $q$ (or $q_x \times q_z$) when
$\lambda \to \infty$ to the number of positions with a positive weight
when $\lambda \to 0$.

### The regression framework

Experience tables are built from a longitudinal follow-up of
individuals, subject to left truncation and right censoring. If the
hazard rate $\mu$ is assumed constant on each year of age (or on each
cell of the table in the two-dimensional case), the log-likelihood of
the model with one parameter $\boldsymbol{\theta} = \ln\boldsymbol{\mu}$
per position takes the form:

$$\ell(\boldsymbol{\theta}) = \boldsymbol{\theta}^{T}\mathbf{d} - \exp(\boldsymbol{\theta})^{T}\mathbf{e}_c$$

where $\mathbf{d}$ is the vector of observed events and $\mathbf{e}_c$
the vector of central exposures, i.e. the total time individuals were
observed at each position. Its maximum is reached at the crude rates
$\ln(\mathbf{d} / \mathbf{e}_c)$, which are asymptotically normal with
mean $\ln\boldsymbol{\mu}$ and variance $\text{Diag}(\mathbf{d})^{-1}$.
This justifies applying WH smoothing to the observations
$\mathbf{y} = \ln(\mathbf{d} / \mathbf{e}_c)$ with weights
$\mathbf{w} = \mathbf{d}$, which yields credible intervals for
$\ln\boldsymbol{\mu}$.

### The maximum likelihood framework

With limited data, the normal approximation of the crude rates
introduces a bias. The package therefore works by default with the exact
likelihood above, and maximizes the penalized log-likelihood:

$$\ell_P(\boldsymbol{\theta}) = \ell(\boldsymbol{\theta}) - \frac{1}{2}\boldsymbol{\theta}^{T}P_{\lambda}\boldsymbol{\theta}.$$

No closed-form solution exists. The maximum $\hat{\boldsymbol{\theta}}$
is found by Newton’s algorithm, whose iterations take the form of a WH
smoothing:

$$\boldsymbol{\theta}_{k + 1} = (W_k + P_{\lambda})^{-1}W_k\mathbf{z}_k \quad \text{where} \quad W_k = \text{Diag}(\exp(\boldsymbol{\theta}_k) \odot \mathbf{e}_c) \quad \text{and} \quad \mathbf{z}_k = \boldsymbol{\theta}_k + W_k^{-1}\left[\mathbf{d} - \exp(\boldsymbol{\theta}_k) \odot \mathbf{e}_c\right].$$

Started from the crude rates, the first iteration is exactly the
regression framework above, and the following ones refine the
observations and weights. This algorithm is known as Penalized
Iteratively Reweighted Least Squares (PIRLS), and the method as
generalized WH smoothing. The posterior distribution of
$\boldsymbol{\theta}$ is approximately
$\mathcal{N}(\hat{\boldsymbol{\theta}}, (W_{\hat{\boldsymbol{\theta}}} + P_{\lambda})^{-1})$,
which yields asymptotic credible intervals of the same form as above.

### Selection of the smoothing parameters

The smoothing parameters are selected by maximizing the marginal
likelihood of the data, an approach known as REML in the normal case. In
the regression framework, the marginal log-likelihood is, up to a
constant:

$$\ell^m(\lambda) = - \frac{1}{2}\left[(\mathbf{y} - \hat{\boldsymbol{\theta}}_{\lambda})^{T}W(\mathbf{y} - \hat{\boldsymbol{\theta}}_{\lambda}) + \hat{\boldsymbol{\theta}}_{\lambda}^{T}P_{\lambda}\hat{\boldsymbol{\theta}}_{\lambda} + \ln|W + P_{\lambda}| - \ln|P_{\lambda}|_{+}\right]$$

where $\lvert P_{\lambda}\rvert_{+}$ denotes the product of the non-zero
eigenvalues of $P_{\lambda}$ and $\hat{\boldsymbol{\theta}}_{\lambda}$
the WH smoothing estimator for the smoothing parameter $\lambda$. In the
maximum likelihood framework, the marginal likelihood has no closed
form, and is replaced by its Laplace approximation (LAML):

$$\ell^m_{\text{LAML}}(\lambda) = \ell(\hat{\boldsymbol{\theta}}_{\lambda}) - \frac{1}{2}\left[\hat{\boldsymbol{\theta}}_{\lambda}^{T}P_{\lambda}\hat{\boldsymbol{\theta}}_{\lambda} + \ln|W_{\lambda} + P_{\lambda}| - \ln|P_{\lambda}|_{+}\right] + \text{constant}$$

with
$W_{\lambda} = \text{Diag}(\exp(\hat{\boldsymbol{\theta}}_{\lambda}) \odot \mathbf{e}_c)$.
Each evaluation of this criterion requires a full PIRLS fit at fixed
$\lambda$ (inner iterations), while an optimizer searches the logarithm
of the smoothing parameters (outer iterations): Brent’s method over the
interval $[10^{-6}, 10^{12}]$ in the one-dimensional case, and the
Nelder-Mead algorithm in the two-dimensional case, started from
smoothing parameters that give each observation a set share of its own
fitted value (argument `lambda_start_ratio`).

The AIC, BIC and GCV criteria are also available. They aim at minimizing
the prediction error rather than at maximizing a likelihood, and tend to
select overly complex models in finite samples. The marginal likelihood
is the default and recommended criterion.

### Extrapolation

The Bayesian framework also provides extrapolations, with their credible
intervals. In the one-dimensional case, the prior on
$\boldsymbol{\theta}$ beyond the observations is a random walk of order
$q$: the fitted values are continued by a polynomial of degree $q - 1$,
and their variance grows with the distance to the observations, as that
of a random walk started at the nearest boundary. In the two-dimensional
case, the extrapolated values are the most likely values of the new
cells given the fitted values on the observed ones, which are left
unchanged (see Carballo et al. 2021 to understand why this constraint is
required).

## How to use the package?

The `WH` package features a unique main function `WH`. Two arguments are
mandatory for this function:

- The vector (or matrix in the two-dimensional case) `d` corresponding
  to the number of observed events of interest by age (or by age and
  duration in the two-dimensional case). Its names (or row and column
  names) give the positions of the observations, which are used for
  extrapolation and in the outputs. Data without names get default
  positions $1, 2, \dots$, with a warning.

- The vector (or matrix in the two-dimensional case) `ec` corresponding
  to the portfolio central exposure by age (or by age and duration in
  the two-dimensional case) whose dimensions should match those of `d`.
  The contribution of each individual to the portfolio central exposure
  corresponds to the time the individual was actually observed with
  corresponding age (and duration in the two-dimensional case). It
  always ranges from 0 to 1 and is affected by individuals leaving the
  portfolio, no matter the cause, as well as censoring and truncating
  phenomena.

Additional arguments may be supplied, whose description is given in the
documentation of the functions: `lambda` to fix the smoothing parameters
instead of selecting them, `criterion` to choose the selection criterion
among `"REML"` (default), `"AIC"`, `"BIC"` and `"GCV"`, `q` for the
order of the penalization (default `2`), and `reg = TRUE` to use the
regression framework instead of the maximum likelihood one. Observations
`y` and weights `wt` may also be supplied directly instead of `d` and
`ec`, to apply WH smoothing outside of the survival analysis framework.

The package also embeds two fictive aggregated datasets to illustrate
how to use it:

- `portfolio_mort` contains the aggregated number of deaths and
  associated central exposure by age for an annuity portfolio.

- `portfolio_LTC` contains the aggregated number of deaths and
  associated central exposure by age and duration (in years) since the
  onset of LTC for the annuitant database of a long-term care portfolio.

``` r
# One-dimensional case
WH_1d_fit <- WH(portfolio_mort$d, portfolio_mort$ec)
Outer procedure completed in 14 iterations, smoothing parameters: 9327, final LAML: 32.1
```

``` r
# Two-dimensional case
WH_2d_fit <- WH(portfolio_LTC$d, portfolio_LTC$ec)
Outer procedure completed in 63 iterations, smoothing parameters: 1211.41,    1.09, final LAML: 276
```

Function `WH` outputs objects of class `"WH_1d"` and `"WH_2d"` to which
additional functions (including generic S3 methods) may be applied:

- The `print` function provides a glimpse of the fitted results

``` r
WH_1d_fit
An object fitted using the WH function
Initial data contains 45 data points:
  Observation positions:  50  to  94 
Smoothing parameter selected: 9327 
Associated degrees of freedom: 6.8 
WH_2d_fit
An object fitted using the WH function
Initial data contains 450 data points:
  First dimension:  70  to  99 
  Second dimension:  0  to  14 
Smoothing parameters selected: 1211.4    1.1 
Associated degrees of freedom: 47 
```

- The `plot` function generates rough plots of the model fit, the
  associated standard deviation, the model residuals or the associated
  degrees of freedom. See the `plot.WH_1d` and `plot.WH_2d` functions
  help for more details.

``` r
plot(WH_1d_fit)
```

<img src="man/figures/README-plot-1.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r
plot(WH_1d_fit, "res")
```

<img src="man/figures/README-plot-2.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r
plot(WH_1d_fit, "edf")
```

<img src="man/figures/README-plot-3.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r

plot(WH_2d_fit)
```

<img src="man/figures/README-plot-4.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r
plot(WH_2d_fit, "std_y_hat")
```

<img src="man/figures/README-plot-5.png" alt="" width="100%" style="display: block; margin: auto;" />

- The `predict` function generates an extrapolation of the model. It
  requires a `newdata` argument giving the positions of the new
  observations: a vector in the one-dimensional case, a named list of
  two vectors in the two-dimensional case. The positions should lie on
  the regular grid of the observations, but need not be contiguous, and
  the observed positions are added to them automatically.

``` r
WH_1d_fit |> predict(newdata = 40:99) |> plot()
```

<img src="man/figures/README-predict-1.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r
WH_2d_fit |> predict(newdata = list(age = 60:109, duration = 0:19)) |> plot()
```

<img src="man/figures/README-predict-2.png" alt="" width="100%" style="display: block; margin: auto;" />

- The `vcov` function may be used to retrieve the variance-covariance
  matrix of the fitted values, and of the extrapolated values as well,
  if necessary.

- Finally the `output_to_df` function converts an `"WH_1d"` or `"WH_2d"`
  object into a `data.frame`. Information about the fit is discarded in
  the process. This function may be useful to produce better
  visualizations from the data, for example using the ggplot2 package.

``` r
WH_1d_df <- WH_1d_fit |> output_to_df()
WH_2d_df <- WH_2d_fit |> output_to_df()
```

Every fit carries a `convergence` component, which describes the
iterations of the fit and of the selection of the smoothing parameters.
A warning is emitted when the selection or the fit did not converge, or
when a selected smoothing parameter lies within a factor 10 of $10^{-6}$
or $10^{12}$.

## Performance

Computation times of a fit with each published version of the package,
and with the dense R code distributed on
[ressources-actuarielles.net](https://www.ressources-actuarielles.net)
(functions `W_H` of `WH_1.r` and `WH_2.r`), on the two datasets of the
package and on the table of French women from the [Human Mortality
Database](https://www.mortality.org). Times were measured on 2026-11-30
under R 4.6.2 for Windows, with the reference BLAS and LAPACK shipped
with R, as the median of 3 rounds, each trial in a fresh R process.

**`portfolio_mort` (1D, 45 ages)**

|  | ressources-actuarielles code | WH 1.1.2 | WH 2.0.0 | WH 3.0.0 |
|:---|---:|---:|---:|---:|
| Regression, fixed smoothing parameters | 0.6 ms | 1.1 ms¹ | 0.5 ms | 0.6 ms |
| Regression, REML selection | 7.4 ms² | 3.1 ms¹ | 1.1 ms | 1.4 ms |
| Maximum likelihood, fixed smoothing parameters | — | 1.4 ms¹ | 1.0 ms | 1.0 ms |
| Maximum likelihood, REML selection | — | 16 ms¹ | 4.6 ms | 9.3 ms |

**`portfolio_LTC` (2D, 30 ages x 15 durations, 450 cells)**

|  | ressources-actuarielles code | WH 1.1.2 | WH 2.0.0 | WH 3.0.0 |
|:---|---:|---:|---:|---:|
| Regression, fixed smoothing parameters | 220 ms | 100 ms¹ | 8.3 ms | 5.3 ms |
| Regression, REML selection | 37.2 s² | 300 ms¹ | 34 ms | 59 ms |
| Maximum likelihood, fixed smoothing parameters | — | 500 ms¹ | 15 ms | 11 ms |
| Maximum likelihood, REML selection | — | 1.35 s¹ | 94 ms | 120 ms |

**HMD France, women (2D, 100 ages x 40 years, 4,000 cells)**

|  | ressources-actuarielles code | WH 1.1.2 | WH 2.0.0 | WH 3.0.0 |
|:---|---:|---:|---:|---:|
| Regression, fixed smoothing parameters | 2.9 min¹ | — | 1.79 s | 290 ms |
| Regression, REML selection | 8.1 h² | 1.9 min¹ | 3.19 s | 1.36 s |
| Maximum likelihood, fixed smoothing parameters | — | — | 3.27 s | 550 ms |
| Maximum likelihood, REML selection | — | 5.1 min¹ | 6.54 s | 2.75 s |

¹ Single round. ² Estimate: the ressources-actuarielles code does not
select its smoothing parameter, and the time shown is that of a BIC
search over a grid from $10^{-4}$ to $10^{8}$ by factors of 10, that is
13 fits in 1D and 169 in 2D, each costing the measured time of one fit.
— : not available, as the ressources-actuarielles code has no maximum
likelihood framework, or not measured with the reference BLAS (WH 1.1.2
at fixed smoothing parameters on the HMD table). In 2D, the selection of
WH 1.1.2 reduces the problem to 200 parameters by default, an
approximation.

On the HMD table, a fit at fixed smoothing parameters with the
ressources-actuarielles code also takes about 1 GB of memory, against 20
MB with WH 3.0.0.

## Further WH smoothing theory

The methods implemented in the package, and others not included in it,
are detailed in Biessy (2025).

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-biessy2025revisiting" class="csl-entry">

Biessy, Guillaume. 2025. “Whittaker-Henderson Smoothing Revisited: A
Modern Statistical Framework for Practical Use.” *ASTIN Bulletin: The
Journal of the IAA*. <https://arxiv.org/abs/2306.06932>.

</div>

<div id="ref-bohlmann1899ausgleichungsproblem" class="csl-entry">

Bohlmann, Georg. 1899. “Ein Ausgleichungsproblem.” *Nachrichten von Der
Gesellschaft Der Wissenschaften Zu Göttingen, Mathematisch-Physikalische
Klasse* 1899: 260–71.

</div>

<div id="ref-carballo2021prediction" class="csl-entry">

Carballo, Alba, Maria Durban, and Dae-Jin Lee. 2021. “Out-of-Sample
Prediction in Multidimensional p-Spline Models.” *Mathematics* 9 (15):
1761.

</div>

<div id="ref-henderson1924new" class="csl-entry">

Henderson, Robert. 1924. “A New Method of Graduation.” *Transactions of
the Actuarial Society of America* 25: 29–40.

</div>

<div id="ref-knorr1984multidimensional" class="csl-entry">

Knorr, Frank E. 1984. “Multidimensional Whittaker-Henderson Graduation.”
*Transactions of Society of Actuaries* 36: 213–55.

</div>

<div id="ref-whittaker1923new" class="csl-entry">

Whittaker, Edmund Taylor. 1923. “On a New Method of Graduation.”
*Proceedings of the Edinburgh Mathematical Society* 41: 63–75.

</div>

</div>
