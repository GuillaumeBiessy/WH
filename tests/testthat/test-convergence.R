# Convergence status published in the fit, and warnings emitted whatever verbose.

test_that("an ordinary selection converges, away from the boundary, without warning", {

  expect_no_warning(fit <- WH(portfolio_mort$d, portfolio_mort$ec, verbose = 0))
  expect_true(fit$convergence$converged)
  expect_false(fit$convergence$outer$boundary)
  expect_equal(fit$convergence$outer$evaluations, length(fit$lambda_track))
  expect_gt(fit$convergence$inner$iterations, 0)

  fit2 <- WH(portfolio_LTC$d, portfolio_LTC$ec, verbose = 0)
  expect_true(fit2$convergence$converged)
  expect_identical(fit2$convergence$outer$code, 0L)

  fixed <- WH(portfolio_mort$d, portfolio_mort$ec, lambda = 1e2, verbose = 0)
  expect_true(fixed$convergence$converged)
  expect_null(fixed$convergence$outer)
})

test_that("a smoothing parameter selected at the boundary is reported, even at verbose = 0", {

  # log-hazard exactly linear: lies in the null space of the penalty, the optimum is lambda = Inf
  x <- 50:94; ec <- rep(1e4, length(x)); d <- ec * exp(-9 + 0.08 * x); names(d) <- x
  expect_warning(fit <- WH(d, ec, verbose = 0), "upper boundary")
  expect_true(fit$convergence$outer$boundary)
  expect_equal(c(fit$y_hat), -9 + 0.08 * x, tolerance = 1e-4, ignore_attr = TRUE)

  # noise of variance 1e6 declared with variance 1 in the regression framework: REML wants to interpolate,
  # which takes lambda ~ 3e-9 at unit weights, below the search interval
  set.seed(1); y <- 1e3 * rnorm(length(x)); names(y) <- x
  expect_warning(fit <- WH(y = y, wt = rep(1, length(x)), verbose = 0), "lower boundary")
  expect_true(fit$convergence$outer$boundary)
})

test_that("a Nelder-Mead failure is reported and the fit published as not converged", {

  # a negative relative tolerance makes optim() stop on a degenerate simplex (code 10)
  expect_warning(fit <- WH(portfolio_LTC$d, portfolio_LTC$ec, tol_crit = - 1, verbose = 0), "did not converge")
  expect_false(fit$convergence$converged)
  expect_false(fit$convergence$outer$code == 0)
})

test_that("the PIRLS stops at its iteration cap when its tolerance cannot be met", {

  # a negative relative tolerance is never met (2.0.0 looped forever, already at tol_dev = 0); without step
  # halving every step is accepted and the fit keeps iterating around its optimum
  expect_warning(fit <- WH(portfolio_mort$d, portfolio_mort$ec, lambda = 1e2, tol_dev = - 1, step_halving = FALSE,
                           verbose = 0), "PIRLS stopped after 200 iterations")
  expect_false(fit$convergence$converged)
  expect_equal(fit$convergence$inner$iterations, 200)
})

test_that("a PIRLS that finds no improving step says so, whatever verbose", {

  d <- portfolio_mort$d; ec <- portfolio_mort$ec; off <- log(ec)
  fit <- WH(d, ec, lambda = 1e2, verbose = 0)
  old <- fit$diagnosis$dev + fit$diagnosis$pen

  # a step that raises the penalized deviance at every fraction tried: the previous estimate is returned
  bad <- get_valid_beta(c(fit$y_hat), c(fit$y_hat) + 1, d, off, 2, 1e2, counter = 2, verbose = 0, tol_dev = 1e-8,
                        old_dev_pen = old, step_halving = TRUE)
  expect_true(bad$reverted)
  expect_equal(bad$y_hat, c(fit$y_hat))
  expect_gt(bad$rise, 1e-3 * old)
  expect_message(get_valid_beta(c(fit$y_hat), c(fit$y_hat) + 1, d, off, 2, 1e2, counter = 2, verbose = 1,
                                tol_dev = 1e-8, old_dev_pen = old, step_halving = TRUE), "Reverting")
  # an improving step is taken as it is
  good <- get_valid_beta(c(fit$y_hat) + 0.1, c(fit$y_hat), d, off, 2, 1e2, counter = 2, verbose = 0, tol_dev = 1e-8,
                         old_dev_pen = Inf, step_halving = TRUE)
  expect_false(good$reverted)
  expect_equal(good$rise, 0)

  # through WH(): from the third solve on, close to the optimum, the solution is returned with a rough
  # perturbation that the penalty rejects at every fraction of the step (before: message under verbose
  # only, converged = TRUE)
  solve_orig <- fit_pen_reg; n_solve <- 0
  local_mocked_bindings(fit_pen_reg = function(wt, tXWz, lambda_P) {
    out <- solve_orig(wt, tXWz, lambda_P)
    n_solve <<- n_solve + 1
    if (n_solve > 2) out$y_hat <- out$y_hat + rep_len(c(- 5, 5), length(out$y_hat))
    out
  })
  expect_warning(stalled <- WH(d, ec, lambda = 1e2, verbose = 0), "found no step decreasing the penalized deviance")
  expect_false(stalled$convergence$converged)
  expect_false(stalled$convergence$inner$converged)
  expect_equal(stalled$convergence$inner$iterations, 3)
})

test_that("a step refused at rounding level around the optimum is a converged fit, a tolerance never met is not", {

  # asked for a zero tolerance, the fit ends on steps whose rise is of the order of the rounding of the
  # deviance: converged, without warning
  expect_no_warning(fit0 <- WH(portfolio_LTC$d, portfolio_LTC$ec, lambda = c(1e1, 1e2), tol_dev = 0, verbose = 0))
  expect_true(fit0$convergence$converged)
  # with a negative tolerance the same refused step cannot count as convergence: the fit stops there
  # instead of repeating it until the iteration cap
  expect_warning(fit <- WH(portfolio_mort$d, portfolio_mort$ec, lambda = 1e2, tol_dev = - 1, verbose = 0),
                 "found no step decreasing the penalized deviance")
  expect_false(fit$convergence$converged)
  expect_lt(fit$convergence$inner$iterations, 200)
})

test_that("weights of the iterative fit that overflow raise the classed error", {

  d <- portfolio_mort$d; ec <- portfolio_mort$ec
  # starting values whose expected counts overflow: the first system is not finite
  expect_error(WH(d, ec, lambda = 1e2, eta_start = rep(800, length(d)), verbose = 0), "not finite",
               class = "wh_singular_system")
  # starting values whose expected counts underflow: no weight is left, the system is the penalty alone
  D <- portfolio_LTC$d
  expect_error(WH(D, portfolio_LTC$ec, lambda = c(1e2, 1e2), eta_start = D * 0 - 1000, verbose = 0),
               "numerically singular", class = "wh_singular_system")
  P <- create_P_compact_cpp(10L, 2L)
  for (bad in c(Inf, NaN)) {
    wt <- rep(1, 10); wt[5] <- bad
    expect_error(fit_pen_reg(wt, rep(1, 10), P), "not finite", class = "wh_singular_system")
  }
  # a candidate step whose penalized deviance is not a number is refused like one that raises it
  fit <- WH(d, ec, lambda = 1e2, verbose = 0)
  step <- get_valid_beta(c(fit$y_hat), rep(Inf, length(d)), d, log(ec), 2, 1e2, counter = 2, verbose = 0,
                         tol_dev = 1e-8, old_dev_pen = fit$diagnosis$dev + fit$diagnosis$pen, step_halving = TRUE)
  expect_true(step$reverted)
  expect_equal(step$y_hat, c(fit$y_hat))
})
