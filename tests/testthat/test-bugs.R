# One block per bug of WH 2.0.0, each red on 2.0.0 and green once fixed.

test_that("regression framework: a zero-death cell does not turn the whole fit into NA", {

  d <- portfolio_mort$d; ec <- portfolio_mort$ec; d[5] <- 0
  fit <- WH(d, ec, reg = TRUE, verbose = 0)
  expect_false(anyNA(fit$y_hat))

  # the value of y on a zero weight is irrelevant: same fit as with any finite value there
  y <- log(d / ec); y[d == 0] <- - 20
  expect_equal(fit$y_hat, WH(y = y, wt = d, verbose = 0)$y_hat, tolerance = 1e-10)

  d2 <- portfolio_LTC$d; ec2 <- portfolio_LTC$ec
  fit2 <- WH(d2, ec2, reg = TRUE, lambda = c(1e1, 1e2), verbose = 0)
  expect_false(anyNA(fit2$y_hat))
})

test_that("data without names get default positions, in 1D and in 2D", {

  d <- unname(portfolio_mort$d); ec <- unname(portfolio_mort$ec)
  expect_warning(capture.output(fit <- WH(d, ec)), "No names found for d")
  expect_equal(names(fit$y_hat), as.character(seq_along(d)))
  expect_output(print(fit), paste0("1  to  ", length(d)))
  expect_no_warning(pred <- predict(fit, newdata = seq_len(length(d) + 5)))
  expect_length(pred$y_pred, length(d) + 5)

  expect_warning(capture.output(fit_reg <- WH(y = log(d / ec), wt = d)), "No names found for y")
  expect_equal(names(fit_reg$y_hat), as.character(seq_along(d)))

  d2 <- unname(portfolio_LTC$d); ec2 <- unname(portfolio_LTC$ec)
  fit2 <- suppressWarnings(WH(d2, ec2, lambda = c(1e1, 1e2), verbose = 0))
  expect_equal(dimnames(fit2$y_hat), list(as.character(seq_len(nrow(d2))), as.character(seq_len(ncol(d2)))))
  expect_equal(unname(fit2$y_hat), unname(WH(portfolio_LTC$d, portfolio_LTC$ec, lambda = c(1e1, 1e2), verbose = 0)$y_hat))

  # 2D extrapolation from the default positions 1 to n, as for the 1D case above
  expect_no_warning(pred2 <- predict(fit2, newdata = list(seq_len(nrow(d2) + 3), seq_len(ncol(d2) + 2))))
  expect_equal(dimnames(pred2$y_pred), list(as.character(seq_len(nrow(d2) + 3)), as.character(seq_len(ncol(d2) + 2))))
  expect_equal(pred2$y_pred[seq_len(nrow(d2)), seq_len(ncol(d2))], fit2$y_hat)
  named <- predict(WH(portfolio_LTC$d, portfolio_LTC$ec, lambda = c(1e1, 1e2), verbose = 0),
                   newdata = list(age = 70:102, duration = 0:16))
  expect_equal(unname(pred2$y_pred), unname(named$y_pred))
  expect_equal(unname(pred2$std_y_pred), unname(named$std_y_pred))
  expect_equal(sqrt(diag(vcov(pred2))), c(pred2$std_y_pred), tolerance = 1e-8)
})

test_that("the starting smoothing parameters are found whatever the scale of the weights", {

  wt <- c(portfolio_LTC$d)
  P <- get_model_matrices(dim(portfolio_LTC$d), c(2, 2))$P
  n <- dim(portfolio_LTC$d)
  diag_P <- list(rep(P[[1]][nrow(P[[1]]), ], n[[2]]), rep(P[[2]][nrow(P[[2]]), ], each = n[[1]]))
  ref <- find_starting_lambda(wt, diag_P, 0.2)
  # the root for c * wt is c times the root for wt; 2.0.0 failed outside [1e-6, 1e12]
  for (scale in c(1e-12, 1e-6, 1e6, 1e12)) {
    expect_equal(find_starting_lambda(wt * scale, diag_P, 0.2) / scale, ref, tolerance = 1e-4)
  }
  y <- log(portfolio_LTC$d / portfolio_LTC$ec)
  expect_error(WH(y = y, wt = portfolio_LTC$d, lambda_start_ratio = 1, verbose = 0), "strictly between 0 and 1")
  expect_error(WH(y = y, wt = portfolio_LTC$d, lambda_start_ratio = 0, verbose = 0), "strictly between 0 and 1")
})

test_that("a 2D selection starts on a table with few observed cells, and says so when it cannot start", {

  # 85 % of zero weights: averaged over all the cells, the share of an observation in its own fitted value
  # never reached the 20 % targeted at the start (2.0.0: raw error of uniroot)
  d <- portfolio_LTC$d; ec <- portfolio_LTC$ec; y <- log(pmax(d, 1) / ec)
  set.seed(2); empty <- sample(length(d), round(0.85 * length(d)))
  wt <- d; wt[empty] <- 0
  expect_no_error(fit <- suppressWarnings(WH(y = y, wt = wt, verbose = 0)))
  expect_true(all(is.finite(fit$lambda)) && all(is.finite(fit$y_hat)))
  d0 <- d; ec0 <- ec; d0[empty] <- 0; ec0[empty] <- 0
  expect_no_error(fit_ml <- suppressWarnings(WH(d0, ec0, verbose = 0)))
  expect_true(all(is.finite(fit_ml$lambda)) && all(is.finite(fit_ml$y_hat)))

  # as in ebmcd, a targeted share out of reach starts from the smallest smoothing parameter of the search
  # interval; whenever it is reachable, the starting values are those of 2.0.0, on a table with 25 % of
  # observed cells as with 55 %
  P <- get_model_matrices(dim(d), c(2, 2))$P; n <- dim(d)
  diag_P <- list(rep(P[[1]][nrow(P[[1]]), ], n[[2]]), rep(P[[2]][nrow(P[[2]]), ], each = n[[1]]))
  for (w in list(c(wt), replace(numeric(length(d)), 200, 3))) {
    expect_equal(find_starting_lambda(w, diag_P, 0.2), rep(exp(wh_log_lambda_interval[[1]]), 2))
  }
  for (n_zero in c(200, 338)) {
    w <- c(d) + 1; w[seq_len(n_zero)] <- 0
    root <- \(dp) exp(stats::uniroot(\(x) mean(w / (w + exp(x) * dp)) - 0.2, c(- 20, 40), tol = 1e-10)$root)
    expect_equal(find_starting_lambda(w, diag_P, 0.2), c(root(diag_P[[1]]), root(diag_P[[2]])), tolerance = 1e-4)
  }

  # no observed cell at all: nothing to start from (2.0.0: raw error of uniroot)
  expect_error(WH(y = y, wt = d * 0, verbose = 0), class = "wh_singular_system")

  # a system refused at the starting values: Nelder-Mead cannot start (2.0.0: raw error of optim)
  local_mocked_bindings(fit_WH_fixed_lambda_reg = function(...) stop_singular_system())
  expect_error(WH(y = y, wt = d, verbose = 0), "cannot start", class = "wh_singular_system")
})

test_that("an evaluation whose Cholesky factorization fails does not stop the selection", {

  # weights x 1e-8: Nelder-Mead explores lambda where W + lambda P is numerically singular (2.0.0: error)
  y <- log(portfolio_LTC$d / portfolio_LTC$ec)
  expect_no_error(fit <- WH(y = y, wt = portfolio_LTC$d * 1e-8, verbose = 0))
  expect_true(all(is.finite(fit$lambda)) && is.finite(fit$diagnosis$REML))
})

test_that("a numerically singular penalized system is refused, not solved in silence", {

  # log-hazard exactly linear, fixed lambda: the smaller the weights, the closer W + lambda P to singular
  x <- 1:30; y <- setNames(1 + 0.1 * x, x); wt <- setNames(seq(5, 50, length.out = 30), x)
  # weights x 1e-10: accurate to 2.5e-7, accepted
  expect_equal(WH(y = y, wt = wt * 1e-10, lambda = 1, verbose = 0)$y_hat, y, tolerance = 1e-5)
  # weights x 1e-15: 2.0.0 returned fitted values off by 1e-2 in silence; x 1e-20: "LAPACK dpbtrf failed"
  for (scale in c(1e-15, 1e-20)) {
    expect_error(WH(y = y, wt = wt * scale, lambda = 1, verbose = 0), "numerically singular",
                 class = "wh_singular_system")
  }
  # during a selection, a refused system scores Inf, without any warning from the optimizer
  set.seed(1); y_noisy <- y + rnorm(30, sd = 0.05)
  expect_no_warning(fit <- WH(y = y_noisy, wt = wt * 1e-10, verbose = 0))
  expect_gt(fit$convergence$outer$failed_evaluations, 0)
  expect_true(is.finite(fit$diagnosis$REML))

  # a long extrapolation solves no new system: accurate, and not refused
  fit <- WH(portfolio_mort$d, portfolio_mort$ec, q = 3, verbose = 0)
  expect_no_error(pred <- predict(fit, newdata = - 150:294))
  expect_equal(pred$y_pred[names(fit$y_hat)], fit$y_hat, tolerance = 1e-4)
})

test_that("the refusal of a numerically singular system does not depend on the order of the data", {

  # 200 zero weights out of 300, q = 3: the same system at the end or at the start of the series. The rule
  # on the Cholesky pivots refused it at the end only (its smallest pivot fell on the zero weight rows
  # eliminated last); the weighted rows are determined to 1e-6 either way
  set.seed(1); y0 <- cumsum(rnorm(300)) / 10
  wt <- c(rep(1, 100), rep(0, 200)); x <- 1:300
  expect_no_error(fit_end <- WH(y = setNames(y0, x), wt = setNames(wt, x), q = 3, lambda = 1e3, verbose = 0))
  expect_no_error(fit_start <- WH(y = setNames(rev(y0), x), wt = setNames(rev(wt), x), q = 3, lambda = 1e3,
                                  verbose = 0))
  expect_equal(unname(rev(fit_start$y_hat)[1:100]), unname(fit_end$y_hat[1:100]), tolerance = 1e-5)

  # weights 1e-15 in place of the zeros: the weighted rows are no longer determined, refused either way
  tiny <- c(rep(1, 100), rep(1e-15, 200))
  for (w in list(tiny, rev(tiny))) {
    expect_error(WH(y = setNames(y0, x), wt = setNames(w, x), q = 3, lambda = 1e3, verbose = 0),
                 "numerically singular", class = "wh_singular_system")
  }

  # unit weights and a fixed lambda of 1e12: fitted values off by 1.6e-4, refused (the pivots accepted it)
  y1 <- setNames(1 + 0.1 * x / 10, x)
  expect_error(WH(y = y1, wt = setNames(rep(1, 300), x), lambda = 1e12, verbose = 0),
               "numerically singular", class = "wh_singular_system")
})

test_that("weighted positions that leave the polynomial trend free are refused", {

  # the penalty leaves free the polynomials of degree below q (their tensor products in 2D): weights on a
  # single row of a 2D table leave a direction carried by the zero weight cells alone, which no ratio on the
  # weighted rows sees
  d <- portfolio_LTC$d; ec <- portfolio_LTC$ec; y <- log(pmax(d, 1) / ec)
  wt <- d; wt[- 10, ] <- 0
  expect_error(WH(y = y, wt = wt, lambda = c(1e2, 1e2), verbose = 0), "polynomial trend",
               class = "wh_singular_system")
  expect_error(WH(y = y, wt = wt, verbose = 0), "polynomial trend", class = "wh_singular_system")
  ec1 <- ec; ec1[, - 3] <- 0
  expect_error(WH(d * (ec1 > 0), ec1, verbose = 0), "polynomial trend", class = "wh_singular_system")

  # 1D: fewer weighted positions than q
  x <- 1:30; w <- setNames(replace(numeric(30), c(4, 20), 1), x)
  expect_error(WH(y = setNames(0.1 * x, x), wt = w, q = 3, lambda = 10, verbose = 0), "polynomial trend",
               class = "wh_singular_system")
  # two observed rows with q = 2 in that dimension are enough
  wt2 <- d; wt2[- c(3, 25), ] <- 0
  expect_no_error(WH(y = y, wt = wt2, lambda = c(1e2, 1e2), verbose = 0))
})

test_that("an exactly null penalized deviance does not keep the PIRLS iterating", {

  # one event per unit of exposure everywhere: the constant fit is exact, its deviance exactly zero, and
  # the relative stopping test of 2.0.0 was never met (200 iterations, converged = FALSE)
  x <- 0:39; d <- ec <- setNames(rep(1, 40), x)
  expect_no_warning(fit <- WH(d, ec, lambda = 1e3, verbose = 0))
  expect_true(fit$convergence$converged)
  expect_lt(fit$convergence$inner$iterations, wh_max_iter)
  expect_lt(max(abs(fit$y_hat)), 1e-8)

  # the rounding floor also ends a fit asked for a zero tolerance (2.0.0 looped forever)
  expect_no_warning(fit0 <- WH(portfolio_mort$d, portfolio_mort$ec, lambda = 1e2, tol_dev = 0, verbose = 0))
  expect_true(fit0$convergence$converged)
})

test_that("predict adds the observed positions to newdata and handles non contiguous positions", {

  fit <- WH(portfolio_mort$d, portfolio_mort$ec, verbose = 0)
  ref <- predict(fit, newdata = 40:110)

  # newdata beyond the observations only: the observed positions are added (2.0.0 recycled silently)
  pred <- predict(fit, newdata = 100:110)
  expect_equal(names(pred$y_pred), as.character(c(50:94, 100:110)))
  expect_equal(pred$y_pred, ref$y_pred[names(pred$y_pred)])
  expect_equal(unname(pred$y_pred[as.character(50:94)]), unname(fit$y_hat), tolerance = 1e-6)

  # non contiguous newdata: the value at 105 is the value at 105 (2.0.0 returned the value at 100)
  pred <- predict(fit, newdata = c(45:49, 105))
  expect_equal(names(pred$y_pred), as.character(c(45:94, 105)))
  expect_equal(pred$y_pred, ref$y_pred[names(pred$y_pred)])
  expect_equal(pred$std_y_pred, ref$std_y_pred[names(pred$y_pred)])
  expect_equal(unname(sqrt(diag(vcov(pred)))), unname(pred$std_y_pred), tolerance = 1e-8)

  expect_error(predict(fit, newdata = 100.5), "grid of the observations")

  fit2 <- WH(portfolio_LTC$d, portfolio_LTC$ec, verbose = 0)
  ref2 <- predict(fit2, newdata = list(age = 70:109, duration = 0:19))  # the grid spanned by pred2
  pred2 <- predict(fit2, newdata = list(age = c(105, 109), duration = 19))
  rows <- rownames(pred2$y_pred); cols <- colnames(pred2$y_pred)
  expect_equal(rows, as.character(c(70:99, 105, 109)))
  expect_equal(pred2$y_pred[as.character(70:99), as.character(0:14)], fit2$y_hat)
  expect_equal(cols, as.character(c(0:14, 19)))
  expect_equal(pred2$y_pred, ref2$y_pred[rows, cols])
  expect_equal(pred2$std_y_pred, ref2$std_y_pred[rows, cols])
  expect_equal(sqrt(diag(vcov(pred2))), c(pred2$std_y_pred), tolerance = 1e-8)
})

test_that("a 2D extrapolation far from the observations goes through, or fails with the classed error", {

  # penalty of the new cells alone, 400 rows away with smoothing parameters 16 decades apart: its band
  # Cholesky failed under the LAPACK builds tried (reference and OpenBLAS; 2.0.0: raw LAPACK error); the band
  # QR of its square root that replaced it goes through. Whatever happens, a failure must be the classed one
  set.seed(5); y <- matrix(rnorm(60), 10, 6, dimnames = list(1:10, 1:6))
  fit <- WH(y = y, wt = y * 0 + 1, lambda = c(1e-8, 1e8), verbose = 0)
  res <- tryCatch(predict(fit, newdata = list(1:410, 1:6)), error = identity)
  if (inherits(res, "error")) {
    expect_s3_class(res, "wh_singular_system")
    expect_match(conditionMessage(res), "extrapolation system")
  } else {
    expect_s3_class(res, "WH_2d")
  }
})

test_that("2D predict handles a grid whose two compact penalties have the same size", {

  # 30 x 30 grid with q = (2, 2): mapply() bound the two penalties into one matrix (2.0.0 failed too)
  fit2 <- WH(portfolio_LTC$d, portfolio_LTC$ec, verbose = 0)
  pred <- predict(fit2, newdata = list(age = 70:99, duration = 0:29))
  expect_equal(dim(pred$y_pred), c(30L, 30L))
  expect_equal(pred$y_pred[, as.character(0:14)], fit2$y_hat)
  expect_true(all(is.finite(pred$std_y_pred)) && all(pred$std_y_pred > 0))
  expect_equal(sqrt(diag(vcov(pred))), c(pred$std_y_pred), tolerance = 1e-8)
})

test_that("one-dimensional arrays are accepted as vectors", {

  d <- portfolio_mort$d; ec <- portfolio_mort$ec
  fit <- WH(d, ec, verbose = 0)
  fit_arr <- WH(array(d, dimnames = list(names(d))), array(ec, dimnames = list(names(ec))), verbose = 0)
  expect_s3_class(fit_arr, "WH_1d")
  expect_equal(c(fit_arr$y_hat), fit$y_hat)
  pred <- predict(fit, newdata = 40:110); pred_arr <- predict(fit_arr, newdata = 40:110)
  expect_equal(c(pred_arr$y_pred), c(pred$y_pred))
  expect_equal(c(pred_arr$std_y_pred), c(pred$std_y_pred))
  expect_equal(unname(vcov(pred_arr)), unname(vcov(pred)))
  expect_equal(output_to_df(pred_arr), output_to_df(pred))
  tab <- table(factor(rep(names(d), times = d), levels = names(d)))
  fit_tab <- WH(tab, array(ec, dimnames = list(names(ec))), verbose = 0)
  expect_equal(c(unclass(fit_tab$y_hat)), c(fit$y_hat))
})

test_that("2D outputs have the same attributes whatever the path, without names on dim()", {

  # portfolio_LTC carries names(dim()); 2.0.0 kept them at fixed lambda and lost them when the
  # selection transposed the data (t() of R <= 4.6), while t() of R-devel keeps them on both paths
  d <- portfolio_LTC$d; ec <- portfolio_LTC$ec
  expect_named(dim(d), c("age", "duration"))
  fits <- list(
    selected = WH(d, ec, verbose = 0),                                    # transposed by the selection
    selected_t = WH(aperm(d), aperm(ec), verbose = 0),                    # not transposed
    fixed = WH(d, ec, lambda = c(1e2, 1e2), verbose = 0),
    reg = WH(y = log(pmax(d, 1) / ec), wt = d, lambda = c(1e2, 1e2), verbose = 0))
  for (fit in fits) for (cmp in c("y", "y_hat", "std_y_hat", "res", "edf", "wt")) {
    expect_null(names(dim(fit[[cmp]])))
    expect_named(dimnames(fit[[cmp]]), names(dimnames(fit$y)))
  }
  for (cmp in c("y", "y_hat", "std_y_hat", "res", "edf", "wt")) {
    expect_identical(attributes(fits$fixed[[cmp]]), attributes(fits$selected[[cmp]]))
    expect_identical(dimnames(fits$fixed[[cmp]]), dimnames(d))
  }
})

test_that("the 1D log pseudo-determinant of the penalty is exact, also for long series", {

  # exact integer determinant of D D' by fraction-free (Bareiss) elimination
  bareiss <- function(M) {
    prev <- 1
    for (k in 1:(nrow(M) - 1)) {
      for (i in (k + 1):nrow(M)) for (j in (k + 1):nrow(M)) M[i, j] <- (M[i, j] * M[k, k] - M[i, k] * M[k, j]) / prev
      prev <- M[k, k]
    }
    M[nrow(M), nrow(M)]
  }
  for (q in 1:6) for (n in (q + 2):(q + 9)) {
    G <- tcrossprod(diff(diag(n), differences = q))
    expect_equal(log_pdet_P(n, q), log(bareiss(G)), tolerance = 1e-12)
  }
  # 2.0.0 summed the logs of LAPACK eigenvalues: NaN here (smallest nonzero eigenvalue computed negative)
  set.seed(1); d <- rpois(3000, 50); names(d) <- seq_along(d)
  fit <- WH(d, rep(1000, 3000), q = 3, lambda = 1e6, verbose = 0)
  expect_true(is.finite(fit$diagnosis$REML))
})

# Reference of the 1D extrapolation: dense QR of the augmented least squares problem [W^1/2 ; lambda^1/2 D]
# on the extended grid, zero weights on the new positions (conditioning sqrt(cond(A)), not cond(A) as the
# extended normal equations that 2.0.0 factorized: off by 65 % at q = 3 for 1 000 new positions)
qr_extended <- function(fit, n_left, n_right) {
  q <- fit$q; wt <- c(rep(0, n_left), unname(fit$wt), rep(0, n_right))
  b <- c(rep(0, n_left), unname(fit$tXWz), rep(0, n_right)); p <- length(wt)
  X <- rbind(diag(sqrt(wt)), sqrt(fit$lambda) * diff(diag(p), differences = q))
  rhs <- c(ifelse(wt > 0, b / sqrt(pmax(wt, 1e-300)), 0), rep(0, p - q))
  qrX <- qr(X); o <- order(qrX$pivot)
  K <- backsolve(qr.R(qrX), diag(p))[o, , drop = FALSE]
  list(y = qr.coef(qrX, rhs), sd = sqrt(rowSums(K^2)), V = tcrossprod(K))
}
rel_max <- function(x, y) max(abs(x - y) / abs(y))

# Tolerance 1e-7: ten times the largest gap of these expectations to the QR measured under R 4.6.2 with
# OpenBLAS, R 4.6.2 and R-devel with the reference LAPACK (9.3e-9, values 1 000 positions on the right),
# which is the noise of the reference itself: the QR of LINPACK (dqrdc2, used here) and the pivoted QR of
# LAPACK (dgeqp3) differ from each other by up to 7.7e-9 on these values (dev/audit/point8_predict_qr.R).
# 2.0.0 is off by 2.5e-4 (q = 2, 2 000 positions) to 2.4 times the values (q = 3, 1 000 positions)
test_that("a far 1D extrapolation is exact: values and standard errors against a dense QR", {

  fit <- WH(portfolio_mort$d, portfolio_mort$ec, q = 3, verbose = 0)   # selected lambda
  pred <- predict(fit, newdata = (50 - 1000):(94 + 1000))
  left <- qr_extended(fit, 1000, 0); right <- qr_extended(fit, 0, 1000)
  expect_lt(rel_max(unname(pred$std_y_pred[1:1000]), left$sd[1:1000]), 1e-7)
  expect_lt(rel_max(unname(pred$y_pred[1:1000]), left$y[1:1000]), 1e-7)
  expect_lt(rel_max(unname(pred$std_y_pred[1045 + 1:1000]), right$sd[45 + 1:1000]), 1e-7)
  expect_lt(rel_max(unname(pred$y_pred[1045 + 1:1000]), right$y[45 + 1:1000]), 1e-7)
  # observed rows: the fit itself, which the QR of the observed weights confirms
  obs <- 1000 + 1:45
  expect_identical(unname(pred$y_pred[obs]), unname(fit$y_hat))
  expect_identical(unname(pred$std_y_pred[obs]), unname(fit$std_y_hat))
  expect_lt(rel_max(unname(fit$std_y_hat), right$sd[1:45]), 1e-7)
})

test_that("vcov() of a 1D prediction is exact on its observed, cross and extrapolated blocks", {

  fit <- WH(portfolio_mort$d, portfolio_mort$ec, q = 3, verbose = 0)
  pred <- predict(fit, newdata = c(-250:49, 95:394))      # 300 positions on each side
  ref <- qr_extended(fit, 300, 300)
  V <- vcov(pred)
  expect_lt(max(abs(V - ref$V)) / max(ref$V), 1e-7)
  left <- 1:300; right <- 345 + 1:300
  expect_lt(max(abs(V[left, right] - ref$V[left, right])) / max(abs(ref$V[left, right])), 1e-7)
  expect_lt(rel_max(sqrt(diag(V)), unname(pred$std_y_pred)), 1e-12)
  # a subset of the grid is the same subset of the covariance
  sub <- predict(fit, newdata = c(-250, 0, 394))
  expect_equal(vcov(sub), V[c(1, 251, 301:345, 645), c(1, 251, 301:345, 645)], tolerance = 1e-12)
})

test_that("a 1D extrapolation of 2 000 positions at q = 2 is exact", {

  skip_on_cran()  # a dense QR of 2 045 columns: 5 s
  fit <- WH(portfolio_mort$d, portfolio_mort$ec, q = 2, verbose = 0)
  pred <- predict(fit, newdata = 50:(94 + 2000))
  ref <- qr_extended(fit, 0, 2000); new <- 45 + 1:2000
  expect_lt(rel_max(unname(pred$std_y_pred[new]), ref$sd[new]), 1e-7)
  expect_lt(rel_max(unname(pred$y_pred[new]), ref$y[new]), 1e-7)
})

# Reference of the 2D extrapolation, conditional on the observed fit: with X = [lambda_1^1/2 (I (x) D_1) ;
# lambda_2^1/2 (D_2 (x) I)] the square root of the penalty of the extended table (column-major cells), X_1 / X_2
# its observed / new columns, the new values are - argmin || X_1 y_hat + X_2 y_new ||, of variance
# M V_11 M' + (X_2'X_2)^-1 with M = X_2^+ X_1, by the dense QR of X_2 (LINPACK). 2.0.0 and dev up to this fix
# factorized X_2'X_2 itself by a band Cholesky, which loses cond(X_2'X_2) eps: 2.1e-3 on the values and 1.1e-5
# on the standard errors at q = 3 with 30 durations added (dev/audit/point8_2d_diagnostic.R)
qr_conditional_2d <- function(fit, n_add) {
  n <- dim(fit$wt); N <- n + n_add; q <- fit$q; lambda <- fit$lambda
  X <- rbind(sqrt(lambda[[1]]) * kronecker(diag(N[[2]]), diff(diag(N[[1]]), differences = q[[1]])),
             sqrt(lambda[[2]]) * kronecker(diff(diag(N[[2]]), differences = q[[2]]), diag(N[[1]])))
  obs <- c(matrix(seq_len(prod(N)), N[[1]])[seq_len(n[[1]]), seq_len(n[[2]])])
  qr2 <- qr(X[, - obs]); o <- order(qr2$pivot)
  M <- qr.coef(qr2, X[, obs])
  K <- backsolve(qr.R(qr2), diag(nrow(M)))[o, , drop = FALSE]
  V11 <- vcov(fit); V12 <- - V11 %*% t(M)
  V <- matrix(0, prod(N), prod(N))
  V[obs, obs] <- V11; V[obs, - obs] <- V12; V[- obs, obs] <- t(V12); V[- obs, - obs] <- M %*% (- V12) + tcrossprod(K)
  list(obs = obs, y = - drop(M %*% c(fit$y_hat)), sd = sqrt(diag(V)[- obs]), V = V)
}
# Tolerance 1e-6: ten times the largest gap of these expectations to the QR measured under R 4.6.2 with OpenBLAS,
# R 4.6.2 and R-devel with the reference LAPACK (9.9e-8, values, q = 3, 30 durations; dev/audit/point8_2d_marges.R),
# which is the noise of the reference itself: under the reference BLAS the QR of LINPACK (used here) and that of
# LAPACK differ from each other by 1.1e-7 on these values, and predict() is 1.5e-8 from the second
# (dev/audit/resultats/point8_2d_conditionnel-apres-R-4.6.2-ref-2026-11-28.txt). Before the fix: off by 1.2e-5 to 2.1e-3
TOL_2D <- 1e-6
newdata_2d <- function(fit, n_add) mapply(\(x, k) x[[1]]:(x[[length(x)]] + k),
                                          lapply(dimnames(fit$wt), as.numeric), n_add, SIMPLIFY = FALSE)

test_that("a far 2D extrapolation is exact: values, standard errors and vcov() against a dense QR", {

  skip_on_cran()  # a dense QR of 900 columns and a vcov() of 1 350 cells: 4 s

  fit <- WH(portfolio_LTC$d, portfolio_LTC$ec, q = c(3, 3), verbose = 0)   # selected lambda
  # 30 durations added to the 15 observed: 900 new cells, more than the 450 observed
  pred <- predict(fit, newdata = newdata_2d(fit, c(0, 30)))
  ref <- qr_conditional_2d(fit, c(0, 30))
  expect_lt(rel_max(c(pred$y_pred)[- ref$obs], ref$y), TOL_2D)
  expect_lt(rel_max(c(pred$std_y_pred)[- ref$obs], ref$sd), TOL_2D)
  expect_identical(c(pred$y_pred)[ref$obs], c(fit$y_hat))
  expect_identical(c(pred$std_y_pred)[ref$obs], c(fit$std_y_hat))
  V <- vcov(pred)
  expect_lt(max(abs(V - ref$V)) / max(ref$V), TOL_2D)
  cross <- abs(ref$V[ref$obs, - ref$obs])
  expect_lt(max(abs(V[ref$obs, - ref$obs] - ref$V[ref$obs, - ref$obs])) / max(cross), TOL_2D)
  expect_lt(rel_max(sqrt(diag(V)), c(pred$std_y_pred)), TOL_2D)
})

test_that("a far 2D extrapolation with fewer new cells than observed is exact", {

  # 15 durations added: 450 new cells, as many as observed (the other branch of the variance loop)
  fit <- WH(portfolio_LTC$d, portfolio_LTC$ec, q = c(3, 3), verbose = 0)
  pred <- predict(fit, newdata = newdata_2d(fit, c(0, 15)))
  ref <- qr_conditional_2d(fit, c(0, 15))
  expect_lt(rel_max(c(pred$y_pred)[- ref$obs], ref$y), TOL_2D)
  expect_lt(rel_max(c(pred$std_y_pred)[- ref$obs], ref$sd), TOL_2D)
})

test_that("a 2D extrapolation in both dimensions at once is exact", {

  skip_on_cran()  # a dense QR of 1 200 columns and a vcov() of 1 650 cells
  fit <- WH(portfolio_LTC$d, portfolio_LTC$ec, q = c(3, 3), verbose = 0)
  pred <- predict(fit, newdata = newdata_2d(fit, c(25, 15)))
  ref <- qr_conditional_2d(fit, c(25, 15))
  expect_lt(rel_max(c(pred$y_pred)[- ref$obs], ref$y), TOL_2D)
  expect_lt(rel_max(c(pred$std_y_pred)[- ref$obs], ref$sd), TOL_2D)
  # 55 x 30 grid: new cells numbered by age first (band 3 x 30 instead of 3 x 55), vcov() put back in grid order
  expect_equal(nrow(pred$R_22) - 1, 90)
  V <- vcov(pred)
  expect_lt(max(abs(V - ref$V)) / max(ref$V), TOL_2D)
  expect_lt(max(abs(V[ref$obs, - ref$obs] - ref$V[ref$obs, - ref$obs])) / max(abs(ref$V[ref$obs, - ref$obs])), TOL_2D)
  fit2 <- WH(portfolio_LTC$d, portfolio_LTC$ec, verbose = 0)                # q = 2, selected lambda
  pred2 <- predict(fit2, newdata = newdata_2d(fit2, c(0, 30)))
  ref2 <- qr_conditional_2d(fit2, c(0, 30))
  expect_lt(rel_max(c(pred2$y_pred)[- ref2$obs], ref2$y), TOL_2D)
  expect_lt(rel_max(c(pred2$std_y_pred)[- ref2$obs], ref2$sd), TOL_2D)
})

test_that("a 2D prediction inside the observed grid returns the fit, and vcov() its block", {

  # no new cell: nothing to factorize (the band QR refused an empty system before this case was handled)
  fit <- WH(portfolio_LTC$d, portfolio_LTC$ec, lambda = c(1e1, 1e2), verbose = 0)
  pred <- predict(fit, newdata = list(age = 70:80, duration = 0:5))
  expect_equal(unname(pred$y_pred), unname(fit$y_hat))
  expect_equal(unname(pred$std_y_pred), unname(fit$std_y_hat))
  expect_equal(vcov(pred), vcov(fit))
})
