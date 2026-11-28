# Band kernels of the 2.1, against the equivalent dense algebra written in base R.

band_system <- function(d, lambda, q) {
  if (is.null(dim(d))) {
    P <- crossprod(diff(diag(length(d)), differences = q))
    band <- q
  } else {
    p <- dim(d)
    P <- lambda[[1]] / lambda[[2]] * (diag(p[[2]]) %x% crossprod(diff(diag(p[[1]]), differences = q[[1]]))) +
      crossprod(diff(diag(p[[2]]), differences = q[[2]])) %x% diag(p[[1]])
    lambda <- lambda[[2]]
    band <- q[[2]] * p[[1]]
  }
  A <- lambda * P
  diag(A) <- diag(A) + c(d)
  R <- chol(A)
  list(V = chol2inv(R), R_compact = banded_to_compact(R, band), band = band)
}

test_that("selected inverse: the band of A^{-1} from the band Cholesky factor (Takahashi)", {

  for (q in 1:3) {
    s <- band_system(portfolio_mort$d, 1e3, q)
    expect_equal(band_inverse_compact_cpp(s$R_compact), banded_to_compact(s$V, s$band), tolerance = 1e-10)
    expect_equal(diag_V_compact_cpp(s$R_compact), diag(s$V), tolerance = 1e-10)
  }
  s <- band_system(portfolio_LTC$d, c(1e1, 1e2), c(2, 2))
  expect_equal(band_inverse_compact_cpp(s$R_compact), banded_to_compact(s$V, s$band), tolerance = 1e-10)
  expect_equal(diag_V_compact_cpp(s$R_compact), diag(s$V), tolerance = 1e-10)
})

test_that("2D extrapolation variance: band C++ loop equals the dense formula, fewer or more new cells than observed", {

  fit <- WH(portfolio_LTC$d, portfolio_LTC$ec, verbose = 0)
  # 30 x 15 observed cells (p = 450): 270 new cells on the first grid (loop over the new cells), 550 on the
  # second (loop over the observed cells)
  for (newdata in list(list(age = 65:104, duration = 0:17), list(age = 65:104, duration = 0:24))) {
    pred <- predict(fit, newdata = newdata)
    # dense: V_22 = A V_11 A' + P_22^{-1}, A = - P_22^{-1} P_21, on the full grid
    n_tot <- lengths(newdata)
    P <- fit$lambda[[1]] * (diag(n_tot[[2]]) %x% crossprod(diff(diag(n_tot[[1]]), differences = 2))) +
      fit$lambda[[2]] * (crossprod(diff(diag(n_tot[[2]]), differences = 2)) %x% diag(n_tot[[1]]))
    fit_pos <- pred$ind_fit
    expect_equal(prod(n_tot) - length(fit_pos) > length(fit_pos), n_tot[[2]] == 25)
    P22_inv <- solve(P[- fit_pos, - fit_pos])
    A <- - P22_inv %*% P[- fit_pos, fit_pos]
    V22 <- A %*% vcov(fit) %*% t(A) + P22_inv
    expect_equal(c(pred$std_y_pred)[- fit_pos], sqrt(diag(V22)), tolerance = 1e-8)
  }
})

test_that("band solves refuse a right-hand side of the wrong length", {

  s <- band_system(portfolio_mort$d, 1e3, 2)
  b <- as.numeric(seq_along(portfolio_mort$d))
  expect_equal(backsolve_compact_cpp(s$R_compact, b), backsolve(compact_to_tri(s$R_compact), b), tolerance = 1e-10)
  # 2.0.0 solved the first values and returned the others untouched (a shorter one was overrun)
  expect_error(backsolve_compact_cpp(s$R_compact, c(b, 1)), "do not match")
  expect_error(backsolve_compact_cpp(s$R_compact, b[- 1]), "do not match")
})

test_that("a band factorization that fails or is not finite raises the classed condition", {

  P <- create_P_compact_cpp(10L, 2L)
  indefinite <- P; indefinite[nrow(P), 5] <- - 1
  expect_error(cholesky_or_singular(indefinite + 0), class = "wh_singular_system")
  for (bad in c(Inf, NaN, NA)) {
    not_finite <- P + 1; not_finite[nrow(P), 5] <- bad
    expect_error(cholesky_or_singular(not_finite), "not finite", class = "wh_singular_system")
  }
  pd <- P; pd[nrow(P), ] <- pd[nrow(P), ] + 1
  expect_equal(cholesky_or_singular(pd + 0), cholesky_compact_lapack(pd))
})

test_that("REML criterion: band computation equals the dense formula, in 1D and in 2D", {

  dense_reml <- function(y, wt, P_list, lambda) {
    P <- Reduce(`+`, mapply(`*`, lambda, P_list, SIMPLIFY = FALSE))
    A <- P; diag(A) <- diag(A) + c(wt)
    y0 <- ifelse(c(wt) == 0, 0, c(y))
    y_hat <- solve(A, c(wt) * y0)
    dev <- sum(c(wt) * (y0 - y_hat) ^ 2)
    pen <- sum(y_hat * (P %*% y_hat))
    s <- eigen(P, symmetric = TRUE, only.values = TRUE)$values
    q_null <- sum(s < 1e-9 * max(s))
    log_pdet <- sum(log(sort(s, decreasing = TRUE)[seq_len(length(s) - q_null)]))
    K <- determinant(A)$modulus[[1]] - log_pdet - q_null * log(2 * pi)
    (dev + pen) / 2 + K / 2 + sum(wt > 0) / 2 * log(2 * pi)
  }
  d <- portfolio_mort$d; y <- log(d / portfolio_mort$ec)
  for (q in 1:3) {
    P <- crossprod(diff(diag(length(d)), differences = q))
    fit <- WH(y = y, wt = d, lambda = 1e3, q = q, verbose = 0)
    expect_equal(fit$diagnosis$REML, dense_reml(y, d, list(P), 1e3), tolerance = 1e-8)
  }
  d2 <- portfolio_LTC$d; y2 <- log(d2 / portfolio_LTC$ec); n <- dim(d2)
  P2 <- list(diag(n[[2]]) %x% crossprod(diff(diag(n[[1]]), differences = 2)),
             crossprod(diff(diag(n[[2]]), differences = 2)) %x% diag(n[[1]]))
  fit2 <- WH(y = y2, wt = d2, lambda = c(1e1, 1e2), verbose = 0)
  expect_equal(fit2$diagnosis$REML, dense_reml(y2, d2, P2, c(1e1, 1e2)), tolerance = 1e-8)
})

test_that("2D extrapolation factor: R'R is the penalty of the new cells, R upper with a positive diagonal", {

  # observed block 6 x 4 inside grids extended below, on the right, and on every side
  for (case in list(list(N = c(10, 4), q = c(2, 2), off = c(0, 0)), list(N = c(6, 9), q = c(3, 2), off = c(0, 0)),
                    list(N = c(9, 7), q = c(1, 3), off = c(2, 1)), list(N = c(8, 8), q = c(3, 3), off = c(1, 2)))) {
    N <- case$N; q <- case$q; lambda <- c(7.5, 0.3)
    obs <- c(matrix(seq_len(prod(N)), N[[1]])[case$off[[1]] + 1:6, case$off[[2]] + 1:4])
    P <- lambda[[1]] * (diag(N[[2]]) %x% crossprod(diff(diag(N[[1]]), differences = q[[1]]))) +
      lambda[[2]] * (crossprod(diff(diag(N[[2]]), differences = q[[2]])) %x% diag(N[[1]]))
    ext <- qr_penalty_new_compact(N, q, lambda, obs); R <- ext$R
    # numbered along the shorter dimension: the smaller band
    expect_equal(nrow(R) - 1, min(N[[1]] * q[[2]], N[[2]] * q[[1]]))
    expect_equal(ext$new_order, seq_len(prod(N))[- obs][ext$perm])
    expect_true(all(R[nrow(R), ] > 0))
    band <- nrow(R) - 1; m <- ncol(R)
    Rd <- matrix(0, m, m)
    for (j in seq_len(m)) for (i in max(1, j - band):j) Rd[i, j] <- R[band + 1 + i - j, j]
    expect_lt(max(abs(crossprod(Rd) - P[ext$new_order, ext$new_order])) / max(abs(P)), 1e-14)
  }
  # a factor that is not finite is the classed refusal of the extrapolation
  expect_error(qr_penalty_new_compact(c(10, 4), c(2, 2), c(Inf, 1), 1:8), "extrapolation system",
               class = "wh_singular_system")
})
