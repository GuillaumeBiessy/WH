# Constants----

# Search interval of log(lambda) for Brent's algorithm in 1D, lambda in [1e-6, 1e12]; a selected lambda
# beyond it in 2D (Nelder-Mead is not bounded) is also reported as a boundary solution.
wh_log_lambda_interval <- c(- 6, 12) * log(10)

# Distance in log(lambda) to an end of that interval under which the selected lambda is taken as lying
# at the boundary: one decade. When the optimum is at infinity the criterion is flat to machine precision
# well before the bound (exactly linear log-hazard, q = 2: Brent stops at lambda = 5e11), so the tolerance
# of stats::optimize (used by WHfull) misses it; beyond 1e11 the fit is the unpenalized polynomial anyway.
wh_edge_tol <- log(10)

# Maximum number of PIRLS iterations (WH 2.0.0 had none: tol_dev = 0 looped forever).
wh_max_iter <- 200

# Numerically singular penalized system A = W + lambda P: refused when 1 / (A_kk Sigma_kk), Sigma = A^-1,
# falls below wh_pivot_tol * p on a row k of positive weight. 1 / Sigma_kk is the Cholesky pivot that row
# would get if it were eliminated last, so the test does not depend on the order of the data: the rule on
# the pivots it replaces refused 200 zero weights closing a 1D series (q = 3, lambda = 1e3) and accepted
# them opening it, the same system. Rows of zero weight are left out: their variance grows with the
# distance to the observations, which is no loss of precision on the weighted rows (determined to 1e-6
# there). The fitted values then carry an error of at most 0.63 p eps / that ratio (measured on 1D and 2D
# fits with p from 30 to 3000, dev/pivot-tol/regle_symetrique.R), so this tolerance admits errors up to
# about 6e-4. WH 2.0.0 solved such systems in silence (regression, weights x 1e-15: fitted values off by
# 1e-2). The ratio to the diagonal entry of the same row, not to the largest one, keeps well conditioned
# systems with weights spread over many decades. Since Sigma_kk <= 1 / w_k, w_k / A_kk bounds the ratio
# from below at no cost: the selected inverse is only computed when that bound falls under the tolerance.
wh_pivot_tol <- 1e3 * .Machine$double.eps

# Rank under which the polynomial trend left free by the penalty is taken as undetermined by the weighted
# cells (relative tolerance of the QR decomposition of its orthonormal basis restricted to those cells):
# a structural deficiency leaves a residual at rounding level, far below it
wh_rank_tol <- 1e-10

# Relative rounding floor of a Poisson deviance: times sum(d), it bounds the absolute rounding error of the
# deviance, which does not vanish with the deviance itself. The PIRLS stopping test adds it to its relative
# threshold, which an exactly null deviance never met (WH 2.0.0 iterated until its cap).
wh_dev_floor_rel <- .Machine$double.eps

# Model matrices----

eigen_dec <- function(n, q) {

  P <- create_P_compact_cpp(n, q)
  s <- eigenvalues_compact_lapack(P)
  s[seq_len(q)] <- 0 # numerical issues without this line

  list(P = P, s = s)
}

log_pdet_P <- function(n, q) {

  # Log of the product of the nonzero eigenvalues of P = D'D, D being the difference matrix of order q
  # on n points. It equals log det(D D'), whose closed form sum_{k=0}^{q-1} log(C(n+k, 2k+1) / C(2k, k))
  # is checked in exact integer arithmetic in the tests. The eigenvalues of P computed by LAPACK lose
  # their relative accuracy for long series (q = 3, n = 1000: 3e-3 on the sum; n = 3000: negative).
  k <- seq_len(q) - 1
  sum(lchoose(n + k, 2 * k + 1) - lchoose(2 * k, k))
}

get_model_matrices <- function(n, q) {

  if (length(n) == 1) {
    P <- create_P_compact_cpp(n, q)
    s <- NULL # the 1D criterion uses the closed form of log_pdet_P instead of eigenvalues
  } else {
    eig <- list(eigen_dec(n[[1]], q[[1]]), eigen_dec(n[[2]], q[[2]]))
    P <- list(eig[[1]]$P, eig[[2]]$P)
    s_eig <- list(eig[[1]]$s, eig[[2]]$s)
    s <- list(rep(s_eig[[1]], n[[2]]), rep(s_eig[[2]], each = n[[1]]))
  }
  list(P = P, s = s)
}

q_diff <- function(y_hat, q, margin = 0, final_transpose = TRUE) {

  if (!is.null(dim(y_hat)) && margin == 1) y_hat <- t(y_hat)
  out <- diff(y_hat, differences = q)
  if (final_transpose) out <- t(out)
  return(out)
}

get_RESS_2d_aux <- function(y_hat, q, margin) {

  delta <- q_diff(y_hat, q, margin, final_transpose = FALSE)
  sum(delta * delta)
}

get_RESS <- function(y_hat, q) {

  if (length(q) == 1) {
    delta <- q_diff(y_hat, q)
    sum(delta * delta)
  } else {
    c(get_RESS_2d_aux(y_hat, q[[1]], 2), get_RESS_2d_aux(y_hat, q[[2]], 1))
  }
}

get_edf_tot <- function(R, wt) {

  sum(wt * diag_V_compact_cpp(R))
}

# Model diagnoses----

get_tXWz_reg <- function(y, wt) {

  # A zero weight cancels its observation, which may be missing (y = log(d / ec) is NA when d = 0)
  ifelse(wt == 0, 0, wt * y)
}

compute_res_reg <- function(y, y_hat, wt) {

  y[wt == 0] <- 0
  sqrt(wt) * (y - y_hat)
}

#' Deviance residuals for Poisson GLM
#'
#' @param D Vector or matrix containing the number of observed events
#' @param D_hat Vector or matrix containing the number of predicted events
#'
#' @returns A vector or matrix (depending on the input type, will be a matrix
#'   if at least one of the input is) containing the deviance residuals
#' @keywords internal
compute_res_deviance <- function(D, D_hat) {

  D_diff <- D - D_hat
  log_D_diff <- ifelse(D == 0, 0, D * (log(D) - log(D_hat)))

  sign(D_diff) * sqrt(2 * pmax(log_D_diff - D_diff, 0))
}

compute_K <- function(p, q, s, lambda, R) {

  if (all(p == q)) 0 else {

    log_det_S <- if (length(lambda) == 1) {

      (p - q) * log(lambda) + log_pdet_P(p, q)

    } else {

      is_s_pos <- s[[1]] != 0 | s[[2]] != 0
      lambda_s <- list(lambda[[1]] * s[[1]], lambda[[2]] * s[[2]])
      (lambda_s[[1]] + lambda_s[[2]])[is_s_pos] |> log() |> sum()
    }
    diag_R <- R[nrow(R), ]
    2 * sum(log(diag_R)) - log_det_S - prod(q) * log(2 * pi)
  }
}

compute_REML <- function(dev, pen, p, q, s, lambda, R, l_sat = 0, K = NULL) {

  if (is.null(K)) K <- compute_K(p, q, s, lambda, R)
  (dev + pen) / 2 + K / 2 - l_sat
}

#' Diagnosis for Model Fit
#'
#' @param dev Deviance of the model
#' @param pen Penalization force
#' @param sum_edf Effective dimension
#' @param n_pos Number of strictly positive weights
#' @param p Number of parameters
#' @param q Orders of the penalization matrices
#' @param s eigenvalues for the penalization matrix
#' @param lambda smoothing parameters
#' @param R triangular factor
#' @param l_sat likelihood for the saturated model
#'
#' @returns A data.frame containing various diagnosis about the fit
#' @keywords internal
get_diagnosis <- function(dev, pen, sum_edf, n_pos, p, q, s, lambda, R, l_sat = 0) {

  AIC <- dev + 2 * sum_edf
  BIC <- dev + log(n_pos) * sum_edf
  GCV <- n_pos * dev / (n_pos - sum_edf) ^ 2

  K <- compute_K(p, q, s, lambda, R)
  REML <- compute_REML(dev = dev, pen = pen, q = q, K = K, l_sat = l_sat)

  data.frame(dev = dev, pen = pen, K = K, sum_edf = sum_edf, n_pos = n_pos,
             AIC = AIC, BIC = BIC, GCV = GCV, REML = REML)
}

# Misc functions----

check_finite_nonneg <- function(x, name) {

  if (!is.numeric(x)) stop(name, " should be numeric")
  if (anyNA(x) || any(!is.finite(x))) stop(name, " should not contain missing or infinite values")
  if (any(x < 0)) stop(name, " should not contain negative values")
}

backsolve2 <- function(R, y) {

  dim(y) <- NULL
  backsolve_compact_cpp(R, backsolve_compact_cpp(R, y, transpose = TRUE))
}

get_pred_grid <- function(data, newdata) {

  # Observations are consecutive points of a regular grid: the prediction is computed on the grid
  # spanning both the observations and newdata, then returned on their union only
  step <- if (length(data) > 1) data[[2]] - data[[1]] else 1
  if (length(data) > 2 && any(abs(diff(data) - step) > 1e-8 * abs(step))) stop(
    "Extrapolation requires equally spaced observation positions")
  k <- (c(data, newdata) - data[[1]]) / step
  if (any(abs(k - round(k)) > 1e-8)) stop(
    "newdata should only contain positions on the grid of the observations (step ", step, ")")
  k <- round(k)
  k_min <- min(k)
  grid <- data[[1]] + step * seq(k_min, max(k))
  list(grid = grid,
       ind_fit = seq_along(data) - k_min,
       keep = sort(unique(k)) - k_min + 1)
}

extend_vector <- function(v, dims) {

  if (length(v) < dims) c(v, rep(v[[length(v)]], dims - 1)) else v
}

init_y_hat <- function(d, off) {

  ifelse(off == - Inf, 0, log(pmax(d, 1e-8)) - off)
}

compute_z <- function(y_hat, new_wt, d) {

  y_hat + ifelse(new_wt == 0, 0, d / new_wt - 1)
}

get_l_sat <- function(n) {

  - n / 2 * log(2 * pi)
}

find_starting_lambda <- function(wt, diag_P, lambda_start_ratio) {

  if (is.list(diag_P)) {
    dim(wt) <- NULL
    c(find_starting_lambda(wt, diag_P[[1]], lambda_start_ratio),
      find_starting_lambda(wt, diag_P[[2]], lambda_start_ratio))
  } else {
    # The averaged share decreases, as lambda grows, from the share of observed cells (positive weight) to 0:
    # a root exists only for a ratio below that share (WH 2.0.0 stopped on the error of uniroot otherwise).
    # As in ebmcd (find_starting_lambda of R/ebmcd-fit.R), a ratio out of reach starts from the smallest
    # lambda of the search interval: the starting values of 2.0.0 are kept wherever it found them, and the
    # selection reaches the same optimum (dev/start-lambda/depart_ebmcd.R: REML within 4.4e-5 on
    # portfolio_LTC with 0 to 95 % of empty cells). The root may lie outside the default interval when weights
    # are far from the unit scale (extendInt widens it then); uniroot may also fail to bracket a root lying
    # just under the share of observed cells (21 % of observed cells for a ratio of 0.2), the same case
    if (!any(wt > 0)) stop_singular_system()
    lambda_min <- exp(wh_log_lambda_interval[[1]])
    if (mean(wt > 0) <= lambda_start_ratio) return(lambda_min)
    tryCatch(
      exp(stats::uniroot(\(x) {mean(wt / (wt + exp(x) * diag_P)) - lambda_start_ratio},
                         interval = wh_log_lambda_interval, extendInt = "downX")$root),
      error = function(e) lambda_min)
  }
}

# The penalty leaves free the polynomials of degree below q (their tensor products in 2D): unless the cells
# of positive weight determine them, W + lambda P is singular whatever lambda. The test of fit_pen_reg does
# not see it when that free direction is carried by the zero weight cells alone (weights on a single row of
# a 2D table): the weighted rows stay determined. In 1D the basis has full rank on any q distinct positions;
# in 2D its rank is read on an orthonormal basis of each dimension, restricted to the weighted cells.
# pos: logical vector or matrix of the cells of positive weight, n: dimensions, q: orders of the penalty
check_identifiable <- function(pos, n, q) {

  ok <- if (length(n) == 1) {
    sum(pos) >= q[[1]]
  } else {
    basis <- function(m, k) qr.Q(qr(outer(seq(- 1, 1, length.out = m), seq_len(k) - 1, "^")))
    B1 <- basis(n[[1]], q[[1]])
    B2 <- basis(n[[2]], q[[2]])
    cells <- which(c(pos)) - 1
    i <- cells %% n[[1]] + 1
    j <- cells %/% n[[1]] + 1
    M <- B1[i, rep(seq_len(q[[1]]), q[[2]]), drop = FALSE] * B2[j, rep(seq_len(q[[2]]), each = q[[1]]), drop = FALSE]
    nrow(M) >= ncol(M) && qr(M, tol = wh_rank_tol)$rank == ncol(M)
  }
  if (!ok) stop_singular_system("not_identified")
  invisible(NULL)
}

# Display----

print_fit_infos <- function(procedure, lambda, counter, metric_names, values, old_values = NULL,
                            valid_step = NULL, step_factor = NULL, final = FALSE, digits = 3) {

  if (final) {

    display_string <- paste0(
      procedure, " procedure completed in ", counter,
      " iterations, smoothing parameters: ",
      paste0(format(lambda, digits = digits), collapse = ", "))

  } else {

    display_string <- if (counter == 1) paste0("Starting ", procedure, " procedure\n") else ""
    display_string <- paste0(
      display_string, "Iteration ", counter, ", ",
      "smoothing parameters: ", paste0(format(lambda, digits = digits), collapse = ", "))
  }
  if (!is.null(valid_step)) display_string <- paste0(display_string, " (step-halving factor ", format(step_factor, digits = digits), ")")
  for (i in seq_along(metric_names)) {

    string_i <- if (counter == 1 || final) {

      paste0(if (final) "final" else "initial", " ", metric_names[[i]], ": ", format(values[[i]], digits = digits))

    } else {

      paste0(metric_names[[i]], ": ",
             format(old_values[[i]], digits = digits), " => ",
             format(values[[i]], digits = digits),
             if (is.null(valid_step)) "" else {if (valid_step) " (accepted)" else " (rejected)"})
    }
    display_string <- paste0(display_string, ", ", string_i)
  }
  display_string <- paste0(display_string, "\n")
  cat(display_string)
}

# Sparse matrix computation----

combine_lambda_P <- function(lambda, P) {

  if (length(lambda) == 1) return(lambda * P)
  lambda_P <- list(lambda[[1]] * P[[1]], lambda[[2]] * P[[2]])
  combine_P_compact(lambda_P)
}

combine_P_compact <- function(C) {

  p <- c(ncol(C[[1]]), ncol(C[[2]]))
  q <- c(nrow(C[[1]]) - 1, nrow(C[[2]]) - 1)

  q_total <- p[[1]] * q[[2]]
  C_out <- matrix(0, nrow = q_total + 1, ncol = p[[1]] * p[[2]])

  C_out[q_total + 1, ] <- c(C[[1]][q[[1]] + 1, 1:p[[1]]]) + rep(C[[2]][q[[2]] + 1,], each = p[[1]])

  for (k in seq_len(q[[1]])) {
    C_out[q_total - k + 1, ] <- c(rep(0, k), C[[1]][q[[1]] - k + 1, (k + 1):p[[1]]])
  }

  for (k in seq_len(q[[2]])) {
    C_out[q_total - k * p[[1]] + 1, ] <- rep(C[[2]][q[[2]] - k + 1,], each = p[[1]])
  }
  return(C_out)
}

get_y_new_compact <- function(y, lambda_P, R_22, n_tot, ind_fit) {

  y_aug <- numeric(prod(n_tot)); dim(y_aug) <- n_tot; y_aug[ind_fit] <- y
  y_aux <- get_prod_P_y_compact_cpp(y_aug, lambda_P)[- ind_fit]
  y_new <- - backsolve_compact_cpp(R_22, backsolve_compact_cpp(R_22, y_aux, transpose = TRUE))
  return(y_new)
}

# Tests----

banded_to_compact <- function(P, q) {

  p <- nrow(P)
  C <- matrix(0, q + 1, p)

  for (k in 0:q) {
    C[q + 1 - k, (k + 1):p] <- P[seq.int(1 + p * k, p ^ 2 - k, by = p + 1)]
  }
  return(C)
}

compact_to_tri <- function(C) {

  p <- ncol(C)
  q <- nrow(C) - 1
  R <- matrix(0, p, p)

  for (k in 0:q) {
    R[seq.int(1 + p * k, p ^ 2 - k, by = p + 1)] <- C[q + 1 - k, (k + 1):p]
  }
  return(R)
}

compact_to_sym <- function(C) {

  p <- ncol(C)
  q <- nrow(C) - 1
  R <- matrix(0, p, p)

  for (k in 0:q) {
    R[seq.int(1 + p * k, p ^ 2 - k, by = p + 1)] <- R[seq.int(1 + k, p ^ 2 - k * p, by = p + 1)] <- C[q + 1 - k, (k + 1):p]
  }
  return(R)
}
