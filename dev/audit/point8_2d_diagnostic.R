# Audit point 8, 2D side: where does predict.WH_2d lose accuracy far from the data?
# Measure only, dense algebra allowed here. Reference: QR of X_2 (LINPACK), as in point8_2d_conditionnel.R.
# Each step of the band path is isolated against that reference:
#   rhs   : b = P_21 y_obs, assembled band product (package) or factored X_2'(X_1 y_obs) (differences)
#   solve : band Cholesky of the assembled P_22 (package), dense Cholesky, R of the dense QR of X_2 (SNE)
#   refine: iterative refinement of the band Cholesky solution, residual X_2'(X_1 y_obs + X_2 x) in factored form
#   var   : diag(P_22^-1) and diag(M V_11 M'), from the band Cholesky
#   QR R  : the R of the dense QR of X_2, put in compact storage and fed to the package kernels (mean, variance)
# Measured on dev at e6e333d, before the band QR that replaced the Cholesky (it calls submatrix_compact_cpp and
# the four-argument diag_V_pred_compact_cpp, removed or changed by that fix): run it on a checkout of e6e333d.
# Output: dev/audit/resultats/point8_2d_diagnostic-2026-11-28.txt
# Usage, from the package root: Rscript dev/audit/point8_2d_diagnostic.R
pkgload::load_all(".", quiet = TRUE)
cat(R.version.string, "| La_library", basename(La_library()), "\n")

rel <- function(x, y) max(abs(x - y) / abs(y))
e <- function(x) sprintf("%.1e", x)

diag_case <- function(f, ex) {
  n1 <- nrow(f$wt); n2 <- ncol(f$wt); q <- f$q; lambda <- f$lambda
  N1 <- n1 + ex[[1]]; N2 <- n2 + ex[[2]]
  D1 <- diff(diag(N1), differences = q[[1]]); D2 <- diff(diag(N2), differences = q[[2]])
  X <- rbind(sqrt(lambda[[1]]) * kronecker(diag(N2), D1), sqrt(lambda[[2]]) * kronecker(D2, diag(N1)))
  obs <- c(matrix(seq_len(N1 * N2), N1)[1:n1, 1:n2]); new <- setdiff(seq_len(N1 * N2), obs)
  X1 <- X[, obs]; X2 <- X[, new]; y <- c(f$y_hat)
  # reference
  qr2 <- qr(X2); Rq <- qr.R(qr2); o <- order(qr2$pivot)
  x_ref <- - qr.coef(qr2, X1 %*% y)[, 1]
  M_ref <- qr.coef(qr2, X1)
  K <- backsolve(Rq, diag(ncol(X2)))[o, , drop = FALSE]
  V11 <- vcov(f)
  v_inv_ref <- rowSums(K^2); v_M_ref <- rowSums((M_ref %*% V11) * M_ref)
  # package band path
  P <- mapply(create_P_compact_cpp, c(N1, N2), q, SIMPLIFY = FALSE)
  lambda_P <- list(lambda[[1]] * P[[1]], lambda[[2]] * P[[2]])
  R_22 <- submatrix_compact_cpp(combine_P_compact(lambda_P), obs) |> cholesky_or_singular()
  y_aug <- numeric(N1 * N2); dim(y_aug) <- c(N1, N2); y_aug[obs] <- y
  b_band <- get_prod_P_y_compact_cpp(y_aug, lambda_P)[new]
  b_fact <- drop(crossprod(X2, X1 %*% y))
  solve_band <- function(b) backsolve_compact_cpp(R_22, backsolve_compact_cpp(R_22, b, transpose = TRUE))
  # factored residual of the normal equations at x: X_2'(X_1 y + X_2 x), by differences of the full table
  resid_fact <- function(x) {
    z <- numeric(N1 * N2); z[obs] <- y; z[new] <- x; Z <- matrix(z, N1)
    A1 <- lambda[[1]] * crossprod(D1, D1 %*% Z); A2 <- lambda[[2]] * Z %*% crossprod(D2) # D2' D2 applied on columns
    c(A1 + A2)[new]
  }
  x_pkg <- - solve_band(b_band); x_bf <- - solve_band(b_fact)
  P22 <- crossprod(X2); x_dchol <- - drop(chol2inv(chol(P22)) %*% b_fact)
  x_sne <- - drop(backsolve(Rq, backsolve(Rq, b_fact[qr2$pivot], transpose = TRUE)))[o]
  x_r <- x_pkg; ref_err <- character(0)
  for (k in 1:3) { x_r <- x_r - solve_band(resid_fact(x_r)); ref_err[k] <- e(rel(x_r, x_ref)) }
  # variance pieces from the band Cholesky
  v_inv_chol <- diag_V_compact_cpp(R_22)
  v_M_chol <- diag_V_pred_compact_cpp(f$R, lambda_P, R_22, obs)
  # the R of the dense QR of X_2, positive diagonal, in the compact layout of R_22: through the package kernels
  stopifnot(all(qr2$pivot == seq_along(qr2$pivot)))
  Rs <- Rq * sign(diag(Rq)); bw <- nrow(R_22) - 1
  R_qr <- banded_to_compact(Rs, bw)
  out_band <- max(abs(Rs[row(Rs) < col(Rs) - bw]))
  x_qr_band <- - backsolve_compact_cpp(R_qr, backsolve_compact_cpp(R_qr, b_band, transpose = TRUE))
  x_qr_fact <- - backsolve_compact_cpp(R_qr, backsolve_compact_cpp(R_qr, b_fact, transpose = TRUE))
  x_qr_csne <- x_qr_band - backsolve_compact_cpp(R_qr, backsolve_compact_cpp(R_qr, resid_fact(x_qr_band), transpose = TRUE))
  v_inv_qr <- diag_V_compact_cpp(R_qr); v_M_qr <- diag_V_pred_compact_cpp(f$R, lambda_P, R_qr, obs)
  ev <- eigen(P22, symmetric = TRUE, only.values = TRUE)$values
  cat(sprintf(paste0("q=%s +%d rows +%d cols, m=%d, cond(P22) %.1e, cond(P22) eps %.1e\n",
                     "  mean  : package %s | band chol, factored rhs %s | dense chol %s | QR R, SNE %s | refined 1/2/3 %s\n",
                     "  var   : diag P22^-1 chol %s | diag M V11 M' chol %s | total sd chol %s\n"),
              paste(q, collapse = ","), ex[[1]], ex[[2]], length(new), max(ev) / min(ev), max(ev) / min(ev) * .Machine$double.eps,
              e(rel(x_pkg, x_ref)), e(rel(x_bf, x_ref)), e(rel(x_dchol, x_ref)), e(rel(x_sne, x_ref)), paste(ref_err, collapse = " / "),
              e(rel(v_inv_chol, v_inv_ref)), e(rel(v_M_chol, v_M_ref)),
              e(rel(sqrt(v_inv_chol + v_M_chol), sqrt(v_inv_ref + v_M_ref)))))
  cat(sprintf(paste0("  QR R  : outside band %.1e | mean assembled rhs %s, factored rhs %s, one correction %s |",
                     " diag P22^-1 %s | diag M V11 M' (%s branch) %s | total sd %s\n"),
              out_band, e(rel(x_qr_band, x_ref)), e(rel(x_qr_fact, x_ref)), e(rel(x_qr_csne, x_ref)),
              e(rel(v_inv_qr, v_inv_ref)), if (length(new) <= length(obs)) "m <= p" else "m > p", e(rel(v_M_qr, v_M_ref)),
              e(rel(sqrt(v_inv_qr + v_M_qr), sqrt(v_inv_ref + v_M_ref)))))
}

d <- portfolio_LTC$d; ec <- portfolio_LTC$ec
fits <- list(selected = WH(d, ec, verbose = 0), q3 = WH(d, ec, q = c(3, 3), verbose = 0))
for (nm in names(fits)) for (ex in list(c(40, 0), c(0, 10), c(0, 15), c(0, 30), c(25, 15))) { cat(nm, ""); diag_case(fits[[nm]], ex) }
