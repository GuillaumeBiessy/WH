# Referee for audit point 8: standard error of a far 1D extrapolation against a dense QR reference on the
# augmented least squares problem (conditioning sqrt(cond(A))), for: vcov() (dense inverse of the Cholesky factor
# of the extended system), the rows computed one by one by predict() (same factor), and the random walk
# from the boundary in difference coordinates (observed system only).
library(WH)
ns <- asNamespace("WH")
cat(R.version.string, "| WH", format(packageVersion("WH")), "\n")

chol_dense <- function(wt, lambda, q) {
  A <- ns$combine_lambda_P(lambda, ns$create_P_compact_cpp(length(wt), q))
  A[q + 1, ] <- A[q + 1, ] + wt
  C <- ns$cholesky_compact_lapack(A, inplace = FALSE)
  p <- ncol(C); R <- matrix(0, p, p)
  for (j in seq_len(p)) for (i in max(1, j - q):j) R[i, j] <- C[q + 1 + i - j, j]
  R
}
boundary_cov <- function(R, q) {
  p <- ncol(R); Tm <- matrix(0, p, q)
  for (k in 0:(q - 1)) Tm[(p - k):p, k + 1] <- rev((-1)^(0:k) * choose(k, 0:k))
  G <- backsolve(R, Tm, transpose = TRUE)
  crossprod(G)
}
walk_var <- function(C, q, lambda, m) {
  U <- upper.tri(diag(q), diag = TRUE) * 1; one <- rep(1, q); out <- numeric(m)
  for (t in seq_len(m)) { C <- U %*% C %*% t(U) + tcrossprod(one) / lambda; out[t] <- C[1, 1] }
  out
}
rel <- function(x, y) max(abs(x - y) / y)
qr_sd <- function(wt, lambda, q) {
  p <- length(wt)
  X <- rbind(diag(sqrt(wt)), sqrt(lambda) * diff(diag(p), differences = q))
  qrX <- qr(X, LAPACK = TRUE); Rq <- qr.R(qrX); o <- order(qrX$pivot)
  sqrt(rowSums(backsolve(Rq, diag(p))^2))[o]
}
for (cfg in list(c(3, NA, 1000, 0), c(3, NA, 1000, 1), c(2, NA, 2000, 1), c(2, 1e3, 2000, 1), c(2, 1e3, 1000, 0))) {
  q <- cfg[[1]]; m <- cfg[[3]]; right <- cfg[[4]] == 1
  f <- if (is.na(cfg[[2]])) WH(portfolio_mort$d, portfolio_mort$ec, q = q, verbose = 0) else
    WH(portfolio_mort$d, portfolio_mort$ec, q = q, lambda = cfg[[2]], verbose = 0)
  n <- length(f$wt); nd <- if (right) 50:(94 + m) else (50 - m):94
  p <- predict(f, newdata = nd); ref_v <- sqrt(diag(vcov(p))); s_rows <- unname(p$std_y_pred)
  wt_ext <- if (right) c(unname(f$wt), rep(0, m)) else c(rep(0, m), unname(f$wt))
  ref_qr <- qr_sd(wt_ext, f$lambda, q)
  w <- if (right) unname(f$wt) else rev(unname(f$wt))
  s_walk <- sqrt(walk_var(boundary_cov(chol_dense(w, f$lambda, q), q), q, f$lambda, m))
  ext <- if (right) n + seq_len(m) else rev(seq_len(m)); obs <- if (right) seq_len(n) else m + seq_len(n)
  cat(sprintf("q=%d lambda %.3g %-5s m=%4d | gap to QR, extrapolated rows: vcov %.1e, rows (predict) %.1e, walk %.1e | observed rows: vcov %.1e\n",
              q, f$lambda, if (right) "right" else "left", m, rel(ref_v[ext], ref_qr[ext]), rel(s_rows[ext], ref_qr[ext]),
              rel(s_walk, ref_qr[ext]), rel(ref_v[obs], ref_qr[obs])))
}
