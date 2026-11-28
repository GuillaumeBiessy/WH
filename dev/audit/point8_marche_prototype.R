# Audit point 8, prototype of the exact 1D extrapolation measured against a dense QR reference of the
# augmented least squares problem, before it replaces the extended system of predict.WH_1d.
#   1. does object$R (hence object$std_y_hat) match the weights object$wt? (QR of the observed problem)
#   2. extrapolated values: polynomial continuation of degree q - 1 from the boundary, state taken either as
#      the differences of y_hat (T'y_hat) or as G'z with G = R^-T T and z = R^-T tXWz (no difference of y_hat)
#   3. extrapolated standard errors: random walk of order q from the boundary in difference coordinates,
#      closed form a_t' C0 a_t + sum_j choose(j + q - 1, q - 1)^2 / lambda, against the iterated walk.
# Usage, from the package root: Rscript dev/audit/point8_marche_prototype.R
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("WH")
cat(R.version.string, "| WH", format(packageVersion("WH")), "loaded from the tree\n")

dense_R <- function(C) {
  q <- nrow(C) - 1; p <- ncol(C); R <- matrix(0, p, p)
  for (j in seq_len(p)) for (i in max(1, j - q):j) R[i, j] <- C[q + 1 + i - j, j]
  R
}
# coefficients of the backward differences of order 0..q-1 at the last position, on the last q positions
T_tail <- function(q) {
  Tm <- matrix(0, q, q)
  for (k in 0:(q - 1)) Tm[(q - k):q, k + 1] <- rev((-1)^(0:k) * choose(k, 0:k))
  Tm
}
# boundary state of the series (y, its weights wt and tXWz) at its last position: mean and covariance
boundary <- function(wt, tXWz, y_hat, lambda, q) {
  p <- length(wt)
  A <- ns$combine_lambda_P(lambda, ns$create_P_compact_cpp(p, q)); A[q + 1, ] <- A[q + 1, ] + wt
  C <- ns$cholesky_compact_lapack(A, inplace = FALSE)
  tail <- (p - q + 1):p
  Rt <- dense_R(C)[tail, tail]                       # bottom-right block of R, q x q
  G <- backsolve(Rt, T_tail(q), transpose = TRUE)    # tail rows of R^-T T, the other rows are zero
  z <- ns$backsolve_compact_cpp(C, tXWz, transpose = TRUE)
  list(C0 = crossprod(G), x_diff = drop(crossprod(T_tail(q), y_hat[tail])), x_Gz = drop(crossprod(G, z[tail])))
}
walk_closed <- function(x0, C0, q, lambda, m) {
  t <- seq_len(m)
  a <- sapply(seq_len(q), \(l) choose(t + l - 2, l - 1)); dim(a) <- c(m, q)
  innov <- cumsum(choose(t - 1 + q - 1, q - 1)^2) / lambda
  list(y = drop(a %*% x0), v = rowSums((a %*% C0) * a) + innov)
}
walk_iter <- function(C0, q, lambda, m) {
  U <- upper.tri(diag(q), diag = TRUE) * 1; one <- rep(1, q); out <- numeric(m); C <- C0
  for (t in seq_len(m)) { C <- U %*% C %*% t(U) + tcrossprod(one) / lambda; out[t] <- C[1, 1] }
  out
}
qr_ref <- function(wt, tXWz, lambda, q) {
  p <- length(wt)
  X <- rbind(diag(sqrt(wt)), sqrt(lambda) * diff(diag(p), differences = q))
  rhs <- c(ifelse(wt > 0, tXWz / sqrt(pmax(wt, 1e-300)), 0), rep(0, p - q))
  qrX <- qr(X, LAPACK = TRUE); Rq <- qr.R(qrX); o <- order(qrX$pivot)
  list(y = qr.coef(qrX, rhs), sd = sqrt(rowSums(backsolve(Rq, diag(p))^2))[o])
}
rel <- function(x, y) max(abs(x - y) / abs(y))

fits <- list(
  ml = \(q, lambda) if (is.na(lambda)) WH(portfolio_mort$d, portfolio_mort$ec, q = q, verbose = 0) else
    WH(portfolio_mort$d, portfolio_mort$ec, q = q, lambda = lambda, verbose = 0),
  reg = \(q, lambda) {
    y <- log(pmax(portfolio_mort$d, .5) / portfolio_mort$ec); wt <- portfolio_mort$d
    if (is.na(lambda)) WH(y = y, wt = wt, q = q, verbose = 0) else WH(y = y, wt = wt, q = q, lambda = lambda, verbose = 0)
  })
cfgs <- list(c(3, NA, 1000, 0), c(3, NA, 1000, 1), c(2, NA, 2000, 1), c(2, 1e3, 2000, 1), c(2, 1e3, 1000, 0),
             c(1, NA, 500, 1), c(4, NA, 300, 1))
for (kind in names(fits)) for (cfg in cfgs) {
  q <- cfg[[1]]; m <- cfg[[3]]; right <- cfg[[4]] == 1
  f <- fits[[kind]](q, cfg[[2]])
  n <- length(f$wt); wt <- unname(f$wt); tXWz <- unname(f$tXWz); y_hat <- unname(f$y_hat)
  obs_qr <- qr_ref(wt, tXWz, f$lambda, q)
  # extended reference
  wt_e <- if (right) c(wt, rep(0, m)) else c(rep(0, m), wt)
  b_e <- if (right) c(tXWz, rep(0, m)) else c(rep(0, m), tXWz)
  ext_qr <- qr_ref(wt_e, b_e, f$lambda, q)
  ext <- if (right) n + seq_len(m) else rev(seq_len(m))   # extrapolated rows, from the boundary outwards
  s <- if (right) identity else rev
  b <- boundary(s(wt), s(tXWz), s(y_hat), f$lambda, q)
  w_diff <- walk_closed(b$x_diff, b$C0, q, f$lambda, m)
  w_Gz <- walk_closed(b$x_Gz, b$C0, q, f$lambda, m)
  v_it <- walk_iter(b$C0, q, f$lambda, m)
  cat(sprintf(paste0("%-3s q=%d lambda %.3g %-5s m=%4d | observed: sd vs QR %.1e, y_hat vs QR %.1e, QR ext vs obs %.1e",
                     " | extrapolated vs QR: sd closed %.1e, sd iter %.1e, y (diff) %.1e, y (G'z) %.1e, diff vs G'z %.1e\n"),
              kind, q, f$lambda, if (right) "right" else "left", m,
              rel(unname(f$std_y_hat), obs_qr$sd), rel(y_hat, obs_qr$y),
              rel(ext_qr$y[if (right) seq_len(n) else m + seq_len(n)], obs_qr$y),
              rel(sqrt(w_diff$v), ext_qr$sd[ext]), rel(sqrt(v_it), ext_qr$sd[ext]),
              rel(w_diff$y, ext_qr$y[ext]), rel(w_Gz$y, ext_qr$y[ext]), rel(w_diff$y, w_Gz$y)))
}
