# Calibration of wh_pivot_tol (R/tools.R), the test that refuses a numerically singular penalized system
# in fit_pen_reg. Loads the package from this tree and solves every system WITHOUT the pivot test, then
# reads the Cholesky pivots: ratio = min_k R_kk^2 / A_kk, A = W + lambda P, reported in units of p eps.
# A ratio below 1e3 (wh_pivot_tol / eps) is refused by the package.
#
# Usage, from the package root, under the gate-lock-r lock:
#   Rscript dev/pivot-tol/calib_pivot.R > dev/pivot-tol/resultats/calib_pivot-<date>.txt 2>&1

pkgbuild::compile_dll(".", debug = FALSE, quiet = TRUE)
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = FALSE, quiet = TRUE, compile = FALSE))
ns <- asNamespace("WH"); eps <- .Machine$double.eps
cat(R.version.string, "| BLAS", extSoftVersion()[["BLAS"]], "| LAPACK", La_library(), "\n")
cat("threshold: ratio < ", get("wh_pivot_tol", ns) / eps, " p eps\n\n", sep = "")

rec <- new.env()
fit_pen_reg_orig <- get("fit_pen_reg", ns)
probe <- function(wt, tXWz, lambda_P, check_pivots = TRUE) {
  diag_A <- lambda_P[nrow(lambda_P), ] + wt
  fit <- fit_pen_reg_orig(wt, tXWz, lambda_P, check_pivots = FALSE)
  r <- fit$R[nrow(fit$R), ] ^ 2 / diag_A / (length(diag_A) * eps)
  pos <- c(wt) > 0
  rec$all <- min(r); rec$pos <- min(r[pos]); rec$p <- length(diag_A)
  fit
}
assignInNamespace("fit_pen_reg", probe, ns)
verdict <- function() sprintf("ratio all rows %.3g, weighted rows %.3g | refused: all rows %s, weighted rows %s",
  rec$all, rec$pos, rec$all < 1e3, rec$pos < 1e3)

cat("== 1. error against ratio: err * ratio (in p eps) stays below ~2 (exact polynomial targets, fixed lambda)\n")
for (q in c(2, 3)) for (p in c(30, 300, 3000)) for (k in c(1e-8, 1e-11, 1e-13)) {
  x <- seq_len(p); t <- x / p
  y <- setNames(if (q == 2) 1 + 2 * t else 1 + 2 * t - 1.5 * t ^ 2, x); w <- setNames(seq(5, 50, length.out = p), x)
  f <- WH(y = y, wt = w * k, q = q, lambda = 1, verbose = 0); err <- max(abs(f$y_hat - y))
  cat(sprintf("1D q=%d p=%4d wt x %g | err %.2e | ratio %.3g | err * ratio %.2f\n", q, p, k, err, rec$all, err * rec$all))
}
for (dims in list(c(20, 10), c(60, 30), c(100, 40))) for (k in c(1e-8, 1e-11, 1e-13)) {
  y <- outer(1 + seq_len(dims[1]) / dims[1], 0.5 * seq_len(dims[2]) / dims[2], "+")
  dimnames(y) <- list(seq_len(dims[1]), seq_len(dims[2]))
  f <- WH(y = y, wt = y * 0 + 20 * k, lambda = c(1, 1), verbose = 0); err <- max(abs(f$y_hat - y))
  cat(sprintf("2D %dx%d wt x %g | err %.2e | ratio %.3g | err * ratio %.2f\n", dims[1], dims[2], k, err, rec$all, err * rec$all))
}

cat("\n== 2. ratio to the largest diagonal entry instead: weights over 10 decades, well conditioned\n")
for (lam in c(1e-3, 1)) {
  x <- seq_len(300); y <- setNames(sin(x / 5), x); w <- setNames(10 ^ seq(- 5, 5, length.out = 300), x)
  f <- WH(y = y, wt = w, lambda = lam, verbose = 0)
  A <- diag(w) + lam * crossprod(diff(diag(300), differences = 2))
  R <- chol(A); rmax <- min(diag(R) ^ 2) / max(diag(A)) / (300 * eps)
  cat(sprintf("lambda %g | own diagonal %.3g p eps, largest diagonal %.3g p eps | err vs dense %.1e\n",
    lam, rec$all, rmax, max(abs(f$y_hat - solve(A, w * y)))))
}

cat("\n== 3. zero weight rows: accurate systems with small pivots there\n")
d <- portfolio_mort$d; ec <- portfolio_mort$ec
for (m in c(50, 200)) {
  fit <- WH(d, ec, q = 3, verbose = 0); pr <- predict(fit, newdata = (50 - m):(94 + m))
  cat(sprintf("predict q=3, %d positions each side | max|y_pred - y_hat| observed %.1e | %s\n",
    m, max(abs(pr$y_pred[names(fit$y_hat)] - fit$y_hat)), verdict()))
}
y1 <- log(d / ec); lam <- WH(y = y1, wt = d, q = 3, verbose = 0)$lambda
base <- WH(y = y1, wt = d, q = 3, lambda = lam, verbose = 0)
for (m in c(100, 200)) {
  x <- 50:(94 + m); f <- WH(y = setNames(c(y1, rep(0, m)), x), wt = setNames(c(d, rep(0, m)), x), q = 3, lambda = lam, verbose = 0)
  cat(sprintf("regression q=3, tail of %d zero weights | max|y_hat - fit without tail| %.1e | %s\n",
    m, max(abs(f$y_hat[names(base$y_hat)] - base$y_hat)), verdict()))
}

cat("\n== 4. tiny weights with zero weight rows closing the elimination order: which rule sees it?\n")
for (k in c(1, 1e-10, 1e-15)) {
  x <- 1:50; y <- setNames(1 + 0.1 * x, x); w <- setNames(c(seq(5, 50, length.out = 30), rep(0, 20)), x)
  f <- WH(y = y, wt = w * k, lambda = 1, verbose = 0)
  cat(sprintf("1D, 30 weighted then 20 zero weights, wt x %g | err %.1e | %s\n", k, max(abs(f$y_hat - y)), verdict()))
}
for (k in c(1, 1e-10, 1e-15)) {
  y <- outer(1 + seq_len(60) / 60, 0.5 * seq_len(30) / 30, "+"); dimnames(y) <- list(1:60, 1:30)
  w <- y * 0 + 20; w[41:60, 21:30] <- 0
  f <- WH(y = y, wt = w * k, lambda = c(1, 1), verbose = 0)
  cat(sprintf("2D 60x30, empty corner 41:60 x 21:30, wt x %g | err %.1e | %s\n", k, max(abs(f$y_hat - y)), verdict()))
}
