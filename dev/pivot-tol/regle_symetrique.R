# Candidate rules to make the refusal of a numerically singular system independent of the elimination order
# (audit finding of 2026-11-28: 200 zero weights refused at the end of a series, accepted at its start).
# For each system, solved WITHOUT any test: ratio of the Cholesky pivots (rule of the package, piv),
# and 1 / (A_kk Sigma_kk) from the selected inverse, over all rows (inv_all) or over the rows with a positive
# weight (inv_pos); all in units of p eps, a ratio below 1000 being refused. bound = min w_k / A_kk over the
# weighted rows, a lower bound of inv_pos that costs nothing. Errors against a dense QR reference.
#
# Usage, from the package root, on a copy installed in a private library, under the gate-lock-r lock:
#   R_LIBS=<private library> Rscript dev/pivot-tol/regle_symetrique.R > dev/pivot-tol/resultats/regle_symetrique-<date>.txt 2>&1
library(WH)
ns <- asNamespace("WH"); eps <- .Machine$double.eps
cat(R.version.string, "| WH", format(packageVersion("WH")), "\n")

system_of <- function(wt, lambda, q) {
  n <- if (is.null(dim(wt))) length(wt) else dim(wt)
  P <- ns$get_model_matrices(n, q)$P
  ns$combine_lambda_P(lambda, P)
}
# dense reference: QR on the augmented least squares problem, conditioning sqrt(cond(A))
dense_ref <- function(y, wt, lambda, q) {
  if (is.null(dim(wt))) {
    X <- rbind(diag(sqrt(wt)), sqrt(lambda) * diff(diag(length(wt)), differences = q))
  } else {
    n <- dim(wt)
    X <- rbind(diag(sqrt(c(wt))),
               sqrt(lambda[[1]]) * (diag(n[[2]]) %x% diff(diag(n[[1]]), differences = q[[1]])),
               sqrt(lambda[[2]]) * (diff(diag(n[[2]]), differences = q[[2]]) %x% diag(n[[1]])))
  }
  z <- c(sqrt(c(wt)) * ifelse(c(wt) == 0, 0, c(y)), rep(0, nrow(X) - length(wt)))
  qrX <- qr(X, LAPACK = TRUE)
  list(y = qr.coef(qrX, z), s2 = diag(chol2inv(qr.R(qrX))[order(qrX$pivot), order(qrX$pivot)]))
}
measure <- function(y, wt, lambda, q, ref = NULL, label = "") {
  lambda_P <- system_of(wt, lambda, q)
  diag_A <- lambda_P[nrow(lambda_P), ] + c(wt)
  tXWz <- ifelse(c(wt) == 0, 0, c(wt) * c(y))
  fit <- tryCatch(ns$fit_pen_reg(wt, tXWz, lambda_P, check_pivots = FALSE), error = function(e) NULL)
  p <- length(diag_A); pos <- c(wt) > 0
  if (is.null(fit)) { cat(sprintf("%-52s dpbtrf FAILED\n", label)); return(invisible(NULL)) }
  S <- ns$diag_V_compact_cpp(fit$R)
  r_piv <- fit$R[nrow(fit$R), ] ^ 2 / diag_A / (p * eps)
  r_inv <- 1 / (diag_A * S) / (p * eps)
  bound <- min((c(wt) / diag_A)[pos]) / (p * eps)
  out <- list(piv = min(r_piv), inv_all = min(r_inv), inv_pos = min(r_inv[pos]), bound = bound, bad_S = sum(!is.finite(S) | S <= 0))
  err <- ""
  if (!is.null(ref)) {
    e <- abs(c(fit$y_hat) - ref$y)
    sc <- max(abs(ref$y[pos]))
    err <- sprintf("| err obs %.1e", max(e[pos]) / sc)
    if (any(!pos)) err <- paste0(err, sprintf(", zero rows: rel %.1e, /std %.1e", max(e[!pos] / pmax(abs(ref$y[!pos]), sc)), max(e[!pos] / sqrt(ref$s2[!pos]))))
    out$err <- max(e[pos]) / sc
  }
  cat(sprintf("%-52s piv %8.3g  inv_all %8.3g  inv_pos %8.3g  bound %8.3g %s %s\n", label, out$piv, out$inv_all, out$inv_pos,
              out$bound, if (out$bad_S) paste("BAD_S", out$bad_S) else "", err))
  invisible(c(out, list(y_hat = fit$y_hat)))
}
verdicts <- function(m) if (is.null(m)) "all refused (dpbtrf)" else sprintf(
  "refused: pivots %s | inverse all rows %s | inverse weighted rows %s", m$piv < 1e3, m$inv_all < 1e3, m$inv_pos < 1e3)

cat("\n== A. mirrored 1D series, zero weights at the end / at the start (audit case 2), ratios in p eps, refusal under 1000\n")
set.seed(1); y0 <- cumsum(rnorm(300)) / 10
for (q in c(2, 3)) for (n0 in c(100, 150, 200, 250)) {
  wt <- c(rep(1, 300 - n0), rep(0, n0))
  ref_e <- dense_ref(y0, wt, 1e3, q); ref_s <- dense_ref(rev(y0), rev(wt), 1e3, q)
  cat(sprintf("   [instrument] QR reference, gap between the two orientations: %.1e (relative to max |y| observed)\n",
              max(abs(ref_e$y - rev(ref_s$y))[wt > 0]) / max(abs(ref_e$y[wt > 0]))))
  me <- measure(y0, wt, 1e3, q, ref_e, sprintf("q=%d, %d zero weights at the end", q, n0)); cat("     ", verdicts(me), "\n")
  ms <- measure(rev(y0), rev(wt), 1e3, q, ref_s, sprintf("q=%d, %d zero weights at the start", q, n0)); cat("     ", verdicts(ms), "\n")
  if (!is.null(me) && !is.null(ms)) cat(sprintf("      Cholesky gap between the two orientations: observed rows %.1e, zero rows %.1e (relative to |value|)\n",
    max((abs(me$y_hat - rev(ms$y_hat)) / max(abs(me$y_hat[wt > 0])))[wt > 0]), max((abs(me$y_hat - rev(ms$y_hat)) / abs(me$y_hat))[wt == 0])))
}

cat("\n== E. same series, weights 1e-15 in place of the zeros\n")
for (n0 in c(100, 200)) {
  wt <- c(rep(1, 300 - n0), rep(1e-15, n0))
  me <- measure(y0, wt, 1e3, 3, dense_ref(y0, wt, 1e3, 3), sprintf("q=3, %d weights 1e-15 at the end", n0)); cat("     ", verdicts(me), "\n")
  ms <- measure(rev(y0), rev(wt), 1e3, 3, dense_ref(rev(y0), rev(wt), 1e3, 3), sprintf("q=3, %d weights 1e-15 at the start", n0)); cat("     ", verdicts(ms), "\n")
}

cat("\n== B. calibration set of dev/pivot-tol (exact polynomial targets): err * ratio for each ratio\n")
for (q in c(2, 3)) for (p in c(30, 300, 3000)) for (k in c(1e-8, 1e-11, 1e-13)) {
  x <- seq_len(p); t <- x / p
  y <- if (q == 2) 1 + 2 * t else 1 + 2 * t - 1.5 * t ^ 2; w <- seq(5, 50, length.out = p)
  m <- measure(y, w * k, 1, q, label = sprintf("1D q=%d p=%4d wt x %g", q, p, k)); err <- max(abs(m$y_hat - y))
  cat(sprintf("      err %.2e | err * piv %.2f | err * inv %.2f\n", err, err * m$piv, err * m$inv_all))
}
for (dims in list(c(20, 10), c(60, 30), c(100, 40))) for (k in c(1e-8, 1e-11, 1e-13)) {
  y <- outer(1 + seq_len(dims[1]) / dims[1], 0.5 * seq_len(dims[2]) / dims[2], "+")
  w <- y * 0 + 20 * k
  m <- measure(y, w, c(1, 1), c(2, 2), label = sprintf("2D %dx%d wt x %g", dims[1], dims[2], k)); err <- max(abs(c(m$y_hat) - c(y)))
  cat(sprintf("      err %.2e | err * piv %.2f | err * inv %.2f\n", err, err * m$piv, err * m$inv_all))
  mt <- measure(t(y), t(w), c(1, 1), c(2, 2), label = "   transposed")
}

cat("\n== C. portfolio_mort regression q = 3, tail of zero weights at the end / at the start\n")
d <- portfolio_mort$d; ec <- portfolio_mort$ec; y1 <- log(d / ec)
lam <- suppressWarnings(WH(y = y1, wt = d, q = 3, verbose = 0))$lambda
for (m0 in c(100, 200, 400)) {
  yy <- c(y1, rep(0, m0)); ww <- c(d, rep(0, m0))
  r <- dense_ref(yy, ww, lam, 3)
  me <- measure(yy, ww, lam, 3, r, sprintf("tail of %d zero weights at the end", m0)); cat("     ", verdicts(me), "\n")
  ms <- measure(rev(yy), rev(ww), lam, 3, dense_ref(rev(yy), rev(ww), lam, 3), sprintf("tail of %d zero weights at the start", m0)); cat("     ", verdicts(ms), "\n")
}

cat("\n== D. tiny weights, zero weight rows closing or opening the elimination order (calibration section 4)\n")
for (k in c(1, 1e-10, 1e-13, 1e-15)) {
  x <- 1:50; y <- 1 + 0.1 * x; w <- c(seq(5, 50, length.out = 30), rep(0, 20))
  me <- measure(y, w * k, 1, 2, label = sprintf("1D 30 weighted then 20 zeros, wt x %g", k))
  cat(sprintf("      err %.1e | %s\n", max(abs(me$y_hat - y)), verdicts(me)))
  ms <- measure(rev(y), rev(w) * k, 1, 2, label = sprintf("1D 20 zeros then 30 weighted, wt x %g", k))
  cat(sprintf("      err %.1e | %s\n", max(abs(ms$y_hat - rev(y))), verdicts(ms)))
}
for (k in c(1, 1e-10, 1e-13, 1e-15)) {
  y <- outer(1 + seq_len(60) / 60, 0.5 * seq_len(30) / 30, "+")
  for (corner in c("last", "first")) for (tr in c(FALSE, TRUE)) {
    w <- y * 0 + 20; if (corner == "last") w[41:60, 21:30] <- 0 else w[1:20, 1:10] <- 0
    yy <- if (tr) t(y) else y; ww <- if (tr) t(w) else w
    m <- measure(yy, ww * k, c(1, 1), c(2, 2), label = sprintf("2D 60x30 empty %s corner%s, wt x %g", corner, if (tr) " (transposed)" else "", k))
    cat(sprintf("      err %.1e | %s\n", if (is.null(m)) NA else max(abs(c(m$y_hat) - c(yy))), verdicts(m)))
  }
}

cat("\n== F. large fixed lambda at unit weights, linear target, 1D p = 30 / 300 and 2D 30 x 15\n")
for (p in c(30, 300)) for (lam in c(1e10, 1e12, 1e13, 1e14)) {
  x <- seq_len(p); y <- 1 + 0.1 * x / p * 30
  m <- measure(y, rep(1, p), lam, 2, label = sprintf("1D p=%d unit weights lambda %g", p, lam))
  cat(sprintf("      err %.1e | %s\n", max(abs(m$y_hat - y)), verdicts(m)))
}
for (lam in c(1e10, 1e12, 1e13, 1e14)) {
  y <- outer(1 + seq_len(30) / 30, 0.5 * seq_len(15) / 15, "+")
  m <- measure(y, y * 0 + 1, c(lam, lam), c(2, 2), label = sprintf("2D 30x15 unit weights lambda %g", lam))
  cat(sprintf("      err %.1e | %s\n", max(abs(c(m$y_hat) - c(y))), verdicts(m)))
}

cat("\n== G. margins over every system solved by the 34 reference fits and by the test of 2D regression with last ages at zero weight\n")
rec <- new.env(); rec$piv <- Inf; rec$inv_all <- Inf; rec$inv_pos <- Inf; rec$bound <- Inf; rec$n <- 0; rec$n_trig <- 0
orig <- ns$fit_pen_reg
probe <- function(wt, tXWz, lambda_P, check_pivots = TRUE) {
  diag_A <- lambda_P[nrow(lambda_P), ] + c(wt)
  fit <- orig(wt, tXWz, lambda_P, check_pivots = check_pivots)
  if (check_pivots) {
    p <- length(diag_A); pos <- c(wt) > 0; S <- ns$diag_V_compact_cpp(fit$R)
    rec$piv <- min(rec$piv, fit$R[nrow(fit$R), ] ^ 2 / diag_A / (p * eps))
    rec$inv_all <- min(rec$inv_all, 1 / (diag_A * S) / (p * eps)); rec$inv_pos <- min(rec$inv_pos, (1 / (diag_A * S) / (p * eps))[pos])
    b <- min((c(wt) / diag_A)[pos]) / (p * eps); rec$bound <- min(rec$bound, b); rec$n <- rec$n + 1; rec$n_trig <- rec$n_trig + (b < 1e3)
  }
  fit
}
assignInNamespace("fit_pen_reg", probe, ns)
source("tests/testthat/helper-reference.R")
invisible(make_reference_fits())
cat(sprintf("34 reference fits: %d systems | smallest ratio: pivots %.3g, inverse all rows %.3g, inverse weighted rows %.3g | cheap bound %.3g, below 1000 on %d systems\n",
            rec$n, rec$piv, rec$inv_all, rec$inv_pos, rec$bound, rec$n_trig))
d2 <- portfolio_LTC$d; ec2 <- portfolio_LTC$ec
for (k in c(5, 10, 14)) {
  rec$piv <- rec$inv_all <- rec$inv_pos <- rec$bound <- Inf; rec$n <- rec$n_trig <- 0
  wt2 <- d2; wt2[(31 - k):30, ] <- 0
  f <- tryCatch(suppressWarnings(WH(y = log(pmax(d2, 1) / ec2), wt = wt2, verbose = 0)), error = function(e) conditionMessage(e))
  cat(sprintf("2D reg, last %d ages at zero weight: %s | %d systems, smallest ratio: pivots %.3g, inverse all %.3g, inverse weighted %.3g, bound below 1000 on %d\n",
              k, if (is.character(f)) f else paste("lambda", paste(format(f$lambda, digits = 3), collapse = ", "), "failed evals", f$convergence$outer$failed_evaluations),
              rec$n, rec$piv, rec$inv_all, rec$inv_pos, rec$n_trig))
}
assignInNamespace("fit_pen_reg", orig, ns)

cat("\n== H. cost: Cholesky against selected inverse (Takahashi), median of 20, milliseconds\n")
for (dims in list(c(15, 30), c(40, 100))) {
  w <- matrix(20, dims[1], dims[2]); lambda_P <- system_of(w, c(10, 100), c(2, 2))
  lambda_P[nrow(lambda_P), ] <- lambda_P[nrow(lambda_P), ] + c(w)
  R <- ns$cholesky_compact_lapack(lambda_P, inplace = FALSE); t_chol <- median(replicate(20, system.time(ns$cholesky_compact_lapack(lambda_P, inplace = FALSE))[["elapsed"]]))
  t_tak <- median(replicate(20, system.time(ns$diag_V_compact_cpp(R))[["elapsed"]]))
  cat(sprintf("2D %dx%d (band %d): Cholesky %.1f ms, selected inverse %.1f ms\n", dims[1], dims[2], nrow(lambda_P) - 1, 1e3 * t_chol, 1e3 * t_tak))
}
