# Audit point 8, 2D side: does predict.WH_2d lose accuracy far from the data, as the 1D extended system did?
# Measure only. In 2D the prediction keeps the observed fit and extrapolates conditionally on it (unlike 1D,
# the joint fit of the extended table would move the observed cells: a new row is penalized across the
# columns). Reference, dense, in base R: with X = [lambda_1^1/2 (I ⊗ D_1) ; lambda_2^1/2 (D_2 ⊗ I)] the
# penalty of the extended table (column-major cells), X_1 / X_2 its observed / new columns,
#   mean     y_new = - argmin || X_1 y_obs + X_2 y_new ||  = - qr.coef(qr(X_2), X_1 y_obs)
#   variance M V_11 M' + (X_2' X_2)^-1, M = qr.coef(qr(X_2), X_1), V_11 = vcov() of the fit,
# by the QR of LINPACK (dqrdc2) / of LAPACK (dgeqp3); their gap to each other ends the line.
# Usage, from the package root: Rscript dev/audit/point8_2d_conditionnel.R [tree | installed]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[[1]] == "installed") library(WH) else pkgload::load_all(".", quiet = TRUE)
cat(R.version.string, "| WH", format(packageVersion("WH")), "from", if (length(args)) args[[1]] else "tree", "\n")

cond_ref <- function(f, N1, N2, lapack) {
  n1 <- nrow(f$wt); n2 <- ncol(f$wt); q <- f$q; lambda <- f$lambda
  X <- rbind(sqrt(lambda[[1]]) * kronecker(diag(N2), diff(diag(N1), differences = q[[1]])),
             sqrt(lambda[[2]]) * kronecker(diff(diag(N2), differences = q[[2]]), diag(N1)))
  obs <- c(matrix(seq_len(N1 * N2), N1)[1:n1, 1:n2])
  qr2 <- qr(X[, - obs], LAPACK = lapack); o <- order(qr2$pivot)
  M <- qr.coef(qr2, X[, obs])
  K <- backsolve(qr.R(qr2), diag(nrow(M)))[o, , drop = FALSE]
  V11 <- vcov(f)
  list(obs = obs, y = - drop(M %*% c(f$y_hat)), sd = sqrt(rowSums((M %*% V11) * M) + rowSums(K^2)))
}
rel <- function(x, y) max(abs(x - y) / abs(y))
e <- function(x) sprintf("%.1e", x)

d <- portfolio_LTC$d; ec <- portfolio_LTC$ec
cat("table", paste(dim(d), collapse = " x "), "\n")
fits <- list(selected = WH(d, ec, verbose = 0), fixed = WH(d, ec, lambda = c(1e1, 1e2), verbose = 0),
             q3 = WH(d, ec, q = c(3, 3), verbose = 0))
# rows added below / columns added on the right
exts <- list(c(10, 5), c(40, 0), c(0, 30), c(25, 15))
for (nm in names(fits)) for (ex in exts) {
  f <- fits[[nm]]
  a <- as.numeric(rownames(f$wt)); b <- as.numeric(colnames(f$wt)); n1 <- length(a); n2 <- length(b)
  nd <- list(a[[1]]:(a[[n1]] + ex[[1]]), b[[1]]:(b[[n2]] + ex[[2]]))
  t0 <- proc.time()[["elapsed"]]
  p <- tryCatch(predict(f, newdata = nd), error = function(e) e)
  t_pred <- proc.time()[["elapsed"]] - t0
  if (inherits(p, "error")) { cat(nm, "ext", ex, "predict() fails:", conditionMessage(p), "\n"); next }
  N1 <- n1 + ex[[1]]; N2 <- n2 + ex[[2]]
  refs <- list(LINPACK = cond_ref(f, N1, N2, FALSE), LAPACK = cond_ref(f, N1, N2, TRUE))
  new <- setdiff(seq_len(N1 * N2), refs[[1]]$obs)
  two <- function(fun) paste(vapply(refs, fun, ""), collapse = " / ")
  cat(sprintf(paste0("%-8s q=%s lambda %s +%d rows +%d cols (%d new cells) | new cells vs reference: y %s, sd %s |",
                     " observed: y vs y_hat %.1e, sd vs std_y_hat %.1e | references between them: y %.1e, sd %.1e | predict %.2f s\n"),
              nm, paste(f$q, collapse = ","), paste(signif(f$lambda, 3), collapse = ","), ex[[1]], ex[[2]], length(new),
              two(function(r) e(rel(c(p$y_pred)[new], r$y))), two(function(r) e(rel(c(p$std_y_pred)[new], r$sd))),
              rel(c(p$y_pred)[refs[[1]]$obs], c(f$y_hat)), rel(c(p$std_y_pred)[refs[[1]]$obs], c(f$std_y_hat)),
              rel(refs$LINPACK$y, refs$LAPACK$y), rel(refs$LINPACK$sd, refs$LAPACK$sd), t_pred))
}
