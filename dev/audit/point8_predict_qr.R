# Audit point 8, before / after measure of predict.WH_1d and vcov() of a predicted 1D object against a dense
# QR reference of the augmented least squares problem (values, standard errors, full covariance), plus the
# time of predict() far from the data. Each gap is given against two references, the QR of LINPACK
# (dqrdc2) / the pivoted QR of LAPACK (dgeqp3); their gap to each other ends the line.
# Usage, from the package root:
#   Rscript dev/audit/point8_predict_qr.R tree        # WH loaded from this tree (pkgload::load_all)
#   Rscript dev/audit/point8_predict_qr.R installed   # WH of the library in use (2.0.0 of the user library)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[[1]] == "installed") library(WH) else pkgload::load_all(".", quiet = TRUE)
cat(R.version.string, "| WH", format(packageVersion("WH")), "from", if (length(args)) args[[1]] else "tree", "\n")

qr_ref <- function(wt, tXWz, lambda, q, lapack) {
  p <- length(wt)
  X <- rbind(diag(sqrt(wt)), sqrt(lambda) * diff(diag(p), differences = q))
  rhs <- c(ifelse(wt > 0, tXWz / sqrt(pmax(wt, 1e-300)), 0), rep(0, p - q))
  qrX <- qr(X, LAPACK = lapack); Rq <- qr.R(qrX); o <- order(qrX$pivot)
  K <- backsolve(Rq, diag(p))[o, , drop = FALSE]
  list(y = qr.coef(qrX, rhs), V = tcrossprod(K), sd = sqrt(rowSums(K^2)))
}
rel <- function(x, y) max(abs(x - y) / abs(y))
e <- function(x) sprintf("%.1e", x)
y_reg <- log(pmax(portfolio_mort$d, .5) / portfolio_mort$ec)

# kind, q, lambda (NA = selected), positions added on the left, on the right
cfgs <- list(list("ml", 3, NA, 1000, 0), list("ml", 3, NA, 0, 1000), list("ml", 2, NA, 0, 2000),
             list("ml", 2, 1e3, 0, 2000), list("ml", 2, 1e3, 1000, 0), list("reg", 3, NA, 1000, 1000),
             list("ml", 3, NA, 300, 300), list("ml", 1, NA, 300, 300), list("reg", 2, 1e3, 1500, 1500))
for (cfg in cfgs) {
  kind <- cfg[[1]]; q <- cfg[[2]]; lam <- cfg[[3]]; mL <- cfg[[4]]; mR <- cfg[[5]]
  f <- switch(kind,
    ml = if (is.na(lam)) WH(portfolio_mort$d, portfolio_mort$ec, q = q, verbose = 0) else
      WH(portfolio_mort$d, portfolio_mort$ec, q = q, lambda = lam, verbose = 0),
    reg = if (is.na(lam)) WH(y = y_reg, wt = portfolio_mort$d, q = q, verbose = 0) else
      WH(y = y_reg, wt = portfolio_mort$d, q = q, lambda = lam, verbose = 0))
  n <- length(f$wt); pos <- as.numeric(names(f$wt))
  nd <- (pos[[1]] - mL):(pos[[n]] + mR)
  p <- tryCatch(predict(f, newdata = nd), error = function(e) e)
  if (inherits(p, "error")) {
    cat(sprintf("%-3s q=%d lambda %.3g left %4d right %4d | predict() fails: %s\n", kind, q, f$lambda, mL, mR,
                conditionMessage(p)))
    next
  }
  wt_e <- c(rep(0, mL), unname(f$wt), rep(0, mR)); b_e <- c(rep(0, mL), unname(f$tXWz), rep(0, mR))
  refs <- list(LINPACK = qr_ref(wt_e, b_e, f$lambda, q, FALSE), LAPACK = qr_ref(wt_e, b_e, f$lambda, q, TRUE))
  two <- function(fun) paste(vapply(refs, fun, ""), collapse = " / ")
  obs <- mL + seq_len(n); ext <- setdiff(seq_along(nd), obs); cr <- list(seq_len(mL), mL + n + seq_len(mR))
  V <- tryCatch(vcov(p), error = function(e) NULL)
  # the QR reference of the observed rows is the fit itself (same weights): y_pred is compared with y_hat
  cat(sprintf(paste0("%-3s q=%d lambda %.3g left %4d right %4d | extrapolated vs QR: y %s, sd %s |",
                     " observed: y_pred vs y_hat %.1e, sd %s | vcov (max |dV| / max V) %s, cross block %s,",
                     " diag(vcov) vs sd^2 %s | QRs between them: y %.1e, sd %.1e\n"),
              kind, q, f$lambda, mL, mR,
              two(function(r) e(rel(unname(p$y_pred[ext]), r$y[ext]))),
              two(function(r) e(rel(unname(p$std_y_pred[ext]), r$sd[ext]))),
              rel(unname(p$y_pred[obs]), unname(f$y_hat)),
              two(function(r) e(rel(unname(p$std_y_pred[obs]), r$sd[obs]))),
              if (is.null(V)) "fails" else two(function(r) e(max(abs(V - r$V)) / max(r$V))),
              if (is.null(V) || mL == 0 || mR == 0) "-" else
                two(function(r) e(max(abs(V[cr[[1]], cr[[2]]] - r$V[cr[[1]], cr[[2]]])) / max(abs(r$V[cr[[1]], cr[[2]]])))),
              if (is.null(V)) "-" else e(rel(diag(V), unname(p$std_y_pred)^2)),
              rel(refs$LINPACK$y[ext], refs$LAPACK$y[ext]), rel(refs$LINPACK$sd[ext], refs$LAPACK$sd[ext])))
}

# time of predict() alone, median of 5 calls (q = 2 and 3, selected lambda)
for (q in 2:3) {
  f <- WH(portfolio_mort$d, portfolio_mort$ec, q = q, verbose = 0)
  for (m in c(1000, 8000, 50000)) {
    nd <- 50:(94 + m)
    t <- replicate(5, { t0 <- proc.time()[["elapsed"]]; r <<- tryCatch(predict(f, newdata = nd), error = function(e) e)
                        proc.time()[["elapsed"]] - t0 })
    cat(sprintf("time predict() q=%d, %5d positions on the right: %.3f s%s\n", q, m, median(t),
                if (inherits(r, "error")) " (fails)" else ""))
  }
}
