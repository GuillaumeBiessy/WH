# Audit point 8: standard error of a far 1D extrapolation. The selected inverse (Takahashi recursion,
# diag_V_compact_cpp) loses accuracy over a long run of zero weights (relative gap to vcov() up to 1e-4 at q = 3);
# candidate: Sigma_ii = |R^-T e_i|^2 row by row (diag_V_rows_compact_cpp), on the extrapolated rows only or on
# every row. Accuracy against vcov() (dense inverse of the same Cholesky factor, the computation of the 2.0.0),
# and time per call against the selected inverse over the whole system.
#
# Usage, from the package root, on a copy that has diag_V_rows_compact_cpp, installed in a private library,
# under the gate-lock-r lock:
#   R_LIBS=<private library> Rscript dev/audit/point8_lignes.R > dev/audit/resultats/point8_lignes-<date>.txt 2>&1
library(WH)
ns <- asNamespace("WH")
cat(R.version.string, "| WH", format(packageVersion("WH")), "\n")
stopifnot(exists("diag_V_rows_compact_cpp", ns))

per_call_ms <- function(f) {
  batch <- function() {
    n <- 0L; t0 <- proc.time()[["elapsed"]]
    repeat { f(); n <- n + 1L; el <- proc.time()[["elapsed"]] - t0; if (el >= 0.5) break }
    1e3 * el / n
  }
  median(replicate(3, batch()))
}
data <- as.numeric(names(portfolio_mort$d))
ext_rows <- function(newdata) {
  g <- ns$get_pred_grid(data, newdata)
  setdiff(g$keep, g$ind_fit)
}
rel <- function(x, y) if (length(x)) max(abs(x - y) / y) else NA

cat("\n== accuracy: max relative gap of std_y_pred to sqrt(diag(vcov())), extrapolated rows | observed rows\n")
for (cfg in list(c(2, 1e3), c(3, 1e3), c(3, NA))) {
  q <- cfg[[1]]
  f <- if (is.na(cfg[[2]])) WH(portfolio_mort$d, portfolio_mort$ec, q = q, verbose = 0) else
    WH(portfolio_mort$d, portfolio_mort$ec, q = q, lambda = cfg[[2]], verbose = 0)
  cat(sprintf("-- q = %d, lambda %s %.4g\n", q, if (is.na(cfg[[2]])) "selected" else "fixed", f$lambda))
  for (nd in list(left = -1000:94, left2 = -2000:94, right = 50:1094, both = -1000:1100)) {
    p <- tryCatch(predict(f, newdata = nd), error = function(e) conditionMessage(e))
    if (is.character(p)) {
      cat(sprintf("q=%d %-13s predict() error: %s\n", q, paste0(range(nd), collapse = ":"), p)); next
    }
    R <- p$R_pred; keep <- p$ind_keep
    ref <- sqrt(diag(vcov(p)))
    ext <- ext_rows(nd); obs <- setdiff(keep, ext)
    s_tak <- sqrt(ns$diag_V_compact_cpp(R))
    s_rows <- s_tak; s_rows[ext] <- sqrt(ns$diag_V_rows_compact_cpp(R, ext))
    s_all <- sqrt(ns$diag_V_rows_compact_cpp(R, seq_len(ncol(R))))
    k_ext <- match(ext, keep); k_obs <- match(obs, keep)
    cat(sprintf("q=%d %-13s p=%4d m=%4d | selected inverse %.1e | %.1e || rows on extrapolated %.1e | %.1e || rows everywhere %.1e | %.1e\n",
                q, paste0(range(nd), collapse = ":"), ncol(R), length(ext),
                rel(s_tak[ext], ref[k_ext]), rel(s_tak[obs], ref[k_obs]),
                rel(s_rows[ext], ref[k_ext]), rel(s_rows[obs], ref[k_obs]),
                rel(s_all[ext], ref[k_ext]), rel(s_all[obs], ref[k_obs])))
  }
}

cat("\n== time per call, ms: selected inverse on all p rows against rows by forward substitution on the m extrapolated rows\n")
cat("   (gap = max relative gap of the selected inverse to the rows by forward substitution, extrapolated rows)\n")
for (q in c(3, 2)) {
  f <- WH(portfolio_mort$d, portfolio_mort$ec, q = q, lambda = 1e3, verbose = 0)
  for (nd in list(-500:94, -1000:94, -2000:94, -4000:94, -8000:94, 50:1094, 50:2094)) {
    p <- tryCatch(predict(f, newdata = nd), error = function(e) conditionMessage(e))
    if (is.character(p)) { cat(sprintf("q=%d newdata %-11s predict() error: %s\n", q, paste0(range(nd), collapse = ":"), p)); next }
    R <- p$R_pred; ext <- ext_rows(nd)
    t_tak <- per_call_ms(function() ns$diag_V_compact_cpp(R))
    t_rows <- per_call_ms(function() ns$diag_V_rows_compact_cpp(R, p$ind_keep))
    t_pred <- per_call_ms(function() predict(f, newdata = nd))
    gap <- rel(sqrt(ns$diag_V_compact_cpp(R)[ext]), sqrt(ns$diag_V_rows_compact_cpp(R, ext)))
    cat(sprintf("q=%d newdata %-11s p=%5d m=%5d | selected inverse %7.2f ms | rows on returned rows %8.2f ms | whole predict() of the installed copy %7.2f ms | gap %.1e\n",
                q, paste0(range(nd), collapse = ":"), ncol(R), length(ext), t_tak, t_rows, t_pred, gap))
  }
}
