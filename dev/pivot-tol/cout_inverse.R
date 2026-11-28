# Cost of the selected inverse (Takahashi, diag_V_compact_cpp) against the Cholesky factorisation it would follow,
# for an order-independent refusal rule of a numerically singular system (audit point 2): the rule "inverse on all
# rows" pays one selected inverse per penalised system solved as soon as some weights are zero, the rule "inverse
# on the weighted rows" only when the free bound min w_k / A_kk falls under the threshold.
# Section H of regle_symetrique.R, run on its own with a timer that resolves milliseconds (system.time() on
# Windows ticks at ~15 ms): each operation is repeated until 0.5 s has elapsed, median of 5 such batches.
#
# Usage, from the package root, on a copy installed in a private library, under the gate-lock-r lock:
#   R_LIBS=<private library> Rscript dev/pivot-tol/cout_inverse.R > dev/pivot-tol/resultats/cout_inverse-<date>.txt 2>&1
library(WH)
ns <- asNamespace("WH")
cat(R.version.string, "| WH", format(packageVersion("WH")), "\n")

per_call_ms <- function(f) {
  batch <- function() {
    n <- 0L; t0 <- proc.time()[["elapsed"]]
    repeat { f(); n <- n + 1L; el <- proc.time()[["elapsed"]] - t0; if (el >= 0.5) break }
    1e3 * el / n
  }
  median(replicate(5, batch()))
}
system_A <- function(wt, lambda, q) {
  n <- if (is.null(dim(wt))) length(wt) else dim(wt)
  A <- ns$combine_lambda_P(lambda, ns$get_model_matrices(n, q)$P)
  A[nrow(A), ] <- A[nrow(A), ] + c(wt)
  A
}

cat("\nmilliseconds per call; ratio = selected inverse / Cholesky\n")
cases <- list(
  list(label = "1D p = 300,  q = 2", wt = rep(20, 300), lambda = 1e3, q = 2),
  list(label = "1D p = 3000, q = 3", wt = rep(20, 3000), lambda = 1e3, q = 3),
  list(label = "2D 15 x 30,  q = (2, 2)", wt = matrix(20, 15, 30), lambda = c(10, 100), q = c(2, 2)),
  list(label = "2D 40 x 100, q = (2, 2)", wt = matrix(20, 40, 100), lambda = c(10, 100), q = c(2, 2)),
  list(label = "2D 60 x 100, q = (2, 2)", wt = matrix(20, 60, 100), lambda = c(10, 100), q = c(2, 2)))
for (cs in cases) {
  A <- system_A(cs$wt, cs$lambda, cs$q)
  R <- ns$cholesky_compact_lapack(A, inplace = FALSE)
  t_chol <- per_call_ms(function() ns$cholesky_compact_lapack(A, inplace = FALSE))
  t_tak <- per_call_ms(function() ns$diag_V_compact_cpp(R))
  cat(sprintf("%-26s band %3d | Cholesky %8.3f ms | selected inverse %8.3f ms | ratio %5.1f\n",
              cs$label, nrow(A) - 1, t_chol, t_tak, t_tak / t_chol))
}
