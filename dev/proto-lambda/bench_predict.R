# Part de la variance d'extrapolation dans predict.WH_2d : ce que rapporterait une option qui saute
# les écarts-types de prédiction (ebmcd 720a7569, b60b5b52, eedfb488 : bands = FALSE).
#   Rscript dev/proto-lambda/bench_predict.R <bibliothèque où WH dev est installé>
args <- commandArgs(trailingOnly = TRUE)
library(WH, lib.loc = args[[1]])
ns <- asNamespace("WH")
for (f in c("create_P_compact_cpp", "combine_P_compact", "submatrix_compact_cpp", "cholesky_compact_lapack",
            "get_y_new_compact", "diag_V_pred_compact_cpp", "diag_V_compact_cpp")) assign(f, get(f, ns))
sim2 <- function(n1, n2, seed = 1) {   # repris de dev/bench/bench.R
  set.seed(seed)
  x <- seq_len(n1); z <- seq_len(n2)
  eta <- outer(-6 + 0.08 * x, 0.3 * exp(-z / 5), "+")
  ec <- matrix(runif(n1 * n2, 50, 500), n1, n2)
  d <- matrix(rpois(n1 * n2, ec * exp(eta)), n1, n2)
  dimnames(d) <- dimnames(ec) <- list(x, z); list(d = d, ec = ec)
}
el <- function(expr, reps = 3) system.time(for (i in seq_len(reps)) expr)[["elapsed"]] / reps
for (sz in list(c(60, 30), c(100, 40))) {
  s <- sim2(sz[1], sz[2])
  o <- suppressWarnings(WH(s$d, s$ec, verbose = 0))
  n_tot <- sz + c(10, 5)
  ind_mat <- matrix(seq_len(prod(n_tot)), n_tot[[1]])
  ind_fit <- c(ind_mat[seq_len(sz[1]), seq_len(sz[2])])
  t_total <- el(predict(o, newdata = list(seq_len(n_tot[1]), seq_len(n_tot[2]))))
  t_mean <- el({
    P <- mapply(create_P_compact_cpp, n_tot, o$q)
    lambda_P <- list(o$lambda[[1]] * P[[1]], o$lambda[[2]] * P[[2]])
    R_22 <- submatrix_compact_cpp(combine_P_compact(lambda_P), ind_fit) |> cholesky_compact_lapack(inplace = TRUE)
    y_new <- get_y_new_compact(y = o$y_hat, lambda_P, R_22, n_tot, ind_fit)
  })
  P <- mapply(create_P_compact_cpp, n_tot, o$q)
  lambda_P <- list(o$lambda[[1]] * P[[1]], o$lambda[[2]] * P[[2]])
  R_22 <- submatrix_compact_cpp(combine_P_compact(lambda_P), ind_fit) |> cholesky_compact_lapack(inplace = TRUE)
  t_var <- el(diag_V_pred_compact_cpp(o$R, lambda_P, R_22, ind_fit) + diag_V_compact_cpp(R_22))
  t_fit <- el(WH(s$d, s$ec, lambda = o$lambda, verbose = 0), 1)
  cat(sprintf("%dx%d -> %dx%d | predict complet %.2f s | sans variance %.3f s | variance %.2f s | ajustement à lambda fixé %.2f s\n",
              sz[1], sz[2], n_tot[1], n_tot[2], t_total, t_mean, t_var, t_fit))
}
