# Contrôles des deux constats de proto_lambda.R qui portent la recommandation :
#  1. grille 60 x 30 : Nelder-Mead s'arrête au bord, le Newton en bande trouve un minimum intérieur du critère.
#     Lequel des deux ajustements est le plus proche de la vraie surface simulée ? Lambda dans l'ordre de WH().
#  2. Fellner-Schall en vraisemblance : converge-t-il au point où s'annule le gradient SANS le terme dW / drho
#     (ce qui expliquerait son écart), une fois mené à convergence serrée ? Et rejoint-il le Fellner-Schall de WHfull ?
#   Rscript dev/proto-lambda/checks_lambda.R <bibliothèque où WH dev est installé>
args <- commandArgs(trailingOnly = TRUE)
Sys.setenv(PROTO_LAMBDA_DEFS_ONLY = "1")
source(file.path("dev", "proto-lambda", "proto_lambda.R"))

sim2 <- function(n1, n2, seed = 1) {   # repris de dev/bench/bench.R, mêmes tirages
  set.seed(seed)
  x <- seq_len(n1); z <- seq_len(n2)
  eta <- outer(-6 + 0.08 * x, 0.3 * exp(-z / 5), "+")
  ec <- matrix(runif(n1 * n2, 50, 500), n1, n2)
  d <- matrix(rpois(n1 * n2, ec * exp(eta)), n1, n2)
  list(d = d, ec = ec, eta = eta)
}

cat("== 1. Grilles simulées : ajustement de Nelder-Mead contre minimum de Newton, distance à la vraie surface\n")
for (sz in list(c(60, 30), c(100, 40))) {
  s <- sim2(sz[1], sz[2])
  f_nm <- suppressWarnings(WH(s$d, s$ec, verbose = 0))
  pb <- make_problem(d = s$d, ec = s$ec)
  r_nt <- run_iter(pb, "newton_fd")
  lam_nt <- rev(exp(r_nt$rho))   # le problème est transposé : retour à l'ordre de WH()
  f_nt <- suppressWarnings(WH(s$d, s$ec, lambda = lam_nt, verbose = 0))
  rmse <- function(f) sqrt(mean((f$y_hat - s$eta)^2))
  cat(sprintf("%dx%d | NM lambda = %s, edf %.3f, REML %.4f, RMSE vraie surface %.5f\n", sz[1], sz[2],
              paste(signif(f_nm$lambda, 4), collapse = " / "), sum(f_nm$edf), f_nm$diagnosis$REML, rmse(f_nm)))
  cat(sprintf("%dx%d | Newton lambda = %s, edf %.3f, REML %.4f, RMSE vraie surface %.5f\n", sz[1], sz[2],
              paste(signif(lam_nt, 4), collapse = " / "), sum(f_nt$edf), f_nt$diagnosis$REML, rmse(f_nt)))
  dy <- abs(f_nm$y_hat - f_nt$y_hat)
  cat(sprintf("%dx%d | max |dy_hat| = %.4f, max |dy_hat| / std_y_hat = %.3f, médiane = %.3f\n",
              sz[1], sz[2], max(dy), max(dy / f_nt$std_y_hat), median(dy / f_nt$std_y_hat)))
}

cat("\n== 2. Fellner-Schall mené à convergence serrée (tol 1e-14, 2 000 itérations au plus)\n")
cases_fs <- list(mort_ml = list(d = portfolio_mort$d, ec = portfolio_mort$ec),
                 LTC_ml = list(d = portfolio_LTC$d, ec = portfolio_LTC$ec),
                 LTC_reg = list(y = log(pmax(portfolio_LTC$d, 0.5) / portfolio_LTC$ec), wt = portfolio_LTC$d))
for (nm in names(cases_fs)) {
  pb <- do.call(make_problem, cases_fs[[nm]])
  r_fs <- run_iter(pb, "fs", tol_crit = 1e-14, max_iter = 2000)
  r_nt <- run_iter(pb, "newton_fd")
  ev <- make_evaluator(pb, tol_dev = 1e-13)
  g_full <- ev$grad_at(r_fs$rho)$grad
  g_now <- ev$grad_at(r_fs$rho, with_w = FALSE)$grad
  edf <- function(rho) { f <- ev$fit_at(rho); get_edf_tot(f$R, f$wt) }
  cat(sprintf("%-8s | FS : %d itérations, %s, lambda = %s | gradient complet %s | sans dW/drho %s | edf FS - edf Newton = %.2e\n",
              nm, r_fs$iter, r_fs$status, paste(signif(rev(exp(r_fs$rho)), 6), collapse = " / "),
              paste(signif(g_full, 2), collapse = ", "), paste(signif(g_now, 2), collapse = ", "),
              edf(r_fs$rho) - edf(r_nt$rho)))
}

cat("\n== 2 bis. Fellner-Schall de WHfull installé (outer, euristic = \"fs\"), même critère\n")
res_whfull <- tryCatch({
  library(WHfull)
  for (nm in c("mort_ml", "LTC_ml")) {
    cs <- cases_fs[[nm]]
    o <- suppressWarnings(WHfull::WH(cs$d, cs$ec, method = "outer", euristic = "fs", verbose = 0))
    cat(sprintf("%-8s | WHfull %s, FS : lambda = %s\n", nm, as.character(packageVersion("WHfull")),
                paste(signif(o$lambda, 6), collapse = " / ")))
  }
}, error = function(e) cat("WHfull indisponible :", conditionMessage(e), "\n"))
