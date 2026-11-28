# Les deux bugs corrigés dans WHfull le 2026-10-26 ([BUG-CHOL-RANG], [BUG-PLANCHER-DEV-NULLE]),
# rejoués sur WH avec les scénarios des tests de WHfull (tests/testthat/test-gardes.R).
#   Rscript dev/proto-lambda/bugs_whfull.R <bibliothèque où WH est installé>
args <- commandArgs(trailingOnly = TRUE)
library(WH, lib.loc = args[[1]])
cat("R", R.version.string, "| WH", as.character(packageVersion("WH", lib.loc = args[[1]])),
    "| BLAS", extSoftVersion()[["BLAS"]], "\n")
show <- function(label, expr) {
  w <- character(); m <- character()
  r <- withCallingHandlers(tryCatch(expr, error = function(e) paste("ERREUR :", conditionMessage(e))),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
    message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
  cat("\n==", label, "\n")
  if (is.character(r)) cat(r, "\n") else {
    cat("lambda =", signif(r$lambda, 6), "| max|y_hat - cible| =", signif(attr(r, "err"), 3),
        "| converged =", r$convergence$converged, "| PIRLS iter =", r$convergence$inner$iterations, "\n")
  }
  if (length(w)) cat("avertissements :", unique(w), sep = "\n  ")
  if (length(m)) cat("messages :", unique(m), sep = "\n  ")
}
with_err <- function(fit, target) { attr(fit, "err") <- max(abs(fit$y_hat - target)); fit }

# [BUG-CHOL-RANG] Régression, log-taux exactement linéaire, poids × 1e-20 (WHfull : y_hat ~ 1e18 en
# silence sous R < 4.6.0, « singular matrix » sous R >= 4.6.0). La cible est la droite elle-même.
x <- 1:30
y <- setNames(1 + 0.1 * x, x)
w <- setNames(seq(5, 50, length.out = 30), x)
for (k in c(1, 1e-10, 1e-15, 1e-20, 1e-25)) {
  show(sprintf("CHOL-RANG régression, poids x %g, lambda = 1", k),
       with_err(WH(y = y, wt = w * k, lambda = 1, verbose = 0), y))
}
set.seed(1); y_noisy <- y + rnorm(30, sd = 0.05)
ref <- WH(y = y_noisy, wt = w, verbose = 0)
for (k in c(1e-10, 1e-20)) {
  show(sprintf("CHOL-RANG régression bruitée, poids x %g, lambda sélectionné (référence %g)", k, signif(ref$lambda, 6)),
       with_err(WH(y = y_noisy, wt = w * k, verbose = 0), ref$y_hat))
}
# Vraisemblance : expositions × 1e-20 (même information relative, échelle des poids changée)
d <- portfolio_mort$d; ec <- portfolio_mort$ec
ref_ml <- WH(d, ec, verbose = 0)
for (k in c(1e-10, 1e-20)) {
  show(sprintf("CHOL-RANG vraisemblance, décès et expositions x %g, lambda sélectionné", k),
       with_err(WH(d * k, ec * k, verbose = 0), ref_ml$y_hat))
}

# [BUG-PLANCHER-DEV-NULLE] Log-taux exactement linéaire, décès non entiers d = ec exp(eta) : la
# déviance pénalisée de la droite est d'ordre arrondi. WHfull déclarait converged = FALSE (OpenBLAS).
x <- 0:39
ec <- setNames(rep(1e4, 40), x)
eta <- -5 + 0.05 * x
d <- setNames(ec * exp(eta), x)
show("PLANCHER ajustement exact, lambda = 1e3", with_err(WH(d, ec, lambda = 1e3, verbose = 0), eta))
show("PLANCHER ajustement exact, lambda sélectionné", with_err(WH(d, ec, verbose = 0), eta))
d2 <- outer(d, rep(1, 10)); ec2 <- outer(ec, rep(1, 10)); dimnames(d2) <- dimnames(ec2) <- list(x, 1:10)
show("PLANCHER ajustement exact 2D, lambda sélectionné", with_err(WH(d2, ec2, verbose = 0), outer(eta, rep(1, 10))))
# déviance exactement nulle : old_dev_pen = 0 dans le test d'arrêt relatif du PIRLS
ec0 <- setNames(rep(1, 40), x); d0 <- setNames(exp(rep(0, 40)), x)
show("PLANCHER taux constant exact (déviance nulle possible), lambda = 1e3", with_err(WH(d0, ec0, lambda = 1e3, verbose = 0), rep(0, 40)))
