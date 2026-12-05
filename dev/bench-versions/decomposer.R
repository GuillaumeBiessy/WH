# Decomposition of the WH 2.0.0 / 3.0.0 timings on the cases where 3.0.0 was slower (reference BLAS,
# 2026-11-30) : REML selection on portfolio_mort and portfolio_LTC (likelihood and regression), predict()
# on portfolio_mort ; fixed-lambda fits as controls. One version per fresh R process :
#   Rscript dev/bench-versions/decomposer.R version=<2.0.0|3.0.0> lib=<private libraries root>
#           valeurs=<folder of lambdas_<case>.rds written by tache=prep> racine=<package root> sortie=<folder>
# Three parts, each written to <sortie>/<part>_<version>.tsv :
#   comptes   : calls of the internal functions during ONE call of the task, counted by trace() (untimed) :
#               criterion evaluations (fixed-lambda fits), PIRLS solves (fit_pen_reg), step evaluations
#               (get_valid_beta), Cholesky factorizations, selected inverses (diag_V_compact_cpp), with the
#               first and last lambda evaluated ;
#   profil    : Rprof over a loop of calls lasting at least duree_profil= seconds (default 10), functions by
#               total and self time. Rprof records nothing at interval = 0.001 under Windows (R 4.6.2, measured on
#               2026-12-06) ; at 0.005 it samples about every 15 ms (the timer of the system), ~65 samples a second ;
#   etapes    : bench::mark of the steps of one PIRLS solve on the converged system at the selected lambda
#               (fit_pen_reg whole, its Cholesky factorization, the selected inverse, the singularity test of
#               3.0.0) and of the REML criterion term compute_K, same iteration rule as un_essai_precis.R.
a <- commandArgs(trailingOnly = TRUE)
A <- setNames(sub("^[^=]*=", "", a), sub("=.*$", "", a))
v <- A[["version"]]
ici <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(ici, "cas.R"))
lib <- file.path(A[["lib"]], paste0("WH-", v))
suppressPackageStartupMessages(library(WH, lib.loc = lib))
if (as.character(packageVersion("WH", lib.loc = lib)) != v ||
    dirname(find.package("WH")) != normalizePath(lib, winslash = "/")) stop("wrong WH loaded")
ns <- asNamespace("WH")
duree_profil <- if ("duree_profil" %in% names(A)) as.numeric(A[["duree_profil"]]) else 10
dir.create(A[["sortie"]], showWarnings = FALSE, recursive = TRUE)
ecrire <- function(df, partie) utils::write.table(
  df, file.path(A[["sortie"]], paste0(partie, "_", v, ".tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

DATA <- list(mort1d = donnees_cas("mort1d", A[["racine"]], NULL), ltc2d = donnees_cas("ltc2d", A[["racine"]], NULL))
LAM <- lapply(setNames(nm = names(DATA)), function(c) readRDS(file.path(A[["valeurs"]], paste0("lambdas_", c, ".rds"))))
TACHES <- list(c("mort1d", "sel"), c("mort1d", "rsel"), c("mort1d", "fix"), c("mort1d", "pred"),
               c("ltc2d", "sel"), c("ltc2d", "rsel"), c("ltc2d", "fix"), c("ltc2d", "rfix"))
fonction_tache <- function(cas, tache) {
  D <- DATA[[cas]]; L <- LAM[[cas]]
  if (tache == "pred") { fit0 <- ajuster(v, D, lambda = L$ml); return(function() predict(fit0, newdata = D$new)) }
  switch(tache,
    sel = function() ajuster(v, D), rsel = function() ajuster(v, D, reg = TRUE),
    fix = function() ajuster(v, D, lambda = L$ml), rfix = function() ajuster(v, D, lambda = L$reg, reg = TRUE))
}

# 1. counts ----
SUIVIES <- c("fit_WH_fixed_lambda_ml", "fit_WH_fixed_lambda_reg", "fit_pen_reg", "get_valid_beta",
             "cholesky_compact_lapack", "diag_V_compact_cpp", "eigenvalues_compact_lapack", "find_starting_lambda")
cpt <- new.env()
remise <- function() { for (s in SUIVIES) assign(s, 0L, envir = cpt); cpt$lambdas <- list() }
for (s in SUIVIES) if (exists(s, envir = ns, inherits = FALSE)) {
  tr <- if (s %in% c("fit_WH_fixed_lambda_ml", "fit_WH_fixed_lambda_reg")) bquote({
    assign(.(s), get(.(s), envir = .(cpt)) + 1L, envir = .(cpt))
    assign("lambdas", c(get("lambdas", envir = .(cpt)), list(lambda)), envir = .(cpt))
  }) else bquote(assign(.(s), get(.(s), envir = .(cpt)) + 1L, envir = .(cpt)))
  suppressMessages(trace(s, tracer = tr, where = ns, print = FALSE))
}
comptes <- do.call(rbind, lapply(TACHES, function(ct) {
  f <- fonction_tache(ct[[1]], ct[[2]])
  remise(); res <- f()
  conv <- res$convergence$outer
  lam <- cpt$lambdas
  data.frame(version = v, cas = ct[[1]], tache = ct[[2]],
             as.data.frame(lapply(setNames(nm = SUIVIES), function(s) get(s, envir = cpt))),
             evaluations_rapportees = if (is.null(conv$evaluations)) NA else conv$evaluations,
             evaluations_refusees = if (is.null(conv$failed_evaluations)) NA else conv$failed_evaluations,
             lambda_premier = if (length(lam)) paste(signif(lam[[1]], 6), collapse = "/") else "",
             lambda_dernier = if (length(lam)) paste(signif(lam[[length(lam)]], 6), collapse = "/") else "",
             lambda_retenu = paste(signif(res$lambda, 8), collapse = "/"))
}))
for (s in SUIVIES) if (exists(s, envir = ns, inherits = FALSE)) suppressMessages(untrace(s, where = ns))
ecrire(comptes, "comptes")
print(comptes[, c("cas", "tache", "fit_WH_fixed_lambda_ml", "fit_WH_fixed_lambda_reg", "fit_pen_reg",
                  "get_valid_beta", "diag_V_compact_cpp")])

# 2. profile ----
profil <- do.call(rbind, lapply(TACHES, function(ct) {
  f <- fonction_tache(ct[[1]], ct[[2]])
  for (i in 1:3) f()
  fp <- tempfile(fileext = ".out")
  n <- 0L; t0 <- proc.time()[["elapsed"]]
  utils::Rprof(fp, interval = 0.005)
  repeat { f(); n <- n + 1L; if (proc.time()[["elapsed"]] - t0 >= duree_profil) break }
  utils::Rprof(NULL)
  duree <- proc.time()[["elapsed"]] - t0
  s <- utils::summaryRprof(fp)
  tot <- s$by.total; slf <- s$by.self
  if (!nrow(tot)) stop("Rprof recorded no sample for ", ct[[1]], " ", ct[[2]])
  out <- rbind(
    data.frame(genre = "total", fonction = rownames(tot), pct = tot$total.pct, s = tot$total.time)[seq_len(min(40, nrow(tot))), ],
    data.frame(genre = "self", fonction = rownames(slf), pct = slf$self.pct, s = slf$self.time)[seq_len(min(25, nrow(slf))), ])
  cbind(version = v, cas = ct[[1]], tache = ct[[2]], appels = n, duree_s = duree, t_par_appel = duree / n,
        echantillons_s = s$sampling.time, out)
}))
ecrire(profil, "profil")

# 3. steps of one PIRLS solve ----
n_min <- function(t) if (t < 1e-3) 10000L else if (t < 1e-2) 1000L else if (t < 0.1) 200L else 30L
chrono <- function(expr_f) {
  t0 <- as.numeric(bench::hires_time()); k <- 0L
  repeat { expr_f(); k <- k + 1L; if (k >= 3L && as.numeric(bench::hires_time()) - t0 >= 0.3) break }
  tw <- (as.numeric(bench::hires_time()) - t0) / k
  bm <- bench::mark(expr_f(), min_iterations = n_min(tw), max_iterations = max(n_min(tw), 100000L),
                    min_time = 1, check = FALSE, memory = FALSE, filter_gc = FALSE, time_unit = "s")
  tt <- as.numeric(bm$time[[1]])
  q <- stats::quantile(tt, c(0.25, 0.5, 0.75), names = FALSE)
  data.frame(n_itr = length(tt), t_q1 = q[1], t_med = q[2], t_q3 = q[3])
}
etapes <- do.call(rbind, lapply(list(c("mort1d", "ml"), c("mort1d", "reg"), c("ltc2d", "ml"), c("ltc2d", "reg")), function(cm) {
  D <- DATA[[cm[[1]]]]; reg <- cm[[2]] == "reg"
  lam <- if (reg) LAM[[cm[[1]]]]$reg else LAM[[cm[[1]]]]$ml
  fit <- ajuster(v, D, lambda = lam, reg = reg)
  wt <- fit$wt; tXWz <- c(fit$tXWz); q <- c(2, 2)[seq_len(D$dim)]
  n <- if (D$dim == 1) length(wt) else dim(wt)
  if (D$dim == 2 && (q[[2]] + 1) * n[[1]] > (q[[1]] + 1) * n[[2]]) { # orientation of WH_outer / WH_fixed_lambda
    tXWz <- c(t(matrix(tXWz, n[[1]], n[[2]]))); wt <- t(wt); n <- rev(n); lam <- rev(lam); q <- rev(q)
  }
  mm <- ns$get_model_matrices(n, q)
  lambda_P <- ns$combine_lambda_P(lam, mm$P)
  Aw <- lambda_P; Aw[nrow(Aw), ] <- Aw[nrow(Aw), ] + c(wt)
  diag_A <- Aw[nrow(Aw), ]
  R <- ns$cholesky_compact_lapack(Aw, inplace = FALSE)
  pos <- c(wt) > 0
  tol <- 1e3 * .Machine$double.eps * length(diag_A)
  borne <- min(c(wt)[pos] / diag_A[pos])
  L <- list(
    fit_pen_reg = function() ns$fit_pen_reg(wt, tXWz, lambda_P),
    cholesky = function() ns$cholesky_compact_lapack(Aw, inplace = FALSE),
    inverse_selective = function() ns$diag_V_compact_cpp(R),
    compute_K = function() ns$compute_K(n, q, mm$s, lam, R))
  if (exists("is_numerically_singular", envir = ns, inherits = FALSE))
    L$test_singularite <- function() ns$is_numerically_singular(R, wt, diag_A)
  do.call(rbind, lapply(names(L), function(nm) cbind(version = v, cas = cm[[1]], cadre = cm[[2]], etape = nm,
    p = length(diag_A), largeur_bande = nrow(Aw), borne_gratuite = borne, seuil = tol, chrono(L[[nm]]))))
}))
ecrire(etapes, "etapes")
print(etapes[, c("cas", "cadre", "etape", "n_itr", "t_med", "borne_gratuite", "seuil")], digits = 4)
cat("DECOMPOSITION FINIE", v, "\n")
