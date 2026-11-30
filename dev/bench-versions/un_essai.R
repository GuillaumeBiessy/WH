# One trial of the performance comparison, in a fresh R process : one version x one case x one task.
#   Rscript dev/bench-versions/un_essai.R version=<1.1.2|2.0.0|3.0.0|RA> cas=<case> tache=<task>
#           lib=<root of the private libraries> hmd=<HMD France folder> temoin=<folder of WH_1.r, WH_2.r>
#           valeurs=<scratch folder for fitted values and lambdas> racine=<package root>
# Tasks : calib (allocates 1e9 bytes, calibrates the memory probe), prep (3.0.0 : selected lambdas,
#   saved for the fixed-lambda tasks), sel (lambda selection, Poisson likelihood), fix (fixed lambda,
#   likelihood), pred (predict() on the extended grid of a fixed-lambda likelihood fit ; the fit is
#   done before the baseline), rsel (selection, regression), rfix (fixed lambda, regression), rpred
#   (regression fit at fixed lambda + extrapolation ; RA : one solve on the extended grid, zero weights),
#   aic / bic / gcv (selection by that criterion, likelihood ; 2.0.0 and 3.0.0 only).
# Prints one line "RESULT k=v;k=v;..." read by banc.py. Memory : peak commit of this process read by
# pic.py before and after the task ; the cost of the task is pic1 - cur0 (peak after, minus the commit in use at
# the baseline, taken after loading data and package, and the fit for pred).
a <- commandArgs(trailingOnly = TRUE)
A <- setNames(sub("^[^=]*=", "", a), sub("=.*$", "", a))
v <- A[["version"]]; cas <- A[["cas"]]; tache <- A[["tache"]]
ici <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(ici, "cas.R"))

pic <- function() {
  o <- system2("python", c(shQuote(file.path(ici, "pic.py")), Sys.getpid()), stdout = TRUE)
  x <- as.numeric(strsplit(o, " ")[[1]])
  if (length(x) != 3 || anyNA(x)) stop("memory probe failed : ", o)
  x
}

if (v != "RA" && tache != "calib") {
  lib <- file.path(A[["lib"]], paste0("WH-", v))
  suppressPackageStartupMessages(library(WH, lib.loc = lib))
  if (as.character(packageVersion("WH", lib.loc = lib)) != v ||
      dirname(find.package("WH")) != normalizePath(lib, winslash = "/")) stop("wrong WH loaded")
}
D <- if (tache == "calib") NULL else donnees_cas(cas, A[["racine"]], A[["hmd"]])
T <- if (v == "RA") charger_temoin(A[["temoin"]]) else NULL
fl <- file.path(A[["valeurs"]], paste0("lambdas_", cas, ".rds"))
L <- if (file.exists(fl)) readRDS(fl) else NULL
need_L <- tache %in% c("fix", "pred", "rfix", "rpred")
if (need_L && is.null(L)) stop("run tache=prep first for ", cas)

if (tache == "prep") {
  if (v != "3.0.0") stop("prep is run by 3.0.0")
  L <- list(ml = ajuster(v, D)$lambda, reg = ajuster(v, D, reg = TRUE)$lambda)
  saveRDS(L, fl)
  cat("RESULT version=", v, ";cas=", cas, ";tache=prep;lambda_ml=", paste(signif(L$ml, 8), collapse = "/"),
      ";lambda_reg=", paste(signif(L$reg, 8), collapse = "/"), "\n", sep = "")
  quit(save = "no")
}

if (tache == "pred") fit0 <- ajuster(v, D, lambda = L$ml)
f <- switch(tache,
  calib = function() { x <- rep(1, 1.25e8); length(x) },
  sel   = function() ajuster(v, D),
  fix   = function() ajuster(v, D, lambda = L$ml),
  pred  = function() predict(fit0, newdata = D$new),
  rsel  = function() ajuster(v, D, reg = TRUE),
  aic   = function() ajuster(v, D, criterion = "AIC"),
  bic   = function() ajuster(v, D, criterion = "BIC"),
  gcv   = function() ajuster(v, D, criterion = "GCV"),
  rfix  = if (v == "RA") function() temoin(T, D, D$y, D$wt, L$reg) else
            function() ajuster(v, D, lambda = L$reg, reg = TRUE),
  rpred = if (v == "RA") function() { G <- grille_etendue(D); temoin(T, D, G$y, G$wt, L$reg) } else
            function() predict(ajuster(v, D, lambda = L$reg, reg = TRUE), newdata = D$new),
  stop("unknown task ", tache))
if (v == "RA" && !(tache %in% c("rfix", "rpred", "calib"))) stop("RA only runs rfix and rpred")
if (v == "1.1.2" && tache %in% c("aic", "bic", "gcv")) stop("1.1.2 does not run aic, bic, gcv")

# OpenBLAS commits its work buffer at the first BLAS / LAPACK call (about 240 MB measured on
# 2026-11-29, resident memory unchanged) : both are called once before the baseline
invisible(crossprod(matrix(1, 4, 4))); invisible(chol(diag(4))); invisible(solve(diag(4)))
invisible(gc(reset = TRUE)); p0 <- pic()
el <- function() { t <- proc.time()[["elapsed"]]; r <- f(); list(t = proc.time()[["elapsed"]] - t, r = r) }
m <- el(); res <- m$r; t1 <- m$t
p1 <- pic(); rheap <- sum(gc()[, 6])
# repetitions : the first call gives the memory peak and the result ; timings below 0.1 s are taken
# over a loop of calls, divided by its length
inner <- if (t1 < 0.1) max(1L, as.integer(ceiling(0.3 / max(t1, 1e-3)))) else 1L
nmes <- if (t1 < 2) 7L else if (t1 < 20) 3L else if (t1 < 120) 2L else 1L
ts <- t1
if (nmes > 1) ts <- c(ts, vapply(seq_len(nmes - 1), function(i) {
  t <- proc.time()[["elapsed"]]; for (k in seq_len(inner)) f(); (proc.time()[["elapsed"]] - t) / inner
}, 0))
tt <- if (length(ts) > 1) ts[-1] else ts # the first call is reported apart (t_1)

if (tache != "calib") {
  val <- if (v == "RA") res else as.vector(if (is.null(res$y_pred)) res$y_hat else res$y_pred)
  obs <- NULL # positions of the observed cells in the extended grid (column-major)
  if (tache %in% c("pred", "rpred")) obs <- if (D$dim == 1) match(names(D$y), D$new) else
    as.vector(outer(match(rownames(D$y), D$new[[1]]), (match(colnames(D$y), D$new[[2]]) - 1) * length(D$new[[1]]), "+"))
  saveRDS(list(val = val, lambda = if (v == "RA") L$reg else res$lambda, obs = obs),
          file.path(A[["valeurs"]], paste0("val_", v, "_", cas, "_", tache, ".rds")))
}
cat("RESULT version=", v, ";cas=", cas, ";tache=", tache, ";n_mes=", length(tt), ";inner=", inner,
    ";t_med=", signif(stats::median(tt), 5), ";t_min=", signif(min(tt), 5), ";t_1=", signif(t1, 5),
    ";pic0=", p0[1], ";cur0=", p0[3], ";pic1=", p1[1], ";ws0=", p0[2], ";ws1=", p1[2], ";rheap_mb=", signif(rheap, 5),
    ";lambda=", if (tache %in% c("calib")) "" else paste(signif(if (v == "RA") L$reg else res$lambda, 6), collapse = "/"),
    ";n_val=", if (tache == "calib") 0 else length(val),
    ";R=", R.version$major, ".", R.version$minor, ";rblas_mo=", round(file.size(file.path(R.home("bin"), "Rblas.dll")) / 1e6, 1), ";rhome=", R.home(),
    ";openblas_threads=", Sys.getenv("OPENBLAS_NUM_THREADS"), "\n", sep = "")
