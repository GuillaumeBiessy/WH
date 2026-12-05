# Precise timing of one sub-second trial, in a fresh R process : one version x one case x one task, timed
# by bench::mark over many iterations. Same cases, tasks, lambdas and version adapters as un_essai.R ;
# called by banc_precis.py, never for a task above one second (those keep un_essai.R, median of 3 rounds).
#   Rscript dev/bench-versions/un_essai_precis.R version=<1.1.2|2.0.0|3.0.0|RA> cas=<case> tache=<task>
#           lib=<root of the private libraries> hmd=<HMD folder> temoin=<witness folder>
#           valeurs=<folder of the lambdas written by tache=prep> racine=<package root>
#
# Protocol (decided on 2026-12-06 after the author's request of 2026-12-05 that a computation be timed
# the more precisely the shorter it is) :
#   - one call first (its result is checked by the caller, its time is reported as t_1, cold) ;
#   - warm-up : calls until both 3 calls and 0.5 s are reached ; their mean t_w sets the class ;
#   - bench::mark, high resolution clock (QueryPerformanceCounter), every iteration kept, garbage
#     collections included (they are part of the cost a user pays ; their share is reported), at least
#     1 s and a minimum number of iterations growing as the call gets shorter :
#       t_w < 1 ms : 10 000 ; 1-10 ms : 1 000 ; 10-100 ms : 200 ; 0.1-1 s : 30 ; at most 100 000.
# Prints one line "RESULT k=v;k=v;..." : quantiles of the per-iteration times, in seconds.
a <- commandArgs(trailingOnly = TRUE)
A <- setNames(sub("^[^=]*=", "", a), sub("=.*$", "", a))
v <- A[["version"]]; cas <- A[["cas"]]; tache <- A[["tache"]]
ici <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(ici, "cas.R"))
if (!requireNamespace("bench", quietly = TRUE)) stop("package bench is required")

if (v != "RA") {
  lib <- file.path(A[["lib"]], paste0("WH-", v))
  suppressPackageStartupMessages(library(WH, lib.loc = lib))
  if (as.character(packageVersion("WH", lib.loc = lib)) != v ||
      dirname(find.package("WH")) != normalizePath(lib, winslash = "/")) stop("wrong WH loaded")
}
D <- donnees_cas(cas, A[["racine"]], A[["hmd"]])
T <- if (v == "RA") charger_temoin(A[["temoin"]]) else NULL
fl <- file.path(A[["valeurs"]], paste0("lambdas_", cas, ".rds"))
L <- if (file.exists(fl)) readRDS(fl) else NULL
if (tache %in% c("fix", "pred", "rfix", "rpred") && is.null(L)) stop("run tache=prep first for ", cas)
if (v == "RA" && !(tache %in% c("rfix", "rpred"))) stop("RA only runs rfix and rpred")
if (v == "1.1.2" && tache %in% c("aic", "bic", "gcv")) stop("1.1.2 does not run aic, bic, gcv")

if (tache == "pred") fit0 <- ajuster(v, D, lambda = L$ml)
f <- switch(tache,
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

hr <- function() as.numeric(bench::hires_time())
t0 <- hr(); res <- f(); t1 <- hr() - t0
k <- 0L; t0 <- hr()
repeat { f(); k <- k + 1L; if (k >= 3L && hr() - t0 >= 0.5) break }
t_w <- (hr() - t0) / k
n_min <- if (t_w < 1e-3) 10000L else if (t_w < 1e-2) 1000L else if (t_w < 0.1) 200L else 30L
bm <- bench::mark(f(), min_iterations = n_min, max_iterations = max(n_min, 100000L), min_time = 1,
                  check = FALSE, memory = FALSE, filter_gc = FALSE, time_unit = "s")
tt <- as.numeric(bm$time[[1]])
g <- bm$gc[[1]]
avec_gc <- if (nrow(g) == length(tt)) rowSums(as.matrix(g)) > 0 else rep(FALSE, length(tt))
q <- stats::quantile(tt, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE)

lambda <- if (v == "RA") L$reg else res$lambda
cat("RESULT version=", v, ";cas=", cas, ";tache=", tache, ";n_itr=", length(tt), ";n_gc=", sum(avec_gc),
    ";t_p05=", signif(q[1], 5), ";t_q1=", signif(q[2], 5), ";t_med=", signif(q[3], 5), ";t_q3=", signif(q[4], 5),
    ";t_p95=", signif(q[5], 5), ";t_min=", signif(min(tt), 5), ";t_moy=", signif(mean(tt), 5),
    ";t_med_sans_gc=", if (any(!avec_gc)) signif(stats::median(tt[!avec_gc]), 5) else "",
    ";t_1=", signif(t1, 5), ";t_w=", signif(t_w, 5), ";n_min=", n_min,
    ";lambda=", paste(signif(lambda, 6), collapse = "/"),
    ";R=", R.version$major, ".", R.version$minor, ";rblas_mo=",
    round(file.size(file.path(R.home("bin"), "Rblas.dll")) / 1e6, 1), ";rhome=", R.home(),
    ";bench=", as.character(packageVersion("bench")), "\n", sep = "")
