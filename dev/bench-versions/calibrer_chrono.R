# Calibration of the timing instrument of un_essai_precis.R (bench::mark) on computations of known
# duration, before any WH trial is timed :
#   1. busy waits of 0.1 ms, 1 ms, 10 ms and 100 ms, timed against Sys.time(), a clock other than the one
#      of bench (QueryPerformanceCounter) : bench must find the target plus the small cost of one loop turn ;
#   2. an empty call : the floor of the instrument ;
#   3. a fixed computation that allocates nothing (sum of a preallocated vector), timed both by bench::mark
#      (mean of its iterations) and by proc.time() over a loop of calls (mean) : the two must agree within a
#      few per cent.
#   Rscript dev/bench-versions/calibrer_chrono.R <output tsv>
sortie <- commandArgs(trailingOnly = TRUE)[[1]]
if (!requireNamespace("bench", quietly = TRUE)) stop("package bench is required")
n_min <- function(t) if (t < 1e-3) 10000L else if (t < 1e-2) 1000L else if (t < 0.1) 200L else 30L
mesure <- function(f, cible) {
  bm <- bench::mark(f(), min_iterations = n_min(cible), max_iterations = max(n_min(cible), 100000L),
                    min_time = 1, check = FALSE, memory = FALSE, filter_gc = FALSE, time_unit = "s")
  tt <- as.numeric(bm$time[[1]])
  q <- stats::quantile(tt, c(0.25, 0.5, 0.75), names = FALSE)
  data.frame(n_itr = length(tt), t_q1 = q[1], t_med = q[2], t_q3 = q[3], t_moy = mean(tt))
}
attente <- function(d) function() {
  t0 <- as.numeric(Sys.time())
  while (as.numeric(Sys.time()) - t0 < d) NULL
  invisible(NULL)
}
# resolution of Sys.time() : smallest positive step between two successive readings
pas <- local({ x <- vapply(1:20000, function(i) as.numeric(Sys.time()), 0); d <- diff(x); min(d[d > 0]) })

lignes <- list()
for (d in c(1e-4, 1e-3, 1e-2, 1e-1)) {
  m <- mesure(attente(d), d)
  lignes[[length(lignes) + 1]] <- cbind(essai = "attente", cible_s = d, m, ecart_rel = m$t_med / d - 1)
}
m <- mesure(function() NULL, 1e-6)
lignes[[length(lignes) + 1]] <- cbind(essai = "vide", cible_s = NA, m, ecart_rel = NA)

x_fixe <- stats::runif(2e5)
calcul <- function() sum(x_fixe)
m <- mesure(calcul, 1e-4)
N <- max(1000L, as.integer(ceiling(2 / m$t_med)))
t0 <- proc.time()[["elapsed"]]; for (i in seq_len(N)) calcul(); boucle <- (proc.time()[["elapsed"]] - t0) / N
lignes[[length(lignes) + 1]] <- cbind(essai = "calcul_vs_boucle", cible_s = boucle, m, ecart_rel = m$t_moy / boucle - 1)

out <- do.call(rbind, lignes)
out$pas_sys_time_s <- pas
out$R <- paste0(R.version$major, ".", R.version$minor)
out$rblas_mo <- round(file.size(file.path(R.home("bin"), "Rblas.dll")) / 1e6, 1)
out$bench <- as.character(packageVersion("bench"))
utils::write.table(out, sortie, sep = "\t", row.names = FALSE, quote = FALSE)
print(out[, c("essai", "cible_s", "n_itr", "t_med", "t_moy", "ecart_rel")], digits = 4)
