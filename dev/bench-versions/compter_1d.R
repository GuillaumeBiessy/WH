# Counts, by trace(), the criterion evaluations (fixed-lambda fits), PIRLS solves (fit_pen_reg) and selected
# inverses of the portfolio_mort tasks that decomposer.R does not cover : AIC, BIC and GCV selections, and the
# regression fit followed by its extrapolation. Untimed, deterministic. One version per fresh R process :
#   Rscript dev/bench-versions/compter_1d.R version=<2.0.0|3.0.0> lib=<private libraries root>
#           valeurs=<folder of lambdas_mort1d.rds> racine=<package root> sortie=<tsv, appended>
a <- commandArgs(trailingOnly = TRUE)
A <- setNames(sub("^[^=]*=", "", a), sub("=.*$", "", a))
v <- A[["version"]]
ici <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(ici, "cas.R"))
lib <- file.path(A[["lib"]], paste0("WH-", v))
suppressPackageStartupMessages(library(WH, lib.loc = lib))
if (as.character(packageVersion("WH", lib.loc = lib)) != v) stop("wrong WH loaded")
ns <- asNamespace("WH")
D <- donnees_cas("mort1d", A[["racine"]], NULL)
L <- readRDS(file.path(A[["valeurs"]], "lambdas_mort1d.rds"))
S <- c("fit_WH_fixed_lambda_ml", "fit_WH_fixed_lambda_reg", "fit_pen_reg", "diag_V_compact_cpp")
cpt <- new.env()
for (s in S) suppressMessages(trace(s, tracer = bquote(assign(.(s), get(.(s), envir = .(cpt)) + 1L, envir = .(cpt))),
                                    where = ns, print = FALSE))
out <- do.call(rbind, lapply(c("aic", "bic", "gcv", "rpred"), function(t) {
  for (s in S) assign(s, 0L, envir = cpt)
  r <- switch(t, aic = ajuster(v, D, criterion = "AIC"), bic = ajuster(v, D, criterion = "BIC"),
              gcv = ajuster(v, D, criterion = "GCV"),
              rpred = predict(ajuster(v, D, lambda = L$reg, reg = TRUE), newdata = D$new))
  data.frame(version = v, cas = "mort1d", tache = t, as.data.frame(lapply(setNames(nm = S), get, envir = cpt)),
             lambda_retenu = paste(signif(r$lambda, 8), collapse = "/"))
}))
neuf <- !file.exists(A[["sortie"]])
utils::write.table(out, A[["sortie"]], sep = "\t", row.names = FALSE, quote = FALSE, append = !neuf, col.names = neuf)
print(out)
