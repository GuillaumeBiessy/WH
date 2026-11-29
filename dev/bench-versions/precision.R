# Accuracy of each trial against WH 3.0.0 on the same case and task : maximum absolute gap of the
# fitted (or extrapolated) values, on the scale of y (log of the rate), over the whole grid and, for an
# extrapolation, over the observed cells only. Called by banc.py at the end :
#   Rscript dev/bench-versions/precision.R <scratch values folder> <output precision.tsv>
a <- commandArgs(trailingOnly = TRUE)
f <- list.files(a[[1]], pattern = "^val_.*\\.rds$")
k <- do.call(rbind, strsplit(sub("\\.rds$", "", sub("^val_", "", f)), "_"))
tab <- data.frame(version = k[, 1], cas = k[, 2], tache = k[, 3], fichier = f)
out <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
  r <- tab[i, ]
  ref <- file.path(a[[1]], paste0("val_3.0.0_", r$cas, "_", r$tache, ".rds"))
  x <- readRDS(file.path(a[[1]], r$fichier))
  e <- eo <- NA_real_
  if (file.exists(ref)) {
    y <- readRDS(ref)
    if (length(x$val) == length(y$val)) {
      e <- max(abs(x$val - y$val))
      if (!is.null(x$obs)) eo <- max(abs(x$val - y$val)[x$obs])
    }
  }
  data.frame(version = r$version, cas = r$cas, tache = r$tache, n_val = length(x$val),
             ecart_max_3.0.0 = signif(e, 3), ecart_obs_3.0.0 = signif(eo, 3), lambda = paste(signif(x$lambda, 6), collapse = "/"))
}))
utils::write.table(out[order(out$cas, out$tache, out$version), ], a[[2]], sep = "\t", quote = FALSE,
                   row.names = FALSE)
