# Inventory of the WH test suite, then covr coverage of R and C++ code.
#
# Part 1: per file and per test block, number of expectations, failures, skips and duration,
#         on the optimised build used by the gate (compile_dll(debug = FALSE) + load_all).
# Part 2: covr::package_coverage(type = "tests"): line coverage, tests only (examples and
#         vignette not counted). covr installs the package in its own temporary library,
#         never over the WH of the user library. NOT_CRAN is unset for this part, so that
#         skip_on_cran() skips test-roxygen-exports.R: that file reads the R/ sources and fails
#         on an installed copy (measured 2026-11-28: its guard sees the installed R/ and NAMESPACE
#         and reports every export as lost). It exercises no package code.
#
# Usage, from the package root, under the gate-lock-r lock (about 2 min with covr):
#   bash ~/.claude/skills/gate-lock-r/scripts/heavy.sh --classe legere --duree 5m -- \
#     '"$R_HOME/bin/Rscript.exe" dev/couverture/inventaire.R . <output dir> > <log> 2>&1'
# A third argument "nocov" skips part 2, "covonly" skips part 1.
# Outputs in <output dir>: blocks.tsv, cov.rds, cov_functions.tsv, cov_zero.tsv.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[1], winslash = "/")
out <- args[2]
mode <- if (length(args) >= 3) args[3] else "all"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cat("R:", R.version.string, "\n")

if (mode != "covonly") {
  Sys.setenv(NOT_CRAN = "true")
  pkgbuild::compile_dll(root, debug = FALSE, quiet = TRUE)
  suppressMessages(pkgload::load_all(root, export_all = TRUE, helpers = TRUE, quiet = TRUE, compile = FALSE))
  files <- list.files(file.path(root, "tests", "testthat"), pattern = "^test-.*\\.R$", full.names = TRUE)
  blocks <- list()
  for (f in files) {
    t0 <- Sys.time()
    res <- as.data.frame(testthat::test_file(f, reporter = "silent", stop_on_failure = FALSE))
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    res$file <- basename(f)
    blocks[[f]] <- res[, c("file", "test", "nb", "failed", "skipped", "error", "real")]
    cat(sprintf("FILE %-26s blocks=%3d expect=%4d fail=%d skip=%d secs=%.1f\n", basename(f),
                nrow(res), sum(res$nb), sum(res$failed), sum(res$skipped), secs))
  }
  blocks <- do.call(rbind, blocks)
  write.table(blocks, file.path(out, "blocks.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  cat("TOTAL expect=", sum(blocks$nb), " blocks=", nrow(blocks), "\n")
}

if (mode != "nocov") {
  Sys.unsetenv("NOT_CRAN")
  t0 <- Sys.time()
  cov <- covr::package_coverage(root, type = "tests", quiet = TRUE, clean = TRUE)
  cat(sprintf("COVR %s done in %.0f s\n", as.character(packageVersion("covr")),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  saveRDS(cov, file.path(out, "cov.rds"))
  print(cov, group = "filename")
  df <- as.data.frame(cov)
  fn <- aggregate(value ~ filename + functions, df, function(v) round(100 * mean(v > 0)))
  fn <- fn[order(fn$value), ]
  write.table(fn, file.path(out, "cov_functions.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  print(fn[fn$value < 100, ], row.names = FALSE)
  zero <- covr::zero_coverage(cov)
  write.table(zero, file.path(out, "cov_zero.tsv"), sep = "\t", row.names = FALSE, quote = TRUE)
  cat("COVR percent:", covr::percent_coverage(cov), "\n")
}
cat("INVENTAIRE_FIN\n")
