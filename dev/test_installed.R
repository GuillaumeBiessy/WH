# Runs the whole testthat suite against a copy of WH installed in a private library, under the R that
# runs this script. Used to check the suite under R builds the gate does not see: R-devel, and the
# reference LAPACK (the production R of this machine has OpenBLAS in Rlapack.dll, see the CRAN bench
# note documentation/tests-2.1/note-tests-2-1.md).
#
# Usage, from the package root (install first with R CMD INSTALL --library=<lib> under the same R):
#   R_LIBS="<lib>;<library holding testthat>" <R>/bin/Rscript.exe dev/test_installed.R
# Prints the R version, the BLAS / LAPACK in use, one line per test file, a final TOTAL line, and
# exits with code 1 as soon as one expectation fails, errors or is skipped (as dev/run_tests_staged.R).

Sys.setenv(NOT_CRAN = "true")
library(testthat)
cat(R.version.string, "| WH", format(packageVersion("WH")), "from", dirname(find.package("WH")), "\n")
# Under Windows extSoftVersion() and La_library() are empty: the DLLs of R_HOME/bin are identified by size
# and md5 (the reference Rlapack.dll and an OpenBLAS one differ by an order of magnitude in size)
for (dll in c("Rblas.dll", "Rlapack.dll")) {
  f <- file.path(R.home("bin"), dll)
  if (file.exists(f)) cat(dll, ":", file.size(f), "bytes, md5", unname(tools::md5sum(f)), "\n")
}

files <- sort(list.files("tests/testthat", pattern = "^test-.*\\.R$"))
bad <- 0L; total <- 0L
for (f in files) {
  res <- as.data.frame(test_file(file.path("tests/testthat", f), package = "WH", load_package = "installed",
                                 reporter = "silent", stop_on_failure = FALSE))
  n_bad <- sum(res$failed) + sum(res$error) + sum(res$skipped)
  cat(sprintf("%-28s %4d expectations, %d failed, %d errors, %d skipped\n",
              f, sum(res$nb), sum(res$failed), sum(res$error), sum(res$skipped)))
  bad <- bad + n_bad; total <- total + sum(res$nb)
}
cat("TOTAL", total, "expectations,", bad, "problems\n")
quit(status = if (bad > 0) 1L else 0L)
