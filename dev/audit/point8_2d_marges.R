# Margins of the far 2D extrapolation tests: runs the 2D tests of tests/testthat/test-bugs.R as they are
# written, every expect_lt() printing its measured gap instead of judging it, to set their tolerance TOL_2D
# (about ten times the largest gap over the R builds of the bench). Same expressions as the tests: parsed
# from the test file, not copied.
# Usage, from the package root: Rscript dev/audit/point8_2d_marges.R [installed | <source tree to load>]
# (default: this tree; another tree, e.g. a checkout of the version before the fix, shows the tests red)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[[1]] == "installed") library(WH) else pkgload::load_all(if (length(args)) args[[1]] else ".", quiet = TRUE)
for (dll in c("Rblas.dll", "Rlapack.dll")) {
  f <- file.path(R.home("bin"), dll)
  if (file.exists(f)) cat(dll, file.size(f), "bytes | ")
}
cat(R.version.string, "| WH", format(packageVersion("WH")), "from", if (length(args)) args[[1]] else "tree", "\n")

env <- new.env(parent = asNamespace("WH"))
env$TOL_2D <- Inf
env$expect_lt <- function(object, expected) {
  cat(sprintf("  %-70s %.1e\n", deparse1(substitute(object), width.cutoff = 500L) |> substr(1, 70), object))
}
env$expect_identical <- function(object, expected) cat(sprintf("  identical: %s\n", identical(object, expected)))
env$expect_equal <- function(object, expected, ...) cat(sprintf("  equal: %s\n", isTRUE(all.equal(object, expected, ...))))
env$skip_on_cran <- function() invisible()
env$test_that <- function(desc, code) {
  cat(desc, "\n"); t0 <- proc.time()[[3]]
  eval(substitute(code), envir = new.env(parent = env))
  cat(sprintf("  (%.1f s)\n", proc.time()[[3]] - t0))
}
exprs <- parse("tests/testthat/test-bugs.R", keep.source = FALSE)
keep <- vapply(exprs, function(e) {
  txt <- deparse1(e)
  grepl("^(rel_max|qr_conditional_2d|newdata_2d) <- ", txt) ||
    (grepl("^test_that\\(", txt) && grepl("2D extrapolation", txt) && grepl("exact", txt))
}, NA)
for (e in exprs[keep]) eval(e, envir = env)
