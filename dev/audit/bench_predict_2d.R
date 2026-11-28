# Time of predict() 2D on one source tree, kernel time repeated (median of 5 runs), to compare two trees in
# the same job: Rscript dev/audit/bench_predict_2d.R <tree | lib:<library> > <label> (a tree is compiled -O0 by
# load_all: time installed copies). Three regimes of the extrapolation:
#   far      : portfolio_LTC, lambda = (1e3, 1), 30 x 15 -> 80 x 40 (2 750 new cells, loop over the observed cells)
#   big      : 100 x 40 Poisson table -> 110 x 45 (950 new cells, loop over the new cells)
#   q3       : portfolio_LTC, q = 3, selected lambda, +25 ages +15 durations (1 200 new cells)
args <- commandArgs(trailingOnly = TRUE)
if (startsWith(args[[1]], "lib:")) library(WH, lib.loc = sub("^lib:", "", args[[1]])) else pkgload::load_all(args[[1]], quiet = TRUE)
med <- function(f) median(vapply(1:5, \(i) system.time(f())[["elapsed"]], 0))
fit_far <- suppressWarnings(WH(portfolio_LTC$d, portfolio_LTC$ec, lambda = c(1e3, 1), verbose = 0))
set.seed(1); d <- matrix(rpois(4000, 50), 100, 40, dimnames = list(1:100, 1:40)); ec <- d * 0 + 1000
fit_big <- WH(d, ec, lambda = c(100, 100), verbose = 0)
fit_q3 <- WH(portfolio_LTC$d, portfolio_LTC$ec, q = c(3, 3), verbose = 0)
t <- c(far = med(\() predict(fit_far, newdata = list(age = 70:149, duration = 0:39))),
       big = med(\() predict(fit_big, newdata = list(1:110, 1:45))),
       q3 = med(\() predict(fit_q3, newdata = list(age = 50:104, duration = 0:29))))
cat(sprintf("%-6s | predict far %.3f s | big %.3f s | q3 %.3f s\n", args[[2]], t[["far"]], t[["big"]], t[["q3"]]))
