# Reproductions of the findings of the 2.1 audit (2026-11-28), on an installed copy of WH.
# Each case prints one line: its label, then what was observed. Nothing is asserted: the script
# reports, the audit note (documentation/audit-2.1/) concludes.
#
# Usage, from anywhere:
#   R_LIBS="<private library holding WH>" <R>/bin/Rscript.exe dev/audit/repro_audit.R

library(WH)
cat(R.version.string, "| WH", format(packageVersion("WH")), "\n")
try_case <- function(label, expr) {
  out <- tryCatch(expr, error = function(e) paste0("ERROR [", paste(class(e)[1], collapse = ""), "] ",
                                                    conditionMessage(e)))
  cat(sprintf("%-46s %s\n", label, paste(format(out), collapse = " ")))
}
d <- portfolio_LTC$d; ec <- portfolio_LTC$ec
fit2 <- suppressWarnings(WH(d, ec, verbose = 0))

# 1. 2D predict on a grid where both compact penalties have the same length: (q1+1) n1 == (q2+1) n2
try_case("1. predict 2D, spanned grid 30 x 30", {
  p <- predict(fit2, newdata = list(age = 70:99, duration = 0:29)); dim(p$y_pred)
})
try_case("1. predict 2D, spanned grid 40 x 20 (control)", {
  p <- predict(fit2, newdata = list(age = 70:109, duration = 0:19)); dim(p$y_pred)
})

# 2. the refusal of a singular system depends on where the zero weights are
set.seed(1); y <- cumsum(rnorm(300)) / 10
for (n0 in c(100, 150, 200)) {
  wt <- c(rep(1, 300 - n0), rep(0, n0)); names(y) <- seq_along(y)
  try_case(paste0("2. 1D q=3, ", n0, " zero weights at the end"),
           range(WH(y = y, wt = wt, q = 3, lambda = 1e3, verbose = 0)$y_hat))
  yr <- rev(y); names(yr) <- seq_along(yr)
  try_case(paste0("2. 1D q=3, ", n0, " zero weights at the start"),
           range(WH(y = yr, wt = rev(wt), q = 3, lambda = 1e3, verbose = 0)$y_hat))
}

# 2bis. 2D: selection on the transposed table, final fit in the original orientation
for (k in c(5, 10, 14)) {
  wt2 <- d; wt2[(31 - k):30, ] <- 0
  try_case(paste0("2bis. 2D reg, last ", k, " ages at zero weight"), {
    f <- suppressWarnings(WH(y = log(pmax(d, 1) / ec), wt = wt2, verbose = 0)); f$lambda
  })
}

# 3. convergence flag of a PIRLS that cannot improve
try_case("3. PIRLS without step halving, converged flag", {
  f <- suppressWarnings(WH(portfolio_mort$d, portfolio_mort$ec, lambda = 1e3, verbose = 0, step_halving = FALSE))
  c(f$convergence$inner$converged, f$convergence$inner$iterations)
})

# 4. starting lambda of a 2D selection on a table with mostly zero weights
try_case("4. 2D reg, 85 % of zero weights", {
  set.seed(2); w <- d; w[sample(length(w), round(0.85 * length(w)))] <- 0
  f <- suppressWarnings(WH(y = log(pmax(d, 1) / ec), wt = w, verbose = 0)); f$lambda
})

# 9. far 1D extrapolation: sign of the variance, agreement with vcov()
try_case("9. far 1D extrapolation q=3, NaN / min variance", {
  f <- WH(portfolio_mort$d, portfolio_mort$ec, q = 3, verbose = 0)
  p <- predict(f, newdata = -1000:1100)
  c(nan = sum(is.nan(p$std_y_pred)), min = min(p$std_y_pred, na.rm = TRUE),
    gap_vcov = max(abs(p$std_y_pred - sqrt(diag(vcov(p)))) / p$std_y_pred, na.rm = TRUE))
})

# 7. 2D extrapolation far larger than the table: time of predict()
try_case("7. predict 30 x 15 extended to 80 x 40, seconds", {
  system.time(predict(fit2, newdata = list(age = 70:149, duration = 0:39)))[["elapsed"]]
})

# 6. inputs accepted by 2.0.0 and refused by the 2.1 (to compare with the same script under WH 2.0.0)
try_case("6. 1D array (dim of length 1) as input", {
  a <- array(portfolio_mort$d, dimnames = list(names(portfolio_mort$d)))
  b <- array(portfolio_mort$ec, dimnames = list(names(portfolio_mort$ec)))
  class(WH(a, b, verbose = 0))
})
try_case("6. predict on unequally spaced positions", {
  f <- WH(portfolio_mort$d[-3], portfolio_mort$ec[-3], verbose = 0); length(predict(f, newdata = 95:100)$y_pred)
})
