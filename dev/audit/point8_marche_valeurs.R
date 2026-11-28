# Prototype: variance of a 1D extrapolation as a q-th order random walk started from the boundary.
# Boundary covariance (q x q) from the selected inverse of the observed system, then per step
# v = a' C a + 1 / lambda. Compared with sqrt(diag(vcov())) of predict() (dense inverse).
library(WH)
ns <- asNamespace("WH")
cat(R.version.string, "| WH", format(packageVersion("WH")), "\n")

band_cov <- function(S, q, idx) {
  k <- length(idx); C <- matrix(0, k, k)
  for (a in seq_len(k)) for (b in seq_len(k)) {
    i <- min(idx[a], idx[b]); j <- max(idx[a], idx[b]); C[a, b] <- S[q + 1 + i - j, j]
  }
  C
}
walk_var <- function(C, q, lambda, m) {
  a <- -(-1)^(q - (0:(q - 1))) * choose(q, 0:(q - 1))
  out <- numeric(m)
  for (t in seq_len(m)) {
    cv <- drop(C %*% a); v <- drop(crossprod(a, cv)) + 1 / lambda
    C <- rbind(cbind(C[-1, -1, drop = FALSE], cv[-1]), c(cv[-1], v))
    out[t] <- v
  }
  out
}
rel <- function(x, y) max(abs(x - y) / y)
for (cfg in list(c(2, 1e3), c(3, 1e3), c(3, NA), c(2, NA))) {
  q <- cfg[[1]]
  f <- if (is.na(cfg[[2]])) WH(portfolio_mort$d, portfolio_mort$ec, q = q, verbose = 0) else
    WH(portfolio_mort$d, portfolio_mort$ec, q = q, lambda = cfg[[2]], verbose = 0)
  n <- length(f$y_hat); S <- ns$band_inverse_compact_cpp(f$R)
  for (side in c("left", "right")) for (m in c(1000, 2000)) {
    nd <- if (side == "left") (50 - m):94 else 50:(94 + m)
    p <- tryCatch(predict(f, newdata = nd), error = function(e) NULL)
    if (is.null(p)) { cat(sprintf("q=%d lambda %.3g %-5s m=%4d: predict refused\n", q, f$lambda, side, m)); next }
    ref <- sqrt(diag(vcov(p)))
    if (side == "right") {
      C <- band_cov(S, q, (n - q + 1):n); s_ext <- sqrt(walk_var(C, q, f$lambda, m)); r_ext <- ref[n + seq_len(m)]
    } else {
      C <- band_cov(S, q, q:1); s_ext <- sqrt(walk_var(C, q, f$lambda, m)); r_ext <- rev(ref[seq_len(m)])
    }
    s_obs <- sqrt(S[q + 1, ]); r_obs <- if (side == "right") ref[seq_len(n)] else ref[m + seq_len(n)]
    t_walk <- system.time(for (r in 1:20) walk_var(C, q, f$lambda, m))[["elapsed"]] / 20
    cat(sprintf("q=%d lambda %.3g %-5s m=%4d | walk vs vcov: extrapolated %.1e, observed (selected inverse of the fit) %.1e | R loop %.1f ms\n",
                q, f$lambda, side, m, rel(s_ext, r_ext), rel(s_obs, r_obs), 1e3 * t_walk))
  }
}
