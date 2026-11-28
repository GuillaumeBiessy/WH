# Starting smoothing parameters of a 2D selection on tables with empty cells: the rule of WH 2.1 (target share
# capped at half the share of observed cells) against the rule of ebmcd (find_starting_lambda of
# ebmcd/R/ebmcd-fit.R: root of the same averaged shrinkage, clamped to the end of the search interval when the
# target is out of reach), with the ratio of WH (0.2) and with the one of ebmcd (0.5), and a hybrid (root when it
# exists, as 2.0.0, else the cap). For each table: starting lambda, evaluations of the criterion, selected lambda,
# effective degrees of freedom and REML, each rule against the current one.
#
# Usage, from the package root, under the gate-lock-r lock:
#   Rscript dev/start-lambda/depart_ebmcd.R > dev/start-lambda/resultats/depart_ebmcd-<date>.txt 2>&1

pkgbuild::compile_dll(".", debug = FALSE, quiet = TRUE)
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = FALSE, quiet = TRUE, compile = FALSE))
ns <- asNamespace("WH")
cat(R.version.string, "\n")
current <- get("find_starting_lambda", ns)
lo <- wh_log_lambda_interval[[1]]; hi <- wh_log_lambda_interval[[2]]

one_dim <- function(wt, dp, ratio, rule) {
  f <- function(x) mean(wt / (wt + exp(x) * dp)) - ratio
  share <- mean(wt > 0)
  if (rule == "ebmcd") {                       # clamp to the interval, never an error
    if (f(lo) <= 0) return(exp(lo))
    if (f(hi) >= 0) return(exp(hi))
    return(exp(stats::uniroot(f, c(lo, hi), tol = 1e-12)$root))
  }
  if (rule == "hybrid") {                      # 2.0.0 whenever its root exists, else the cap
    r <- tryCatch(exp(stats::uniroot(f, wh_log_lambda_interval, extendInt = "downX")$root), error = function(e) NULL)
    if (!is.null(r)) return(r)
    return(current(wt, dp, ratio))
  }
  stop("rule")
}
make_rule <- function(rule, ratio) function(wt, diag_P, lambda_start_ratio) {
  dim(wt) <- NULL
  c(one_dim(wt, diag_P[[1]], ratio, rule), one_dim(wt, diag_P[[2]], ratio, rule))
}
rules <- list(
  "WH 2.1 (cap, 0.2)" = current,
  "ebmcd clamp, 0.2" = make_rule("ebmcd", 0.2),
  "ebmcd clamp, 0.5" = make_rule("ebmcd", 0.5),
  "hybrid, 0.2" = make_rule("hybrid", 0.2))

d <- portfolio_LTC$d; ec <- portfolio_LTC$ec; y <- log(pmax(d, 1) / ec)
run <- function(empty_share, ml) {
  set.seed(2); empty <- sample(length(d), round(empty_share * length(d)))
  wt <- d; wt[empty] <- 0; d0 <- d; ec0 <- ec; d0[empty] <- 0; ec0[empty] <- 0
  cat(sprintf("\n== %s, %.0f %% of empty cells (%d observed of %d)\n", if (ml) "Poisson" else "regression",
              100 * empty_share, sum((if (ml) ec0 else wt) > 0), length(d)))
  base <- NULL
  for (nm in names(rules)) {
    assignInNamespace("find_starting_lambda", rules[[nm]], ns)
    start <- NULL
    tr <- function(wt, diag_P, lambda_start_ratio) { s <- rules[[nm]](wt, diag_P, lambda_start_ratio); start <<- s; s }
    assignInNamespace("find_starting_lambda", tr, ns)
    w <- character()
    fit <- withCallingHandlers(
      tryCatch(if (ml) WH(d0, ec0, verbose = 0) else WH(y = y, wt = wt, verbose = 0), error = function(e) conditionMessage(e)),
      warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
    if (is.character(fit)) { cat(sprintf("  %-20s start %s | ERROR %s\n", nm, paste(format(start, digits = 3), collapse = ", "), fit)); next }
    edf <- sum(fit$edf); reml <- fit$diagnosis$REML
    if (is.null(base)) base <- list(edf = edf, reml = reml)
    cat(sprintf("  %-20s start %-20s | evals %3d (failed %d) | lambda %-20s | edf %8.4f (gap %+.1e) | REML %.6f (gap %+.1e)%s\n",
                nm, paste(format(start, digits = 3), collapse = ", "), fit$convergence$outer$evaluations,
                fit$convergence$outer$failed_evaluations, paste(format(fit$lambda, digits = 4), collapse = ", "),
                edf, edf - base$edf, reml, reml - base$reml, if (length(w)) paste(" | warnings:", paste(unique(w), collapse = " / ")) else ""))
  }
  assignInNamespace("find_starting_lambda", current, ns)
}
for (ml in c(FALSE, TRUE)) for (s in c(0, 0.3, 0.5, 0.65, 0.75, 0.85, 0.95)) run(s, ml)
