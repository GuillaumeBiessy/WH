# Prototype : sélection de lambda par Fellner-Schall et Newton dans l'algèbre bande de WH,
# mesurée contre optim (Brent en 1D, Nelder-Mead en 2D), le chemin actuel de WH_outer.
#   Rscript dev/proto-lambda/proto_lambda.R <bibliothèque où WH dev est installé> <dossier de sortie>
# Le critère est celui de WH (compute_REML, LAML en vraisemblance), les ajustements à lambda fixé
# sont ceux de WH (fit_WH_fixed_lambda_ml / _reg) : seul l'algorithme de sélection change.
# Bras :
#   optim     : optimize / optim Nelder-Mead, exactement comme WH_outer (contrôlé contre WH()).
#   fs        : Fellner-Schall (Wood & Fasiolo 2017), sans terme dW / dlambda, comme FS_update de WHfull.
#   newton_fd : Newton sur log(lambda), gradient analytique en bande, hessien par différences finies
#               du gradient (d ajustements de plus par itération) ; mémoire O(p q).
#   newton_ex : Newton au hessien exact de WHfull (compute_derivatives_*_vanilla), V dense :
#               mémoire O(p^2), référence de nombre d'itérations seulement.
#   bfgs      : optim(method = "BFGS") avec le gradient analytique en bande.
# Prototype jetable : rien ici n'entre dans le paquet.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[[1]]
out_dir <- if (length(args) >= 2) args[[2]] else "."
library(WH, lib.loc = lib)
ns <- asNamespace("WH")
for (f in c("get_model_matrices", "combine_lambda_P", "combine_P_compact", "fit_WH_fixed_lambda_ml",
            "fit_WH_fixed_lambda_reg", "compute_REML", "get_l_sat", "get_tXWz_reg", "get_edf_tot",
            "band_inverse_compact_cpp", "backsolve2", "get_omega_pos", "find_starting_lambda",
            "init_y_hat", "compact_to_tri", "wh_log_lambda_interval", "wh_edge_tol"))
  assign(f, get(f, ns))

# Produit d'une matrice symétrique bande compacte (format de WH : C[q + 1 - k, j] = A[j - k, j]) par y
band_mv <- function(C, y) {
  q <- nrow(C) - 1; p <- ncol(C); y <- c(y)
  z <- C[q + 1, ] * y
  for (k in seq_len(q)) {
    off <- C[q + 1 - k, (k + 1):p]
    z[(k + 1):p] <- z[(k + 1):p] + off * y[1:(p - k)]
    z[1:(p - k)] <- z[1:(p - k)] + off * y[(k + 1):p]
  }
  z
}
# tr(A B) pour deux matrices symétriques bande compactes de même largeur
band_tr <- function(A, B) sum(A[nrow(A), ] * B[nrow(B), ]) + 2 * sum(A[-nrow(A), ] * B[-nrow(B), ])

# Problème de lissage, préparé comme WH_outer (transposition automatique comprise) ----
make_problem <- function(d = NULL, ec = NULL, y = NULL, wt = NULL, q = 2) {
  reg <- is.null(d)
  target <- if (reg) y else d
  dims <- if (is.null(dim(target))) 1 else 2
  n <- if (dims == 1) length(target) else dim(target)
  q <- rep(q, length.out = dims)
  if (dims == 2 && (q[[2]] + 1) * n[[1]] > (q[[1]] + 1) * n[[2]]) {
    if (reg) { y <- t(y); wt <- t(wt) } else { d <- t(d); ec <- t(ec) }
    n <- rev(n); q <- rev(q)
  }
  mm <- get_model_matrices(n, q)
  pb <- list(reg = reg, dims = dims, n = n, q = q, P = mm$P, s = mm$s, d = d, ec = ec, y = y, wt = wt)
  if (reg) {
    pb$tXWz <- get_tXWz_reg(y, wt); pb$n_pos <- sum(wt != 0)
  } else {
    pb$off <- ifelse(ec == 0, -Inf, log(ec)); pb$n_pos <- sum(ec != 0)
  }
  # composantes de la pénalité, chacune au format compact de la pénalité combinée
  pb$Pk <- if (dims == 1) list(pb$P) else
    list(combine_P_compact(list(pb$P[[1]], 0 * pb$P[[2]])), combine_P_compact(list(0 * pb$P[[1]], pb$P[[2]])))
  pb$start <- if (dims == 2) {
    diag_P <- list(rep(pb$P[[1]][nrow(pb$P[[1]]), ], n[[2]]), rep(pb$P[[2]][nrow(pb$P[[2]]), ], each = n[[1]]))
    w0 <- if (reg) wt else exp(init_y_hat(d, pb$off) + pb$off)
    find_starting_lambda(w0, diag_P, 0.2)
  } else {
    w0 <- if (reg) wt else exp(init_y_hat(d, pb$off) + pb$off)
    find_starting_lambda(w0, pb$P[nrow(pb$P), ], 0.2)
  }
  pb
}

# Évaluateur : un ajustement à lambda fixé, avec ses compteurs ----
make_evaluator <- function(pb, tol_dev = .Machine$double.eps^.5) {
  env <- new.env()
  env$n_fit <- 0; env$n_chol <- 0; env$n_taka <- 0; env$eta_start <- NULL; env$cache <- NULL
  fit_at <- function(rho) {
    if (!is.null(env$cache) && identical(env$cache$rho, rho)) return(env$cache)
    lambda <- exp(rho)
    lambda_P <- combine_lambda_P(lambda, pb$P)
    fit <- tryCatch(if (pb$reg) {
      fit_WH_fixed_lambda_reg(y = pb$y, wt = pb$wt, tXWz = pb$tXWz, lambda_P = lambda_P, q = pb$q, lambda = lambda)
    } else {
      fit_WH_fixed_lambda_ml(d = pb$d, off = pb$off, lambda_P = lambda_P, q = pb$q, lambda = lambda,
                             verbose = 0, tol_dev = tol_dev, eta_start = env$eta_start, step_halving = TRUE)
    }, error = function(e) if (grepl("dpbtrf", conditionMessage(e))) NULL else stop(e))
    env$n_fit <- env$n_fit + 1
    env$n_chol <- env$n_chol + if (pb$reg) 1 else if (is.null(fit)) 1 else fit$iterations
    if (is.null(fit)) return(list(rho = rho, crit = Inf))
    if (!pb$reg) env$eta_start <- fit$y_hat
    l_sat <- if (pb$reg) get_l_sat(n = pb$n_pos) else 0
    fit$crit <- compute_REML(dev = fit$dev, pen = fit$pen, p = pb$n, q = pb$q, s = pb$s, lambda = lambda,
                             R = fit$R, l_sat = l_sat)
    fit$rho <- rho; fit$lambda <- lambda; fit$lambda_P <- lambda_P
    env$cache <- fit
    fit
  }
  # Dérivées premières du critère en log(lambda), en bande : tr(V lambda_k P_k) par l'inverse
  # sélective de Takahashi, terme dW / drho par diag(V) et une résolution bande par dimension.
  grad_at <- function(rho, with_w = TRUE) {
    fit <- fit_at(rho)
    if (!is.finite(fit$crit)) return(list(fit = fit, grad = rep(NA_real_, length(rho))))
    lambda <- fit$lambda
    Vb <- band_inverse_compact_cpp(fit$R); env$n_taka <- env$n_taka + 1
    diag_V <- Vb[nrow(Vb), ]
    d_log_det_S <- if (pb$dims == 1) pb$n - pb$q else
      vapply(get_omega_pos(pb$s, list(lambda[[1]] * pb$s[[1]], lambda[[2]] * pb$s[[2]])), sum, 0)
    beta <- c(fit$y_hat)
    w <- if (pb$reg) NULL else exp(beta + c(pb$off))
    grad <- numeric(pb$dims); fs <- numeric(pb$dims)
    for (k in seq_len(pb$dims)) {
      lPk <- lambda[[k]] * pb$Pk[[k]]
      tr_k <- band_tr(Vb, lPk)
      d_Dp <- lambda[[k]] * fit$RESS[[k]]
      term_w <- 0
      if (!pb$reg && with_w) {
        d_beta <- - backsolve2(fit$R, band_mv(lPk, beta))
        term_w <- sum(w * d_beta * diag_V)
      }
      grad[[k]] <- (d_Dp + tr_k + term_w - d_log_det_S[[k]]) / 2
      fs[[k]] <- (d_log_det_S[[k]] - tr_k) / fit$RESS[[k]]   # mise à jour de Fellner-Schall
    }
    list(fit = fit, grad = grad, fs = fs)
  }
  # Hessien exact de WHfull (vanilla), V dense : O(p^2) en mémoire, référence seulement
  hess_exact <- function(rho) {
    fit <- fit_at(rho); lambda <- fit$lambda
    Rt <- compact_to_tri(fit$R); V <- chol2inv(Rt)
    beta <- c(fit$y_hat); w <- if (pb$reg) NULL else exp(beta + c(pb$off))
    dims <- pb$dims
    lPk <- lapply(seq_len(dims), \(k) lambda[[k]] * pb$Pk[[k]])
    lPb <- lapply(lPk, band_mv, y = beta)
    d_beta <- lapply(lPb, \(x) - backsolve2(fit$R, x))
    # produit à gauche, lambda_k P_k V, comme get_prod_P_V_wrap de WHfull : il se combine avec diag(dw) V
    VlP <- lapply(lPk, \(C) { A <- compact_to_tri(C); A <- A + t(A) - diag(diag(A)); A %*% V })
    d_Dp <- lambda * unlist(fit$RESS)
    d2_Dp <- diag(d_Dp, dims) + 2 * outer(seq_len(dims), seq_len(dims), Vectorize(\(i, j) sum(d_beta[[i]] * lPb[[j]])))
    d2_S <- if (dims == 1) matrix(0, 1, 1) else {
      om <- get_omega_pos(pb$s, list(lambda[[1]] * pb$s[[1]], lambda[[2]] * pb$s[[2]]))
      diag(vapply(om, sum, 0), 2) - outer(1:2, 1:2, Vectorize(\(i, j) sum(om[[i]] * om[[j]])))
    }
    if (pb$reg) {
      d2_V <- diag(vapply(VlP, \(M) sum(diag(M)), 0), dims) -
        outer(seq_len(dims), seq_len(dims), Vectorize(\(i, j) sum(VlP[[i]] * t(VlP[[j]]))))
      H <- d2_Dp / 2 + (d2_V - d2_S) / 2
    } else {
      diag_V <- diag(V)
      d_w <- lapply(d_beta, \(x) w * x)
      d2_beta <- matrix(list(), dims, dims); d2_w <- matrix(list(), dims, dims)
      for (i in seq_len(dims)) for (j in seq_len(dims)) {
        v1 <- d_w[[i]] * d_beta[[j]]
        vec <- v1 + band_mv(lPk[[i]], d_beta[[j]]) + band_mv(lPk[[j]], d_beta[[i]])
        d2b <- (if (i == j) d_beta[[j]] else 0) - backsolve2(fit$R, vec)
        d2_w[[i, j]] <- v1 + w * d2b
      }
      dHV <- lapply(seq_len(dims), \(k) d_w[[k]] * V + VlP[[k]])
      # comme WHfull : diag(tr(V lambda_k P_k)) + d2_w . diag V - tr(dHV_i dHV_j)
      d2_V <- diag(vapply(VlP, \(M) sum(diag(M)), 0), dims) +
        matrix(vapply(d2_w, \(x) sum(x * diag_V), 0), dims) -
        outer(seq_len(dims), seq_len(dims), Vectorize(\(i, j) sum(t(dHV[[i]]) * dHV[[j]])))
      H <- (d2_Dp + d2_V - d2_S) / 2
    }
    (H + t(H)) / 2
  }
  list(env = env, fit_at = fit_at, grad_at = grad_at, hess_exact = hess_exact)
}

lo <- wh_log_lambda_interval[[1]]; hi <- wh_log_lambda_interval[[2]]

# Bras optim : WH_outer tel quel
run_optim <- function(pb, tol_crit = .Machine$double.eps^.5, brent_tol = NULL) {
  ev <- make_evaluator(pb)
  f <- function(rho) ev$fit_at(rho)$crit
  rho <- if (pb$dims == 1) {
    if (is.null(brent_tol)) stats::optimize(f, wh_log_lambda_interval)$minimum else
      stats::optimize(f, wh_log_lambda_interval, tol = brent_tol)$minimum
  } else stats::optim(log(pb$start), f, control = list(reltol = tol_crit))$par
  list(rho = rho, ev = ev, iter = ev$env$n_fit)
}

# Boucle commune à FS et Newton : pas en log(lambda), bornes de WH, arrêt sur le critère
run_iter <- function(pb, method = c("fs", "newton_fd", "newton_ex"), tol_crit = .Machine$double.eps^.5,
                     max_iter = 200, h = 1e-4, max_step = 5, rho0 = log(pb$start), ev = make_evaluator(pb)) {
  method <- match.arg(method)
  rho <- rho0; old_crit <- Inf; it <- 0; status <- "max_iter"; n_fallback <- 0
  repeat {
    it <- it + 1
    g <- ev$grad_at(rho)
    crit <- g$fit$crit
    if (abs(old_crit - crit) < tol_crit * abs(crit)) { status <- "converged"; break }
    if (it > max_iter) break
    step <- if (method == "fs") log(pmax(g$fs, 1e-300)) - rho else {
      H <- if (method == "newton_ex") ev$hess_exact(rho) else {
        Hm <- sapply(seq_along(rho), \(k) {
          rk <- rho; rk[[k]] <- rk[[k]] + h
          (ev$grad_at(rk)$grad - g$grad) / h
        })
        Hm <- matrix(Hm, length(rho)); ev$fit_at(rho); (Hm + t(Hm)) / 2
      }
      ch <- tryCatch(chol(H), error = function(e) NULL)
      if (is.null(ch)) { n_fallback <- n_fallback + 1; log(pmax(g$fs, 1e-300)) - rho } else
        - backsolve(ch, backsolve(ch, g$grad, transpose = TRUE))
    }
    step <- pmax(-max_step, pmin(max_step, step))
    new_rho <- pmin(hi, pmax(lo, rho + step))
    # pas réduit de moitié tant que le critère monte (Newton seulement : FS est une itération de point fixe)
    if (method != "fs") {
      k <- 0
      while (ev$fit_at(new_rho)$crit > crit + 1e-12 * abs(crit) && k < 20) {
        k <- k + 1; new_rho <- rho + (new_rho - rho) / 2
      }
    }
    if (all(abs(new_rho - rho) < 1e-10)) { status <- "stalled_or_edge"; old_crit <- crit; break }
    rho <- new_rho; old_crit <- crit
  }
  list(rho = rho, ev = ev, iter = it, status = status, n_fallback = n_fallback)
}

# Hybride : Nelder-Mead / Brent comme aujourd'hui, puis Newton (hessien par différences) depuis son point
run_polish <- function(pb) {
  r1 <- run_optim(pb)
  r2 <- run_iter(pb, "newton_fd", rho0 = r1$rho, ev = r1$ev)
  r2$iter <- r1$iter + r2$iter
  r2
}

run_bfgs <- function(pb, tol_crit = .Machine$double.eps^.5) {
  ev <- make_evaluator(pb)
  f <- function(rho) ev$fit_at(pmin(hi, pmax(lo, rho)))$crit
  gr <- function(rho) ev$grad_at(pmin(hi, pmax(lo, rho)))$grad
  opt <- stats::optim(log(pb$start), f, gr, method = "L-BFGS-B", lower = lo, upper = hi,
                      control = list(factr = tol_crit / .Machine$double.eps))
  list(rho = opt$par, ev = ev, iter = opt$counts[["function"]], status = opt$message)
}

# Résumé d'un bras au lambda atteint : critère, gradient complet, edf ----
summarise <- function(name, case, res, pb, t_elapsed) {
  # évaluateur neuf, PIRLS serré : le résumé ne touche pas les compteurs du bras, et le critère de
  # deux bras se compare sans le bruit de la tolérance du PIRLS (1,5e-8 relatif par défaut)
  ev0 <- make_evaluator(pb, tol_dev = 1e-13)
  g <- ev0$grad_at(res$rho)
  data.frame(case = case, arm = name, lambda = paste(signif(exp(res$rho), 7), collapse = " / "),
             crit = g$fit$crit, grad_max = max(abs(g$grad)),
             sum_edf = get_edf_tot(g$fit$R, g$fit$wt),
             at_edge = any(res$rho <= lo + wh_edge_tol | res$rho >= hi - wh_edge_tol),
             iter = res$iter, fits = res$ev$env$n_fit, chol = res$ev$env$n_chol, taka = res$ev$env$n_taka,
             status = if (is.null(res$status)) "" else res$status,
             fallback = if (is.null(res$n_fallback)) 0 else res$n_fallback,
             ms = 1000 * t_elapsed)
}

time_arm <- function(fun, reps) {
  res <- fun()
  t <- system.time(for (i in seq_len(reps)) fun())[["elapsed"]] / reps
  list(res = res, t = t)
}

# Définitions seules quand un autre script source celui-ci (checks_lambda.R)
if (!identical(Sys.getenv("PROTO_LAMBDA_DEFS_ONLY"), "1")) {

# Cas ----
sim2 <- function(n1, n2, seed = 1) {   # repris de dev/bench/bench.R
  set.seed(seed)
  x <- seq_len(n1); z <- seq_len(n2)
  eta <- outer(-6 + 0.08 * x, 0.3 * exp(-z / 5), "+")
  ec <- matrix(runif(n1 * n2, 50, 500), n1, n2)
  d <- matrix(rpois(n1 * n2, ec * exp(eta)), n1, n2)
  list(d = d, ec = ec)
}
set.seed(2)
x1 <- 0:59; ec_lin <- rep(5e3, 60)
d_lin <- rpois(60, ec_lin * exp(-6 + 0.07 * x1))             # log-taux linéaire : lambda -> infini
d_lin2 <- outer(-6 + 0.07 * (0:29), rep(0, 15), "+")
ec_lin2 <- matrix(2e3, 30, 15)
d_lin2 <- matrix(rpois(450, ec_lin2 * exp(d_lin2)), 30, 15)   # 2D : linéaire en durée -> lambda_2 au bord
s46 <- sim2(60, 30); s100 <- sim2(100, 40)
y_ltc <- log(pmax(portfolio_LTC$d, 0.5) / portfolio_LTC$ec); w_ltc <- portfolio_LTC$d
y_mort <- log(pmax(portfolio_mort$d, 0.5) / portfolio_mort$ec); w_mort <- portfolio_mort$d

cases <- list(
  mort_ml   = list(d = portfolio_mort$d, ec = portfolio_mort$ec),
  mort_reg  = list(y = y_mort, wt = w_mort),
  mort_ml_q3 = list(d = portfolio_mort$d, ec = portfolio_mort$ec, q = 3),
  lin1d_ml  = list(d = d_lin, ec = ec_lin),
  LTC_ml    = list(d = portfolio_LTC$d, ec = portfolio_LTC$ec),
  LTC_reg   = list(y = y_ltc, wt = w_ltc),
  LTC_ml_q13 = list(d = portfolio_LTC$d, ec = portfolio_LTC$ec, q = c(1, 3)),
  lin2d_ml  = list(d = d_lin2, ec = ec_lin2),
  sim60x30  = list(d = s46$d, ec = s46$ec),
  sim100x40 = list(d = s100$d, ec = s100$ec))

if (length(args) >= 3) cases <- cases[strsplit(args[[3]], ",")[[1]]]  # sous-ensemble de cas, pour la mise au point
cat("R", R.version.string, "| WH", as.character(packageVersion("WH", lib.loc = lib)), "\n")
rows <- list()
for (nm in names(cases)) {
  cs <- cases[[nm]]; q <- if (is.null(cs$q)) 2 else cs$q; cs$q <- NULL
  pb <- do.call(make_problem, c(cs, list(q = q)))
  p <- prod(pb$n)
  reps <- if (p <= 500) 5 else if (p <= 2000) 2 else 1
  # calibration de l'instrument au départ : gradient analytique contre différences centrées du critère,
  # hessien exact contre différences du gradient analytique (PIRLS serré)
  evc <- make_evaluator(pb, tol_dev = 1e-13); r0 <- log(pb$start); hh <- 1e-4
  g0 <- evc$grad_at(r0)$grad
  g_fd <- vapply(seq_along(r0), \(k) { e <- replace(0 * r0, k, hh)
    (evc$fit_at(r0 + e)$crit - evc$fit_at(r0 - e)$crit) / (2 * hh) }, 0)
  H_fd <- sapply(seq_along(r0), \(k) { e <- replace(0 * r0, k, hh)
    (evc$grad_at(r0 + e)$grad - evc$grad_at(r0 - e)$grad) / (2 * hh) })
  H_ex <- if (p <= 2000) evc$hess_exact(r0) else NA
  cat(sprintf("%-10s calibration : |grad - FD| / |grad| = %.1e ; |H_ex - FD| / |H| = %s\n", nm,
              max(abs(g0 - g_fd)) / max(abs(g0)),
              if (p <= 2000) sprintf("%.1e", max(abs(H_ex - H_fd)) / max(abs(H_fd))) else "-"))
  arms <- list(
    optim = \() run_optim(pb),
    fs = \() run_iter(pb, "fs"),
    newton_fd = \() run_iter(pb, "newton_fd"),
    optim_newton = \() run_polish(pb),
    bfgs = \() run_bfgs(pb))
  if (p <= 2000) arms$newton_ex <- \() run_iter(pb, "newton_ex")
  if (pb$dims == 1) arms$optim_tight <- \() run_optim(pb, brent_tol = 1e-10)
  for (a in names(arms)) {
    tm <- tryCatch(time_arm(arms[[a]], reps), error = function(e) { message(nm, " ", a, ": ", conditionMessage(e)); NULL })
    if (is.null(tm)) next
    rows[[length(rows) + 1]] <- summarise(a, nm, tm$res, pb, tm$t)
    cat(sprintf("%-10s %-11s done\n", nm, a))
  }
  # contrôle de l'instrument : le bras optim reproduit WH()
  o <- suppressWarnings(do.call(WH, c(cs, list(q = q, verbose = 0))))
  r_opt <- Filter(\(r) r$case == nm && r$arm == "optim", rows)[[1]]
  cat(sprintf("  contrôle %s : lambda WH() = %s, bras optim = %s\n", nm,
              paste(signif(o$lambda, 7), collapse = " / "), r_opt$lambda))
}
res <- do.call(rbind, rows)
res$d_crit <- ave(res$crit, res$case, FUN = \(x) x - min(x))
res$d_edf <- ave(seq_len(nrow(res)), res$case, FUN = \(i) res$sum_edf[i] - res$sum_edf[i][which.min(res$crit[i])])
options(width = 250)
print(res[, c("case", "arm", "lambda", "d_crit", "grad_max", "sum_edf", "d_edf", "at_edge", "iter", "fits",
              "chol", "taka", "status", "fallback", "ms")], digits = 4, row.names = FALSE)
write.csv(res, file.path(out_dir, "proto_lambda_results.csv"), row.names = FALSE)
}
