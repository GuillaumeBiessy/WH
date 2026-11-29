# Cases and version adapters of the performance comparison 1.1.2 / 2.0.0 / 3.0.0 / ressources actuarielles.
# Sourced by un_essai.R ; no package is loaded here.
#
# Cases (decided with the author on 2026-11-29, see the note documentation/perf-3.0.0/) :
#   mort1d    portfolio_mort, ages 50-94 (45 cells), extrapolated to ages 20-110 (91 positions)
#   ltc2d     portfolio_LTC, ages 70-99 x durations 0-14 (450 cells), extrapolated to 60-110 x 0-19 (1 020)
#   hmd2d     HMD France, total population, ages 0-99 x years 1985-2024 (4 000 cells),
#             extrapolated to ages 0-110 x years 1985-2044 (6 660)
#   hmdpetit  HMD France, ages 50-99 x years 1995-2024 (1 500 cells), extrapolated to 50-110 x 1995-2044 (3 050)
#   sim       simulated 100 x 40 grid of dev/bench/bench.R, extrapolated to 110 x 45 (the case of NEWS.md)
# Regression inputs : y = log(d / ec), wt = d, y = -20 where d = 0 (weight 0), as in the 1.1.2 examples.

lire_hmd <- function(dossier, ages, annees) {
  lire <- function(f) {
    t <- utils::read.table(file.path(dossier, f), skip = 2, header = TRUE, stringsAsFactors = FALSE)
    t <- t[t$Year %in% annees & t$Age %in% as.character(ages), ]
    m <- matrix(NA_real_, length(ages), length(annees), dimnames = list(age = ages, year = annees))
    m[cbind(match(as.integer(t$Age), ages), match(t$Year, annees))] <- t$Total
    if (anyNA(m)) stop("HMD file ", f, " misses cells")
    m
  }
  list(d = lire("Deaths_1x1.txt"), ec = lire("Exposures_1x1.txt"))
}

sim2 <- function(n1, n2, seed = 1) { # copied from dev/bench/bench.R
  set.seed(seed)
  x <- seq_len(n1); z <- seq_len(n2)
  eta <- outer(-6 + 0.08 * x, 0.3 * exp(-z / 5), "+")
  ec <- matrix(runif(n1 * n2, 50, 500), n1, n2)
  d <- matrix(rpois(n1 * n2, ec * exp(eta)), n1, n2)
  dimnames(d) <- dimnames(ec) <- list(x, z); list(d = d, ec = ec)
}

donnees_cas <- function(cas, racine, hmd) {
  e <- new.env()
  out <- switch(cas,
    mort1d = {
      load(file.path(racine, "data", "portfolio_mort.rda"), envir = e)
      c(e$portfolio_mort, list(new = 20:110))
    },
    ltc2d = {
      load(file.path(racine, "data", "portfolio_LTC.rda"), envir = e)
      c(e$portfolio_LTC, list(new = list(60:110, 0:19)))
    },
    hmd2d = c(lire_hmd(hmd, 0:99, 1985:2024), list(new = list(0:110, 1985:2044))),
    hmdpetit = c(lire_hmd(hmd, 50:99, 1995:2024), list(new = list(50:110, 1995:2044))),
    sim = c(sim2(100, 40), list(new = list(1:110, 1:45))),
    stop("unknown case ", cas))
  out$dim <- if (is.null(dim(out$d))) 1L else 2L
  out$y <- log(out$d / out$ec); out$y[out$d == 0] <- -20
  out$wt <- out$d
  out
}

# Extended grid for the zero-weight extrapolation of the dense witness
grille_etendue <- function(D) {
  if (D$dim == 1) {
    y <- setNames(rep(-20, length(D$new)), D$new); wt <- y * 0
    i <- match(names(D$y), names(y)); y[i] <- D$y; wt[i] <- D$wt
  } else {
    y <- matrix(-20, length(D$new[[1]]), length(D$new[[2]]),
                dimnames = list(D$new[[1]], D$new[[2]])); wt <- y * 0
    i <- match(rownames(D$y), rownames(y)); j <- match(colnames(D$y), colnames(y))
    y[i, j] <- D$y; wt[i, j] <- D$wt
  }
  list(y = y, wt = wt)
}

# Dense witness : W_H functions of WH_1.r / WH_2.r, ressources-actuarielles.net, taken verbatim,
# except, in WH_1.r, the three graphic lines (par / plot) and the top-level data import and call.
charger_temoin <- function(dossier) {
  l1 <- readLines(file.path(dossier, "WH_1.r"), encoding = "latin1", warn = FALSE)
  l2 <- readLines(file.path(dossier, "WH_2.r"), encoding = "latin1", warn = FALSE)
  debut <- grep("^W_H=function", l1); fin <- grep("^#Import", l1) - 2
  corps <- l1[debut:fin]
  graph <- grep("^\\s*(par|plot)\\(", corps)
  if (length(graph) != 3) stop("WH_1.r : 3 graphic lines expected, found ", length(graph))
  e1 <- new.env(); e2 <- new.env()
  eval(parse(text = corps[-graph]), envir = e1)
  eval(parse(text = l2), envir = e2)
  list(e1 = e1, e2 = e2)
}

temoin <- function(T, D, y, wt, lambda, q = 2) {
  if (D$dim == 1) {
    T$e1$W_H(matrix(y), matrix(wt), q, lambda)
    as.vector(T$e1$Tlisse)
  } else {
    as.vector(T$e2$W_H(unname(y), unname(wt), q, q, lambda[[1]], lambda[[2]]))
  }
}

# Version adapters. v = "1.1.2" (WH_1d / WH_2d), "2.0.0" or "3.0.0" (WH)
ajuster <- function(v, D, lambda = NULL, reg = FALSE) {
  if (v == "1.1.2") {
    f <- if (D$dim == 1) WH::WH_1d else WH::WH_2d
    a <- if (reg) list(y = D$y, wt = D$wt) else list(d = D$d, ec = D$ec)
    if (!is.null(lambda)) a$lambda <- lambda
    do.call(f, c(a, list(quiet = TRUE)))
  } else {
    a <- if (reg) list(y = D$y, wt = D$wt) else list(d = D$d, ec = D$ec)
    if (!is.null(lambda)) a$lambda <- lambda
    do.call(WH::WH, c(a, list(verbose = 0)))
  }
}
