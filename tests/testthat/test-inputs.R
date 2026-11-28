# Inputs refused with an explicit message (WH 2.0.0 failed with cryptic errors, or not at all).

d <- portfolio_mort$d; ec <- portfolio_mort$ec

test_that("missing, infinite or negative observations are refused", {

  d_na <- d; d_na[3] <- NA
  expect_error(WH(d_na, ec, verbose = 0), "d should not contain missing or infinite values")
  ec_inf <- ec; ec_inf[3] <- Inf
  expect_error(WH(d, ec_inf, verbose = 0), "ec should not contain missing or infinite values")
  d_neg <- d; d_neg[3] <- - 1
  expect_error(WH(d_neg, ec, verbose = 0), "d should not contain negative values")
  expect_error(WH(y = log(d / ec), wt = - d, verbose = 0), "wt should not contain negative values")
})

test_that("events without exposure are refused", {

  ec_0 <- ec; ec_0[3] <- 0
  expect_error(WH(d, ec_0, verbose = 0), "ec should be positive wherever d is positive")
  expect_error(WH(d, ec_0, reg = TRUE, verbose = 0), "ec should be positive wherever d is positive")
})

test_that("a missing observation is refused on a positive weight, accepted on a zero weight", {

  y <- log(d / ec); y[3] <- NA
  expect_error(WH(y = y, wt = d, verbose = 0), "y should be finite wherever wt is positive")
  wt <- d; wt[3] <- 0
  expect_no_error(WH(y = y, wt = wt, verbose = 0))
})

test_that("smoothing parameters, penalization order and dimensions are checked", {

  expect_error(WH(d, ec, lambda = NA_real_, verbose = 0), "lambda should only have positive elements")
  expect_error(WH(d, ec, lambda = Inf, verbose = 0), "lambda should only have positive elements")
  expect_error(WH(d, ec, lambda = - 1, verbose = 0), "lambda should only have positive elements")
  expect_error(WH(d, ec, lambda = c(1, 1), verbose = 0), "lambda should be of length 1")
  expect_error(WH(d, ec, q = 1.5, verbose = 0), "q should be an integer vector")
  expect_error(WH(d[1:2], ec[1:2], q = 2, verbose = 0), "more than q data points")
  expect_error(WH(d, ec, criterion = "AICc", verbose = 0), "criterion should be one of")
  arr <- array(1, c(3, 3, 3))
  expect_error(WH(arr, arr, verbose = 0), "only handles smoothing in 1 or 2 dimensions")
})

test_that("every validation message of WH() and predict() is reachable", {

  y <- log(pmax(d, 1) / ec); m <- portfolio_LTC$d; mec <- portfolio_LTC$ec; ym <- log(pmax(m, 1) / mec)
  fit1 <- WH(d, ec, verbose = 0); fit2 <- WH(m, mec, verbose = 0)
  cases <- list(
    list(quote(WH()), "An observation vector .either d or y. must be supplied"),
    list(quote(WH(d, ec, y = y)), "Only one observation vector"),
    list(quote(WH(d, reg = TRUE)), "Either y or both d and ec required in the regression framework"),
    list(quote(WH(y = y)), "Either wt or d needs to be supplied in the regression framework"),
    list(quote(WH(y = y, wt = d, reg = FALSE)), "d required in the maximum likelihood framework"),
    list(quote(WH(d)), "ec required in the maximum likelihood framework"),
    list(quote(WH(as.character(d), ec)), "d should be a numeric vector"),
    list(quote(WH(d, as.character(ec))), "ec should be a numeric vector"),
    list(quote(WH(d, ec[-1])), "Dimensions of d and ec must match"),
    list(quote(WH(as.character(d), ec, reg = TRUE)), "d should be a numeric vector"),
    list(quote(WH(d, as.character(ec), reg = TRUE)), "ec should be a numeric vector"),
    list(quote(WH(d, ec[-1], reg = TRUE)), "Length of d and ec must match"),
    list(quote(WH(y = as.character(y), wt = d)), "y should be a numeric vector"),
    list(quote(WH(y = y, wt = as.character(d))), "wt should be a numeric vector"),
    list(quote(WH(y = y, wt = d[-1])), "Length of y and wt must match"),
    list(quote(WH(m, c(mec))), "ec should be a numeric matrix"),
    list(quote(WH(m, mec[-1, ])), "Dimensions of d and ec must match"),
    list(quote(WH(m, c(mec), reg = TRUE)), "ec should be a numeric matrix"),
    list(quote(WH(m, mec[-1, ], reg = TRUE)), "Dimensions of d and ec must match"),
    list(quote(WH(y = ym, wt = c(m))), "wt should be a numeric matrix"),
    list(quote(WH(y = ym, wt = m[-1, ])), "Dimensions of y and wt must match"),
    list(quote(WH(d, ec, criterion = c("AIC", "BIC"))), "criterion should be one of"),
    list(quote(WH(d, ec, q = 0)), "q should be an integer vector of length 1"),
    list(quote(WH(m, mec, lambda_start_ratio = 1)), "lambda_start_ratio should be a number strictly between 0 and 1"),
    list(quote(predict(fit1, newdata = "a")), "newdata should be a vector"),
    list(quote(predict(fit2, newdata = list(70:110))), "newdata should be a list with two elements"),
    list(quote(predict.WH_1d(fit2, newdata = 1)), "object must be of class WH_1d"),
    list(quote(predict.WH_2d(fit1, newdata = list(1, 1))), "object must be of class WH_2d"),
    list(quote(output_to_df(1)), "object must be of class WH_1d or WH_2d"),
    list(quote(output_to_df(fit1, dim1 = c("a", "b"))), "should be of length 1"))
  for (cs in cases) expect_error(eval(cs[[1]]), cs[[2]], info = deparse(cs[[1]]))
})

test_that("extrapolation needs a regular grid of observations", {

  fit_irr <- WH(d[-3], ec[-3], verbose = 0)  # positions 50, 51, 53, ...: not equally spaced
  expect_error(predict(fit_irr, newdata = 95:100), "Extrapolation requires equally spaced observation positions")
})

test_that("orders q > 3 are fitted with a warning, unless verbose = 0", {

  y <- log(pmax(d, 1) / ec)
  expect_warning(WH(y = y, wt = d, q = 4, lambda = 1e3, verbose = 1), "q > 3 are not recommended")
  expect_no_warning(WH(y = y, wt = d, q = 4, lambda = 1e3, verbose = 0))
})
