# Time of predict() in the two regimes of the 2D extrapolation variance, and output_to_df() snapshot.
# Argument: file where the output_to_df() results are saved (compared across versions by the caller).
library(WH)
out <- commandArgs(trailingOnly = TRUE)[[1]]
fit2 <- suppressWarnings(WH(portfolio_LTC$d, portfolio_LTC$ec, lambda = c(1e3, 1), verbose = 0))
t_far <- sapply(1:2, \(i) system.time(p_far <<- predict(fit2, newdata = list(age = 70:149, duration = 0:39)))[["elapsed"]])
set.seed(1); d <- matrix(rpois(4000, 50), 100, 40, dimnames = list(1:100, 1:40)); ec <- d * 0 + 1000
big <- WH(d, ec, lambda = c(100, 100), verbose = 0)
t_big <- system.time(p_big <- predict(big, newdata = list(1:110, 1:45)))[["elapsed"]]
cat(sprintf("WH %s | predict 30x15 -> 80x40: %.2f s, %.2f s | predict 100x40 -> 110x45: %.2f s\n",
            format(packageVersion("WH")), t_far[1], t_far[2], t_big))
fit1 <- WH(portfolio_mort$d, portfolio_mort$ec, lambda = 1e2, verbose = 0)
reg1 <- WH(y = log(portfolio_mort$d / portfolio_mort$ec), wt = portfolio_mort$d, lambda = 1e2, verbose = 0)
saveRDS(list(output_to_df(fit1), output_to_df(predict(fit1, newdata = 40:99)), output_to_df(reg1), output_to_df(fit2),
             output_to_df(predict(fit2, newdata = list(age = 60:109, duration = 0:19)), "age", "duration"),
             std_far = p_far$std_y_pred, std_big = p_big$std_y_pred), out)
