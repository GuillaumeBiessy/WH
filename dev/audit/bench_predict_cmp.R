a <- commandArgs(trailingOnly = TRUE)
old <- readRDS(a[[1]]); base <- readRDS(a[[2]]); new <- readRDS(a[[3]])
cat("output_to_df identical, dev before / after, 5 objects:", identical(base[1:5], new[1:5]), "\n")
rel <- function(x, y) max(abs(x - y) / abs(y))
cat(sprintf("std_y_pred after against before: 80x40 %.1e, 110x45 %.1e | after against 2.0.0: 80x40 %.1e, 110x45 %.1e\n",
            rel(new$std_far, base$std_far), rel(new$std_big, base$std_big), rel(new$std_far, old$std_far), rel(new$std_big, old$std_big)))
