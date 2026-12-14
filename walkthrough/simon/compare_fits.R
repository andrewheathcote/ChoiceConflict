## Compare two fits' group-level summaries (the group-diagnostics.csv files that diagnose_fit.R writes). No sampling.
##   Rscript walkthrough/simon/compare_fits.R <new dir> <reference dir> [out.csv]
## For each of the 8 group means and 36 distinct covariance entries: the difference in posterior means, divided by the
## pooled posterior SD (sqrt of the mean of the two variances) and by the combined Monte Carlo standard error
## (sqrt of the summed squared MCSEs), and the ratio of posterior SDs. Descriptive only: the 44 rows are neither
## independent nor an equivalence test, and MCSE-based ratios are optimistic when chains are not fully stationary.
## As compare_fits.py and compare_current.py of the Codex review (14 December 2026).
a <- commandArgs(TRUE); if (length(a) < 2) stop("usage: compare_fits.R <new dir> <reference dir> [out.csv]")
rd <- function(d) read.csv(file.path(d, "group-diagnostics.csv"), stringsAsFactors = FALSE)
N <- rd(a[1]); O <- rd(a[2]); stopifnot(setequal(N$variable, O$variable)); O <- O[match(N$variable, O$variable), ]
X <- data.frame(variable = N$variable, new_mean = N$mean, reference_mean = O$mean, difference = N$mean - O$mean,
                over_pooled_sd = (N$mean - O$mean) / sqrt((N$sd^2 + O$sd^2) / 2),
                over_combined_mcse = (N$mean - O$mean) / sqrt(N$mcse_mean^2 + O$mcse_mean^2),
                sd_ratio = N$sd / O$sd, new_rhat = N$rhat, reference_rhat = O$rhat, new_ess_bulk = N$ess_bulk,
                reference_ess_bulk = O$ess_bulk)
if (length(a) > 2) write.csv(X, a[3], row.names = FALSE)
cat("Mechanism coordinates (sampled scale; not natural-scale population effects):\n")
print(X[X$variable %in% c("mu:v_iMd", "mu:s_iMd"), c("variable", "new_mean", "reference_mean", "over_pooled_sd", "over_combined_mcse", "sd_ratio")],
      row.names = FALSE, digits = 4)
cat(sprintf("\nLargest |difference| / pooled SD over all %d group quantities: %.3f (%s)\n", nrow(X),
            max(abs(X$over_pooled_sd)), X$variable[which.max(abs(X$over_pooled_sd))]))
