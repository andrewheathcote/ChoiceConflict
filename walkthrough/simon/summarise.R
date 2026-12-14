## A small numerical companion to the figure: the Simon effect in the data and in the three sets of archived predictives
## (full RDM_ViSi, Vi = 0, Si = 0). Base R only, no simulation; reads the same files as the redraw.
##   Rscript walkthrough/simon/summarise.R            writes walkthrough/simon/output/summary_simon.csv
## Statistics are pooled over participants, as in the figure: for each predictive draw, all 518 participants' simulated
## trials are pooled and the statistic computed; the table gives the median and the 2.5% and 97.5% quantiles of the
## statistic over the 100 draws. Congruent = colour and position name the same response (RS == IS).
##   acc         proportion correct
##   rt_correct  mean correct RT (s);  rt_error  mean error RT (s)
##   effect rows incongruent minus congruent
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
CODE <- normalizePath(file.path(HERE, "..", "..", "code"), mustWork = TRUE)
source(file.path(CODE, "config.R"))
dat <- spec_dat(read_spec("Simon_RDM_ViSi")); lb <- "Simon_RDM_ViSi_jm"
stats <- function(d) {
  ok <- d$R == d$RS; con <- d$RS == d$IS
  s <- function(w) c(acc = mean(ok[w]), rt_correct = mean(d$rt[w & ok]), rt_error = mean(d$rt[w & !ok]))
  C <- s(con); I <- s(!con)
  c(setNames(C, paste0(names(C), "_congruent")), setNames(I, paste0(names(I), "_incongruent")),
    setNames(I - C, paste0(names(C), "_effect")))
}
obs <- stats(dat)
files <- c(full = pp_raw_path(lb), Vi0 = file.path(DERIVED, "pp_null", paste0(lb, "_v_iMd0.rds")),
           Si0 = file.path(DERIVED, "pp_null", paste0(lb, "_s_iMd0.rds")))
rows <- list()
for (k in names(files)) {
  p <- readRDS(files[[k]])
  S <- vapply(split(p[, c("R", "RS", "IS", "rt")], p$postn), stats, obs)     # statistic x draw
  q <- apply(S, 1, quantile, c(.5, .025, .975))
  rows[[k]] <- data.frame(statistic = names(obs), source = k, value = q[1, ], lower95 = q[2, ], upper95 = q[3, ], draws = ncol(S))
  rm(p); invisible(gc())
}
X <- rbind(data.frame(statistic = names(obs), source = "data", value = obs, lower95 = NA, upper95 = NA, draws = NA), do.call(rbind, rows))
X$source <- factor(X$source, c("data", "full", "Vi0", "Si0")); X <- X[order(match(X$statistic, names(obs)), X$source), ]
num <- c("value", "lower95", "upper95"); X[num] <- lapply(X[num], round, 4)
out <- file.path(HERE, "output"); dir.create(out, showWarnings = FALSE)
write.csv(X, file.path(out, "summary_simon.csv"), row.names = FALSE)
print(X, row.names = FALSE)
