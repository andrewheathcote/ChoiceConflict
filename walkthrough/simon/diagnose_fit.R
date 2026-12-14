## Convergence and precision diagnostics for a Simon RDM_ViSi fit: the paper's stopping rule, plus rank-normalised
## Rhat, bulk and tail ESS and the Monte Carlo standard error of the mean (posterior package; Vehtari et al., 2021) for
## the 8 group means, the 36 distinct covariance entries and the 4,144 subject parameters. No sampling.
##   Rscript --vanilla walkthrough/simon/diagnose_fit.R <fit.RData> <out dir> [current|historical]
##     current     (default) a fit made by current/fit_current.R, read with DMC2 (lib/dmc2-2542b2b6)
##     historical  a fit made by code/02_fit/fit.R with set jm (or the archived original), read with EMC2 d0b6cf0b
## The build is loaded and verified by guard.R before the fit is read; the script stops if the guard fails.
## Writes <out dir>/group-diagnostics.csv, subject-diagnostics.csv, stage-counts.csv and diagnostics-summary.json.
## Adapted from the Codex review's diagnose_current.R and diagnose_refit.R (14 December 2026): same computations,
## portable paths. The 1.01 and 400 counts in the summary are screens, not pass/fail criteria.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(Sys.getenv("CC_ROOT", file.path(HERE, "..", "..")), mustWork = TRUE)
a <- commandArgs(TRUE); if (length(a) < 2) stop("usage: diagnose_fit.R <fit.RData> <out dir> [current|historical]")
fit_file <- a[1]; folder <- a[2]; route <- if (length(a) > 2) a[3] else "current"
LIBS <- Sys.getenv("CC_LIB", file.path(ROOT, "lib"))
source(file.path(HERE, "guard.R"))           # load the build through the guard: reading a fit loads its package
if (route == "current") {
  SRC <- read.delim(file.path(HERE, "current", "DMC2_SOURCE.txt"), sep = "=", header = FALSE, col.names = c("k", "v"), quote = "")
  sha <- SRC$v[SRC$k == "commit"]; lib <- file.path(LIBS, paste0("dmc2-", substr(sha, 1, 8))); pkg <- "DMC2"
  G <- guard_build(pkg, lib, file.path(lib, sprintf("DMC2_%s.tar.gz", substr(sha, 1, 8))), SRC$v[SRC$k == "md5"], sha)
} else if (route == "historical") {
  B <- read.csv(file.path(ROOT, "builds", "BUILDS.csv"), stringsAsFactors = FALSE)
  M5 <- read.table(file.path(ROOT, "builds", "MD5SUMS"), col.names = c("md5", "file"), stringsAsFactors = FALSE)
  pkg <- "EMC2"; tb <- file.path(ROOT, "builds", "EMC2_d0b6cf0b.tar.gz")
  G <- guard_build(pkg, file.path(LIBS, "d0b6cf0b"), tb, M5$md5[M5$file == basename(tb)], B$sha[B$sha8 == "d0b6cf0b"])
} else stop("route must be current or historical")
stop_if_failed(G)
stopifnot(requireNamespace("posterior", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
ns <- asNamespace(pkg)
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
env <- new.env(); objects <- load(fit_file, envir = env); stopifnot(length(objects) == 1)
e <- env[[objects[1]]]
stopifnot(length(e) == 6, length(e[[1]]$par_names) == 8, e[[1]]$n_subjects == 518)
counts <- ns$chain_n(e)
write.csv(data.frame(chain = seq_len(nrow(counts)), counts), file.path(folder, "stage-counts.csv"), row.names = FALSE)
report <- list(fit_file = basename(fit_file), route = route, package = pkg, package_version = as.character(packageVersion(pkg)),
               chains = length(e), participants = e[[1]]$n_subjects, subject_parameters = length(e[[1]]$par_names),
               R = R.version.string, posterior_version = as.character(packageVersion("posterior")),
               sample_draws_per_chain = unname(counts[, "sample"]))
report$build_guard <- sprintf("%d of %d checks passed (guard.R)", sum(G$pass), nrow(G))
put <- function() jsonlite::write_json(report, file.path(folder, "diagnostics-summary.json"), pretty = TRUE, auto_unbox = TRUE, na = "null")
if (any(counts[, "sample"] < 20)) { report$status <- "fewer than 20 sample draws per chain: not assessed"; put(); stop(report$status) }
if (length(unique(counts[, "sample"])) != 1) { report$status <- "unequal sample counts: not assessed (no silent truncation)"; put(); stop(report$status) }

as_array <- function(xs, prefix) {          # list of 6 chains -> iterations x chains x variables
  stopifnot(length(xs) == 6)
  dims <- dim(xs[[1]]); nd <- tail(dims, 1); nv <- prod(head(dims, -1))
  stopifnot(all(vapply(xs, function(x) identical(dim(x), dims), logical(1))))
  vars <- if (length(dims) == 2) rownames(xs[[1]]) else { dn <- dimnames(xs[[1]]); as.vector(outer(dn[[1]], dn[[2]], paste, sep = ":")) }
  stopifnot(length(vars) == nv, !anyNA(vars), !anyDuplicated(vars))
  arr <- array(NA_real_, c(nd, 6, nv), dimnames = list(iteration = seq_len(nd), chain = seq_len(6), variable = paste0(prefix, vars)))
  for (i in seq_len(6)) arr[, i, ] <- t(matrix(xs[[i]], nrow = nv, ncol = nd))
  stopifnot(all(is.finite(arr)))
  posterior::as_draws_array(arr)
}
summ <- function(draws) as.data.frame(posterior::summarise_draws(draws, mean = base::mean, median = stats::median, sd = stats::sd,
  rhat = posterior::rhat, ess_bulk = posterior::ess_bulk, ess_tail = posterior::ess_tail, mcse_mean = posterior::mcse_mean))
tally <- function(d) list(quantities = nrow(d), rhat_max = max(d$rhat), rhat_over_1_01 = sum(d$rhat > 1.01),
  ess_bulk_min = min(d$ess_bulk), ess_tail_min = min(d$ess_tail), ess_bulk_under_400 = sum(d$ess_bulk < 400),
  ess_tail_under_400 = sum(d$ess_tail < 400), undefined = sum(!is.finite(d$rhat) | !is.finite(d$ess_bulk) | !is.finite(d$ess_tail)))
group <- do.call(rbind, lapply(c("mu", "Sigma"), function(sel) {
  raw <- ns$get_pars(e, selection = sel, stage = "sample", return_mcmc = FALSE, merge_chains = FALSE,
                     flatten = (sel == "Sigma"), remove_dup = (sel == "Sigma"))
  d <- summ(as_array(raw, paste0(sel, ":"))); d$mcse_over_sd <- d$mcse_mean / d$sd; d
}))
rownames(group) <- NULL; write.csv(group, file.path(folder, "group-diagnostics.csv"), row.names = FALSE)
report$group <- tally(group)
report$mechanism_coordinates <- group[group$variable %in% c("mu:v_iMd", "mu:s_iMd"), ]
report$note <- "mu:v_iMd and mu:s_iMd are sampled hierarchical coordinates, not population-average natural-scale effects."
raw <- ns$get_pars(e, selection = "alpha", stage = "sample", return_mcmc = FALSE, merge_chains = FALSE, by_subject = TRUE)
subject <- summ(as_array(raw, "alpha:")); write.csv(subject, file.path(folder, "subject-diagnostics.csv"), row.names = FALSE)
report$subject <- tally(subject); rm(raw, subject); invisible(gc())
report$stopping_rule <- tryCatch({
  if (route == "current") {
    g <- ns$stage_gds(e, selection = c("alpha", "mu"), stage = "sample", omit_mpsrf = TRUE, rhat_method = "split")
    mu <- g$other; al <- g$alpha
  } else {                                  # EMC2 d0b6cf0b has no rhat_method; its gd_summary is the split Rhat the rule used
    mu <- unlist(ns$gd_summary(e, selection = "mu", stage = "sample")); al <- unlist(ns$gd_summary(e, selection = "alpha", stage = "sample"))
  }
  stopifnot(all(is.finite(mu)), all(is.finite(al)), length(mu) > 0, length(al) > 0)
  v <- max(max(mu), unname(quantile(al, .99)))
  list(mu_max = max(mu), alpha_q99 = unname(quantile(al, .99)), alpha_max = max(al), value = v,
       met = v < 1.1 && min(counts[, "sample"]) >= 1000)
}, error = function(err) list(error = conditionMessage(err)))
report$status <- "assessed on all six chains"; put()
print(report$group); print(report$subject); str(report$stopping_rule)
