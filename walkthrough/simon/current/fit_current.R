## Current-DMC2 route, step 2 (optional, computes a new posterior): fit the Simon RDM_ViSi with current DMC2, using the
## paper's data, prior and stopping rule.
##   Rscript --vanilla walkthrough/simon/current/fit_current.R [cores]       (default 6: one per chain)
## Writes <CC_REFITS, default refits>/Simon_RDM_ViSi_current.RData and Simon_RDM_ViSi_current.json; refuses to start if
## either (or a .tmp checkpoint) exists. Loads DMC2 through guard.R. Run current/check_current.R first.
## Settings, as in the run recorded in evidence/current-refit/ (Codex, 14 December 2026, its fit_current.R; only the
## paths differ here): seed 131447, six chains, 1/60 s RT resolution, fit() (not hardfit()), preburn 50 iterations,
## burn until mean split Rhat < 1.1 over alpha and mu, adapt until 150 unique particles, sample until at least 1,000
## draws per chain and max(group-mean split Rhat, 99th percentile of subject-parameter split Rhat) < 1.1 (the paper's
## stopping rule), at most 40 tries, a checkpoint every minute.
## Cost of that run: 9 min 16 s on an Apple M2 Max with six cores (44.6 core-minutes), 5.4 GB peak memory. Other machines
## and seeds will differ, and a new run will not reproduce that posterior draw for draw.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(Sys.getenv("CC_ROOT", file.path(HERE, "..", "..", "..")), mustWork = TRUE)
SRC <- read.delim(file.path(HERE, "DMC2_SOURCE.txt"), sep = "=", header = FALSE, col.names = c("k", "v"), quote = "")
SHA <- SRC$v[SRC$k == "commit"]
LIB <- file.path(Sys.getenv("CC_LIB", file.path(ROOT, "lib")), paste0("dmc2-", substr(SHA, 1, 8)))
a <- commandArgs(TRUE); cores <- if (length(a)) as.integer(a[1]) else 6L
OUT <- Sys.getenv("CC_REFITS", file.path(ROOT, "refits")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dst <- file.path(OUT, "Simon_RDM_ViSi_current.RData"); rec <- sub("RData$", "json", dst)
## Never write over an existing fit or record, whatever its status: each is checked on its own, before anything else
## runs. There is no resume: to fit again, set CC_REFITS to a new folder (or move both files away).
for (f in c(dst, rec)) if (file.exists(f) || file.exists(paste0(f, ".tmp")))
  stop(f, " (or its .tmp) already exists: nothing was run. Set CC_REFITS to a new folder, or move the old files away.")
source(file.path(HERE, "..", "guard.R"))
stop_if_failed(guard_build("DMC2", LIB, file.path(LIB, sprintf("DMC2_%s.tar.gz", substr(SHA, 1, 8))), SRC$v[SRC$k == "md5"], SHA))
stopifnot(!("EMC2" %in% loadedNamespaces()), requireNamespace("jsonlite", quietly = TRUE))
source(file.path(HERE, "build_current_simon.R"))
ev <- new.env(); load(file.path(ROOT, "inputs", "data", "Simon", "dat.RData"), envir = ev); dat <- ev$dat
seed <- 131447L; set.seed(seed)
emc <- build_current_simon(dat, n_chains = 6, rt_resolution = 1 / 60)
crit <- list(preburn = list(iter = 50),
             burn = list(mean_gd = 1.1, omit_mpsrf = TRUE, selection = c("alpha", "mu")),
             adapt = list(min_unique = 150),
             sample = list(iter = 1000, max_gd = 1.1, gd_quantile = .99, omit_mpsrf = TRUE, selection = c("alpha", "mu")))
info <- list(commit = SHA, seed = seed, chains = 6, cores = cores, rt_resolution = 1 / 60, max_tries = 40, stop_criteria = crit,
             R = R.version.string, started = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), status = "started")
put <- function() jsonlite::write_json(info, rec, pretty = TRUE, auto_unbox = TRUE, digits = 12)
put(); t0 <- Sys.time()
res <- tryCatch(fit(emc, stop_criteria = crit, max_tries = 40, cores_per_chain = max(1L, cores %/% 6L), cores_for_chains = min(6L, cores),
                    fileName = dst, checkpoint_minutes = 1, verbose = TRUE), error = function(e) e)
info$fit_seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
if (inherits(res, "error")) { info$status <- "error"; info$error <- conditionMessage(res); put(); stop(info$error) }
g <- DMC2:::stage_gds(res, selection = c("alpha", "mu"), stage = "sample", omit_mpsrf = TRUE, rhat_method = "split")
info$rule <- list(mu_max = max(g$other), alpha_q99 = unname(quantile(g$alpha, .99)), value = DMC2:::gd_top(g, .99),
                  min_sample_draws = min(chain_n(res)[, "sample"]))
info$rule$met <- info$rule$value < 1.1 && info$rule$min_sample_draws >= 1000
info$status <- "returned"; put()
cat(sprintf("fit returned in %.1f min; stopping rule %.4f (%s); now run diagnose_fit.R\n", info$fit_seconds / 60,
            info$rule$value, if (info$rule$met) "met" else "NOT met"))
