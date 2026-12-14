## Current-DMC2 route, step 1: build the Simon RDM_ViSi model in current DMC2 and check it is the paper's model.
## No sampling. Needs inputs/data/Simon/dat.RData (fetch.R) and DMC2 installed by current/install_dmc2.sh.
##   Rscript --vanilla walkthrough/simon/current/check_current.R
## Writes walkthrough/simon/output/current-checks.csv (one row per check) and stops with an error if any check failed.
##   build   the DMC2 namespace actually loaded is the pinned commit from its own library (guard.R: start-up, preloading,
##           tarball, marker, namespace and DLL paths, R source identity against the tarball); EMC2 is not loaded
##   spec    parameter names, subjects, chains, prior (N(0, I) on the sampled scale, v = 2, A = 0.3) and the effective RT
##           resolution of the constructed model (the stored RTs, not the argument passed)
##   design  for every participant, the accumulator coding: lM = the accumulator matches the colour, iM = it matches
##           the position; the model's mapped rates and within-trial noise (s) respond to v_iMd and s_iMd with the paper's signs
## The expected values are those check_inputs.R confirms in the archived spec (inputs/specs/Simon_RDM_ViSi.rds); the spec is
## not read here, because reading it loads EMC2 (it was saved by EMC2) and this route must run without EMC2.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(Sys.getenv("CC_ROOT", file.path(HERE, "..", "..", "..")), mustWork = TRUE)
SRC <- read.delim(file.path(HERE, "DMC2_SOURCE.txt"), sep = "=", header = FALSE, col.names = c("k", "v"), quote = "")
SHA <- SRC$v[SRC$k == "commit"]
LIB <- file.path(Sys.getenv("CC_LIB", file.path(ROOT, "lib")), paste0("dmc2-", substr(SHA, 1, 8)))
R <- list()
chk <- function(group, what, expected, observed, pass = isTRUE(all.equal(expected, observed))) {
  R[[length(R) + 1]] <<- data.frame(group = group, check = what, expected = paste(format(expected), collapse = " "),
                                     observed = paste(format(observed), collapse = " "), pass = isTRUE(pass))
  cat(sprintf("%-5s %-8s %s\n", if (isTRUE(pass)) "ok" else "FAIL", group, what))
}
finish <- function() {
  out <- file.path(HERE, "..", "output"); dir.create(out, showWarnings = FALSE)
  X <- do.call(rbind, R); write.csv(X, file.path(out, "current-checks.csv"), row.names = FALSE)
  cat(sprintf("\n%d checks, %d failed; written to %s\n", nrow(X), sum(!X$pass), normalizePath(file.path(out, "current-checks.csv"))))
  if (any(!X$pass)) stop("some checks failed: see current-checks.csv")
}

## build: the namespace actually loaded is the pinned DMC2 (guard.R), checked against the tarball install_dmc2.sh kept
source(file.path(HERE, "..", "guard.R"))
G <- guard_build("DMC2", LIB, file.path(LIB, sprintf("DMC2_%s.tar.gz", substr(SHA, 1, 8))), SRC$v[SRC$k == "md5"], SHA)
R <- c(R, split(G, seq_len(nrow(G))))
for (i in seq_len(nrow(G))) cat(sprintf("%-5s %-8s %s\n", if (G$pass[i]) "ok" else "FAIL", "build", G$check[i]))
if (!all(G$pass)) finish()
chk("build", "DMC2 version", "1.0.0", as.character(packageVersion("DMC2", lib.loc = LIB)))
chk("build", "EMC2 not loaded", FALSE, "EMC2" %in% loadedNamespaces())

## spec
ev <- new.env(); load(file.path(ROOT, "inputs", "data", "Simon", "dat.RData"), envir = ev); dat <- ev$dat
source(file.path(HERE, "build_current_simon.R"))
emc <- NULL
invisible(capture.output(emc <- build_current_simon(dat, n_chains = 6, rt_resolution = 1 / 60)))
pn <- c("B", "B_lRd", "v", "v_lMd", "v_iMd", "s_lMd", "s_iMd", "t0")
chk("spec", "chains", 6L, length(emc))
chk("spec", "subject parameters", pn, emc[[1]]$par_names)
chk("spec", "participants (in the data's order)", levels(dat$subjects), names(emc[[1]]$data))
pr <- emc[[1]]$prior
chk("spec", "prior means 0 (sampled scale)", rep(0, 8), unname(pr$theta_mu_mean))
chk("spec", "prior covariance identity", diag(8), unname(pr$theta_mu_var))
chk("spec", "prior v = 2, A = 0.3", c(2, rep(.3, 8)), c(pr$v, unname(pr$A)))
chk("spec", "no samples (nothing fitted)", 0, sum(chain_n(emc)))
## effective RT resolution: what the constructed model will evaluate, not the argument passed to the builder. DMC2
## stores each RT as the lower edge of its 1/60 s bin (floor), so every stored RT is on that grid and each participant's
## stored RTs are exactly the binned observed RTs.
st <- unlist(lapply(emc[[1]]$data, function(d) d$rt), use.names = FALSE)
chk("spec", "effective RT resolution: every stored RT on the 1/60 s grid", TRUE, all(abs(st * 60 - round(st * 60)) < 1e-8))
binned <- vapply(levels(dat$subjects), function(s)
  setequal(round(unique(emc[[1]]$data[[s]]$rt) * 60), unique(floor(dat$rt[dat$subjects == s] * 60 + 1e-9))), TRUE)
chk("spec", "effective RT resolution: stored RTs = observed RTs binned at 1/60 s (participants)", 518L, sum(binned))
chk("spec", "EMC2 still not loaded", FALSE, "EMC2" %in% loadedNamespaces())

## design: accumulator coding for every participant
cod <- vapply(emc[[1]]$data, function(d) {
  d <- as.data.frame(d)
  all(c("lR", "lM", "iM") %in% names(d)) &&
    all((as.character(d$lM) == "TRUE") == (as.character(d$RS) == as.character(d$lR))) &&
    all((as.character(d$iM) == "TRUE") == (as.character(d$IS) == as.character(d$lR)))
}, TRUE)
chk("design", "lM = accumulator matches colour, iM = matches position (all participants)", 518L, sum(cod))

## design: what v_iMd and s_iMd do to the accumulators (natural scale), at an arbitrary parameter vector
p <- setNames(c(1, 0, 1, 1, log(.5), 0, -.4, .2), pn)
mp <- mapped_pars(emc, p_vector = p, digits = 12)
m <- as.data.frame(mp); m$lM <- as.character(m$lM); m$iM <- as.character(m$iM)
rate <- function(lm, im) unique(round(m$v[m$lM == lm & m$iM == im], 10))
sdv  <- function(lm, im) unique(round(m$s[m$lM == lm & m$iM == im], 10))
chk("design", "Vi: log rate(iM match) - log rate(iM mismatch) = exp(v_iMd)", .5, log(rate("TRUE", "TRUE")) - log(rate("TRUE", "FALSE")))
chk("design", "Si: log s(iM match) - log s(iM mismatch) = -s_iMd (s: within-trial noise)", .4, log(sdv("TRUE", "TRUE")) - log(sdv("TRUE", "FALSE")))
p0 <- p; p0[["v_iMd"]] <- -Inf; m0 <- as.data.frame(mapped_pars(emc, p_vector = p0, digits = 12))
chk("design", "Vi knockout (v_iMd = -Inf): no rate difference between iM levels", 1L,
    length(unique(round(m0$v[as.character(m0$lM) == "TRUE"], 10))))
finish()
