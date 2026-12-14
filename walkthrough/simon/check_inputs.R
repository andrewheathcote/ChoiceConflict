## Checks that the inputs of the Simon redraw are the archived ones and are complete. No simulation, no fitting.
##   Rscript --vanilla walkthrough/simon/check_inputs.R
## Each check is one row of walkthrough/simon/output/checks.csv (expected, observed, pass). The script writes every row,
## then stops with an error if any check failed, so a zero exit status means every check passed.
##   identity    each redraw file matches MANIFEST.csv (size, MD5, SHA-256 where R has tools::sha256sum)
##   build       the EMC2 namespace actually loaded is build 3c1bcaf1 from its isolated library (guard.R: start-up,
##               preloading, tarball, marker, namespace and DLL paths, R source identity), the build that made the predictives
##   spec        the archived specification is RDM_ViSi with the expected parameters, contrasts, constants, prior and RT resolution
##   data        518 participants, 50,884 trials, two colours by two positions
##   predictive  each of the three predictive files holds 100 complete draws of the observed design (every participant x
##               colour x position cell has its observed count in every draw), valid responses and finite positive RTs,
##               seed 42, the same 100 posterior draws in all three
##   knockout    the fixed values are exactly the nulls of the two mechanisms on their sampled scales
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
CODE <- normalizePath(file.path(HERE, "..", "..", "code"), mustWork = TRUE)
source(file.path(CODE, "config.R"))
M <- read.csv(file.path(HERE, "MANIFEST.csv"), stringsAsFactors = FALSE, colClasses = c(bytes = "numeric"))
R <- list()
chk <- function(group, what, expected, observed, pass = isTRUE(all.equal(expected, observed))) {   # names compared too
  R[[length(R) + 1]] <<- data.frame(group = group, check = what, expected = paste(format(expected), collapse = " "),
                                     observed = paste(format(observed), collapse = " "), pass = isTRUE(pass))
  cat(sprintf("%-5s %-10s %s\n", if (isTRUE(pass)) "ok" else "FAIL", group, what))
}
finish <- function() {
  out <- file.path(HERE, "output"); dir.create(out, showWarnings = FALSE)
  X <- do.call(rbind, R); write.csv(X, file.path(out, "checks.csv"), row.names = FALSE)
  cat(sprintf("\n%d checks, %d failed; written to %s\n", nrow(X), sum(!X$pass), file.path(out, "checks.csv")))
  if (any(!X$pass)) stop("some checks failed: see checks.csv")
}

## identity: the files the redraw reads
has_sha <- exists("sha256sum", asNamespace("tools"))     # R >= 4.5.0; older R checks size and MD5 only, and says so
chk("identity", "SHA-256 available (R >= 4.5.0); otherwise size and MD5 only", TRUE, has_sha, TRUE)
for (i in which(M$set == "redraw")) {
  m <- M[i, ]; f <- file.path(ROOT, m$path)
  if (!file.exists(f)) { chk("identity", paste(m$path, "present"), TRUE, FALSE); next }
  chk("identity", paste(m$path, "size"), m$bytes, as.numeric(file.size(f)))
  chk("identity", paste(m$path, "MD5"), m$md5, unname(tools::md5sum(f)))
  if (has_sha) chk("identity", paste(m$path, "SHA-256"), m$sha256, unname(tools::sha256sum(f)))
}
if (any(!vapply(R, function(r) r$pass, TRUE))) finish()     # nothing below is meaningful on the wrong files

## build: the namespace actually loaded is the predictive build (guard.R). This runs before anything reads an EMC2
## object, because reading one loads EMC2 from wherever R finds it first.
source(file.path(HERE, "guard.R"))
B <- read.csv(file.path(ROOT, "builds", "BUILDS.csv"), stringsAsFactors = FALSE)
G <- guard_build("EMC2", file.path(LIBDIR, BUILD[["predict"]]), file.path(ROOT, M$path[M$id == "build_predict"]),
                 M$md5[M$id == "build_predict"], B$sha[B$sha8 == BUILD[["predict"]]])
R <- c(R, split(G, seq_len(nrow(G))))
for (i in seq_len(nrow(G))) cat(sprintf("%-5s %-10s %s\n", if (G$pass[i]) "ok" else "FAIL", "build", G$check[i]))
if (!all(G$pass)) finish()                                  # nothing below is meaningful on the wrong build

## spec
sp <- read_spec("Simon_RDM_ViSi")
chk("spec", "variant", "RDM_ViSi", sp$variant)
chk("spec", "subject parameters", c("B", "B_lRd", "v", "v_lMd", "v_iMd", "s_lMd", "s_iMd", "t0"), sp$stored_par_names)
chk("spec", "formulas", c("B ~ lR", "v ~ lM + iM", "s ~ lM + iM", "t0 ~ 1", "A ~ 1"),
    vapply(sp$flist, function(f) paste(deparse(f), collapse = ""), ""))
chk("spec", "constants (s on log scale, A on log scale)", c(s = 0, A = -Inf), sp$consts)
chk("spec", "pre-transform: v_iMd sampled on the log scale (order restriction)", c(v_iMd = "exp"), unlist(sp$pre$func))
chk("spec", "v iM contrast (mismatch, match) = (-1/2, 1/2)", c(-.5, .5), as.vector(sp$clist$v$iM))
chk("spec", "s iM contrast (mismatch, match) = (1/2, -1/2)", c(.5, -.5), as.vector(sp$clist$s$iM))
chk("spec", "prior means 0", rep(0, 8), unname(sp$prior$theta_mu_mean))
chk("spec", "prior covariance identity", as.vector(diag(8)), as.vector(unname(sp$prior$theta_mu_var)))
chk("spec", "prior v and A", c(2, rep(.3, 8)), c(sp$prior$v, unname(sp$prior$A)))
chk("spec", "RT resolution 1/60 s", 1 / 60, sp$rt_resolution, isTRUE(all.equal(1 / 60, sp$rt_resolution)))
chk("spec", "chains", 6L, sp$n_chains)

## data
dat <- spec_dat(sp)
chk("data", "trials", 50884L, nrow(dat))
chk("data", "participants", 518L, nlevels(dat$subjects))
chk("data", "colour (RS), position (IS), response levels", rep(c("blue", "red"), 3), c(levels(dat$RS), levels(dat$IS), levels(dat$R)))
chk("data", "RTs finite and positive", TRUE, all(is.finite(dat$rt) & dat$rt > 0))
cell <- function(d) interaction(factor(d$subjects, levels(dat$subjects)), factor(d$RS, levels(dat$RS)), factor(d$IS, levels(dat$IS)), drop = FALSE)
expected <- as.vector(table(cell(dat)))

## predictive files and the knockouts
FT <- read_tab("FITS.csv"); lb <- "Simon_RDM_ViSi_jm"
chk("predictive", "fit label of the spec (FITS.csv)", "Simon_RDM_ViSi", FT$spec[FT$label == lb])
nul <- function(p) if (p %in% names(sp$pre$func) && sp$pre$func[[p]] == "exp") -Inf else 0    # pp_null.R's rule
chk("knockout", "Vi null on the sampled scale: v_iMd = -Inf, so exp(v_iMd) = 0", -Inf, nul("v_iMd"))
chk("knockout", "Si null on the sampled scale: s_iMd = 0, so the log-sd difference is 0", 0, nul("s_iMd"))
files <- c(full = pp_raw_path(lb), Vi0 = file.path(DERIVED, "pp_null", paste0(lb, "_v_iMd0.rds")),
           Si0 = file.path(DERIVED, "pp_null", paste0(lb, "_s_iMd0.rds")))
fixed_want <- list(full = NULL, Vi0 = c(v_iMd = -Inf), Si0 = c(s_iMd = 0))
draws0 <- NULL
for (k in names(files)) {
  p <- readRDS(files[[k]]); g <- paste("predictive", k)
  chk(g, "label", lb, attr(p, "label"))
  chk(g, "made by the predictive build", TRUE, startsWith(attr(p, "emc2_sha"), BUILD[["predict"]]))
  chk(g, "seed", 42, attr(p, "seed"))
  chk(g, "draws", 100L, length(unique(p$postn)))
  chk(g, "rows = 100 x trials", 100 * nrow(dat), nrow(p))
  tab <- table(factor(p$postn, levels = 1:100), cell(p))
  chk(g, "every draw has the observed participant x colour x position counts", TRUE, all(sweep(tab, 2, expected) == 0))
  chk(g, "responses valid", TRUE, !anyNA(p$R) && all(as.character(p$R) %in% levels(dat$R)))
  chk(g, "RTs finite and positive", TRUE, !anyNA(p$rt) && all(is.finite(p$rt) & p$rt > 0))
  d <- attr(p, "draws_used"); if (is.null(draws0)) draws0 <- d
  chk(g, "same 100 posterior draws as the full model", TRUE, length(d) == 100 && identical(d, draws0))
  chk(g, "fixed parameter", if (is.null(fixed_want[[k]])) "none" else fixed_want[[k]],
      if (is.null(attr(p, "fixed"))) "none" else attr(p, "fixed"))
  rm(p, tab); invisible(gc())
}
finish()
