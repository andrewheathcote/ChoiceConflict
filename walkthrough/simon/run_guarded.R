## Run one of the archive's unchanged scripts on a verified EMC2 build, in a fresh R process with no user or site
## start-up files:
##   Rscript --vanilla walkthrough/simon/run_guarded.R <build sha8> <script> [script arguments ...]
## e.g. Rscript --vanilla walkthrough/simon/run_guarded.R d0b6cf0b code/02_fit/fit.R Simon_RDM_ViSi jm 6 6
## The child process is started as Rscript --no-environ --no-site-file (that is, --vanilla without --no-init-file),
## with guard_profile.R as its only start-up file. That profile loads EMC2 from <CC_LIB>/<sha8> and runs guard.R's
## checks (namespace and DLL paths, marker, the tarball's MD5 from builds/MD5SUMS, R source identity) before the
## script starts; the child stops with status 3 if any fails. The checks are written to
## walkthrough/simon/output/guard-<script>-<sha8>.csv. Environment variables (CC_ROOT, CC_LIB, CC_FIGURES, CC_REFITS,
## ...) pass through to the script.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(Sys.getenv("CC_ROOT", file.path(HERE, "..", "..")), mustWork = TRUE)
a <- commandArgs(TRUE); if (length(a) < 2) stop("usage: run_guarded.R <build sha8> <script> [args ...]")
sha8 <- a[1]; script <- normalizePath(a[2], mustWork = TRUE); rest <- a[-(1:2)]
B <- read.csv(file.path(ROOT, "builds", "BUILDS.csv"), stringsAsFactors = FALSE)
if (!sha8 %in% B$sha8) stop("unknown build ", sha8, " (builds/BUILDS.csv)")
md5s <- read.table(file.path(ROOT, "builds", "MD5SUMS"), col.names = c("md5", "file"), stringsAsFactors = FALSE)
tarball <- file.path(ROOT, "builds", sprintf("EMC2_%s.tar.gz", sha8))
out <- file.path(HERE, "output"); dir.create(out, showWarnings = FALSE)
gout <- file.path(out, sprintf("guard-%s-%s.csv", sub("\\.R$", "", basename(script)), sha8)); unlink(gout)
prof <- file.path(HERE, "guard_profile.R")
env <- c(R_PROFILE_USER = prof, CC_GUARD_PROFILE = prof, CC_GUARD_PKG = "EMC2",
         CC_GUARD_LIB = file.path(Sys.getenv("CC_LIB", file.path(ROOT, "lib")), sha8), CC_GUARD_TARBALL = tarball,
         CC_GUARD_MD5 = md5s$md5[md5s$file == basename(tarball)], CC_GUARD_SHA = B$sha[B$sha8 == sha8], CC_GUARD_OUT = gout,
         R_DEFAULT_PACKAGES = "datasets,utils,grDevices,graphics,stats,methods")
st <- system2(file.path(R.home("bin"), "Rscript"), c("--no-environ", "--no-site-file", shQuote(script), shQuote(rest)),
              env = paste0(names(env), "=", shQuote(env)))
G <- if (file.exists(gout)) read.csv(gout, stringsAsFactors = FALSE) else NULL
if (is.null(G)) stop("the build guard did not run (exit status ", st, ")")
for (i in seq_len(nrow(G))) cat(sprintf("%-5s guard  %s\n", if (G$pass[i]) "ok" else "FAIL", G$check[i]))
if (!all(G$pass)) stop("build guard failed: the script did not run (", gout, ")")
if (st != 0) stop(basename(script), " failed (exit status ", st, ")")
cat(sprintf("%s ran on verified EMC2 %s; guard checks in %s\n", basename(script), sha8, gout))
