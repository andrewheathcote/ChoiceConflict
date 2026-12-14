## What each route of the walkthrough needs, and whether this machine has it. Installs nothing.
##   Rscript --vanilla walkthrough/simon/check_prereqs.R [route ...] [--dmc2 <DMC2 tarball>]     routes B C D E (default B)
## Checks R's version, the command-line tools the routes call (curl; a POSIX sh for the install scripts; the compiler R
## is configured with), and the R packages the builds import or link to, read from each build's own DESCRIPTION (in its
## source tarball, so run fetch.R first for B and C, and give --dmc2 for D and E; without a tarball the packages listed
## here on 14 December 2026 are used). Exits with status 1 if anything required is missing. SHA-256 support
## (tools::sha256sum, R >= 4.5.0) is optional: without it the script prints an "info" line saying that files are checked
## by size and MD5 only, and still exits with status 0. It is not counted as a need.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(Sys.getenv("CC_ROOT", file.path(HERE, "..", "..")), mustWork = TRUE)
a <- commandArgs(TRUE); i <- match("--dmc2", a)
dmc2 <- if (!is.na(i)) a[i + 1] else ""; routes <- if (!is.na(i)) a[-c(i, i + 1)] else a
if (!length(routes)) routes <- "B"
if (!all(routes %in% c("B", "C", "D", "E"))) stop("routes are B, C, D and E (route A needs nothing)")
## Imports and LinkingTo of the builds, outside base R (from their DESCRIPTION files, 14 December 2026)
EMC2_DEPS <- c("abind", "Brobdingnag", "coda", "colorspace", "corrplot", "loo", "magic", "MASS", "Matrix", "msm",
               "mvtnorm", "psych", "Rcpp", "RcppArmadillo", "WienR")
deps_of <- function(tarball, pkg, fallback) {
  if (!nzchar(tarball) || !file.exists(tarball)) return(list(deps = fallback, from = "the list in this script"))
  td <- tempfile(); dir.create(td); on.exit(unlink(td, recursive = TRUE))
  utils::untar(tarball, files = file.path(pkg, "DESCRIPTION"), exdir = td)
  d <- read.dcf(file.path(td, pkg, "DESCRIPTION"), fields = c("Imports", "LinkingTo"))
  x <- trimws(sub("[(].*", "", unlist(strsplit(paste(d[!is.na(d)], collapse = ","), ","))))
  list(deps = sort(setdiff(x[nzchar(x)], rownames(installed.packages(priority = "base")))), from = basename(tarball))
}
need <- list(); rows <- list()
add <- function(what, ok, note = "") { rows[[length(rows) + 1]] <<- data.frame(need = what, ok = ok, note = note)
  cat(sprintf("%-8s %s%s\n", if (ok) "ok" else "MISSING", what, if (nzchar(note)) paste0("  (", note, ")") else "")) }
add(sprintf("R >= 4.4 (this is %s)", getRversion()), getRversion() >= "4.4.0")
## Optional capability, reported but not counted: SHA-256 adds a third check to the size and MD5 checks of every file.
has_sha <- exists("sha256sum", asNamespace("tools"))
cat(if (has_sha) "info     SHA-256 checks available (tools::sha256sum): files are checked by size, MD5 and SHA-256\n" else
    paste("info     SHA-256 checks unavailable (tools::sha256sum needs R >= 4.5.0): optional; fetch.R and check_inputs.R",
          "check every file by size and MD5 only, and the build guards' MD5 checks are unchanged\n"))
if (any(routes %in% c("B", "C"))) add("curl command-line tool (fetch.R)", nzchar(Sys.which("curl")))
add("POSIX sh (builds/install_builds.sh, current/install_dmc2.sh)", nzchar(Sys.which("sh")),
    if (.Platform$OS.type == "windows") "Windows is untested: use the sh of Rtools or Git for Windows" else "")
cxx <- tryCatch(system2(file.path(R.home("bin"), "R"), c("CMD", "config", "CXX17"), stdout = TRUE, stderr = FALSE)[1],
                error = function(e) "")
add("C++17 compiler configured for R (R CMD config CXX17)", length(cxx) == 1 && !is.na(cxx) && nzchar(trimws(cxx)), trimws(cxx))
for (s in c(B = "3c1bcaf1", C = "d0b6cf0b")[intersect(routes, c("B", "C"))])
  need[[paste("EMC2", s)]] <- deps_of(file.path(ROOT, "builds", sprintf("EMC2_%s.tar.gz", s)), "EMC2", EMC2_DEPS)
if (any(routes %in% c("D", "E"))) need[["DMC2 2542b2b6"]] <- deps_of(dmc2, "DMC2", EMC2_DEPS)
if (any(routes %in% c("C", "E"))) need[["diagnose_fit.R"]] <- list(deps = c("posterior", "jsonlite"), from = "diagnose_fit.R")
if ("E" %in% routes) need[["fit_current.R"]] <- list(deps = "jsonlite", from = "fit_current.R")
have <- rownames(installed.packages())
for (k in names(need)) for (p in need[[k]]$deps) add(sprintf("R package %s (for %s)", p, k), p %in% have, need[[k]]$from)
miss <- sum(!vapply(rows, function(r) r$ok, TRUE))
cat(sprintf("\n%d needs checked for route(s) %s on %s, %d missing; files checked by %s\n", length(rows),
            paste(routes, collapse = ", "), R.version$platform, miss, if (has_sha) "size, MD5 and SHA-256" else "size and MD5 only"))
if (miss) { cat("install missing R packages from CRAN with install.packages(); the versions used here are in inspect/package-versions.csv (README.md, section 9)\n"); quit(status = 1) }
