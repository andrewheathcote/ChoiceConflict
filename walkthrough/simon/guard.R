## Build guard for the walkthrough's scripts: load EMC2 or DMC2 from its own isolated library and prove that the
## namespace actually in use is that build. A marker file and a successful library() call are not enough: library()
## does not replace a namespace that is already loaded (from a startup profile, R_DEFAULT_PACKAGES or an earlier call),
## so a script could run on the wrong build while every marker check passes.
##   source("walkthrough/simon/guard.R")
##   G <- guard_build(pkg, lib, tarball, md5, sha, attach = TRUE)   # data frame of checks; stop_if_failed(G) to stop
## Checks, in order:
##   startup      R was started without user or site startup files (--vanilla, or the redraw's guarded start-up)
##   preloaded    pkg was not already loaded from somewhere else when the guard ran
##   tarball      the source tarball the library was installed from has the expected MD5
##   marker       <lib>/<pkg>_SHA.txt names the expected commit
##   namespace    the loaded namespace's path is <lib>/<pkg>
##   compiled     the package's compiled code (its DLL) was loaded from <lib>/<pkg>
##   source       every top-level R function defined in the tarball's R/ files is identical (ignoring environments,
##                srcrefs and bytecode) to the function of that name in the loaded namespace
## The source check is what ties the loaded code to the checksum-verified commit: with build d0b6cf0b loaded in place
## of 3c1bcaf1, 13 of 685 functions differ. It compares R code only; the compiled code is tied to the same install by
## the compiled check, and the install to the tarball by install_builds.sh / install_dmc2.sh.
guard_startup_ok <- function() {
  a <- commandArgs(FALSE)
  "--vanilla" %in% a || (all(c("--no-environ", "--no-site-file") %in% a) && nzchar(Sys.getenv("CC_GUARD_PROFILE")) &&
                           identical(normalizePath(Sys.getenv("R_PROFILE_USER"), mustWork = FALSE),
                                     normalizePath(Sys.getenv("CC_GUARD_PROFILE"), mustWork = FALSE)))
}

guard_source_functions <- function(tarball, pkg) {
  td <- tempfile("guard"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
  rf <- grep(sprintf("^%s/R/[^/]+\\.[RrSsq]$", pkg), utils::untar(tarball, list = TRUE), value = TRUE)
  utils::untar(tarball, files = rf, exdir = td)
  out <- list()
  for (f in sort(file.path(td, rf))) for (e in parse(f, keep.source = FALSE))
    if (is.call(e) && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]) && is.call(e[[3]]) &&
        identical(e[[3]][[1]], as.name("function")))
      out[[as.character(e[[2]])]] <- eval(e[[3]], baseenv())
  out
}

guard_build <- function(pkg, lib, tarball, md5, sha, attach = TRUE) {
  rows <- list()
  add <- function(check, expected, observed, pass)
    rows[[length(rows) + 1]] <<- data.frame(group = "build", check = check, expected = paste(expected, collapse = " "),
                                             observed = paste(observed, collapse = " "), pass = isTRUE(pass))
  want <- normalizePath(file.path(lib, pkg), mustWork = FALSE)
  add("startup: no user or site startup files (Rscript --vanilla)", TRUE, guard_startup_ok(), guard_startup_ok())
  pre <- if (pkg %in% loadedNamespaces()) normalizePath(getNamespaceInfo(pkg, "path")) else "not loaded"
  add(sprintf("preloaded: %s not already loaded from elsewhere", pkg), paste("not loaded, or", want), pre,
      pre %in% c("not loaded", want))
  tmd5 <- if (file.exists(tarball)) unname(tools::md5sum(tarball)) else "missing"
  add(sprintf("tarball: %s MD5", basename(tarball)), md5, tmd5, identical(tmd5, md5))
  mf <- file.path(lib, paste0(pkg, "_SHA.txt"))
  got <- if (file.exists(mf)) readLines(mf, warn = FALSE)[1] else "not installed"
  add(sprintf("marker: %s", basename(mf)), sha, got, identical(got, sha))
  if (!dir.exists(want)) { add("namespace: installed library present", want, "missing", FALSE); return(do.call(rbind, rows)) }
  ns <- tryCatch(loadNamespace(pkg, lib.loc = lib), error = function(e) e)
  if (inherits(ns, "error")) { add("namespace: loads", TRUE, conditionMessage(ns), FALSE); return(do.call(rbind, rows)) }
  if (attach) suppressPackageStartupMessages(library(pkg, lib.loc = lib, character.only = TRUE))
  path <- normalizePath(getNamespaceInfo(pkg, "path"))
  add("namespace: loaded from the isolated library", want, path, identical(path, want))
  dll <- getLoadedDLLs()[[pkg]]
  dp <- if (is.null(dll)) "none" else normalizePath(dll[["path"]])
  add("compiled: DLL loaded from the isolated library", paste0(want, "/libs/..."), dp, startsWith(dp, file.path(want, "libs")))
  if (file.exists(tarball)) {
    s <- guard_source_functions(tarball, pkg); nsenv <- asNamespace(pkg)
    same <- vapply(names(s), function(n) exists(n, nsenv, inherits = FALSE) &&
                     identical(s[[n]], get(n, nsenv), ignore.environment = TRUE, ignore.srcref = TRUE, ignore.bytecode = TRUE), TRUE)
    add("source: R functions identical to the tarball's", sprintf("%d of %d", length(s), length(s)),
        sprintf("%d of %d%s", sum(same), length(s), if (all(same)) "" else paste0(" (differ: ", paste(utils::head(names(s)[!same], 5), collapse = ", "), ")")),
        length(s) > 0 && all(same))
  }
  do.call(rbind, rows)
}

stop_if_failed <- function(G) {
  for (i in seq_len(nrow(G))) cat(sprintf("%-5s %-8s %s\n", if (G$pass[i]) "ok" else "FAIL", G$group[i], G$check[i]))
  if (!all(G$pass)) stop("build guard failed: ", paste(G$check[!G$pass], collapse = "; "),
                         ". Start R with Rscript --vanilla, and do not load EMC2 or DMC2 before the script does.", call. = FALSE)
  invisible(G)
}
