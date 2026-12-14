## Start-up file for scripts launched by run_guarded.R (it is R_PROFILE_USER there; never use it as your own profile).
## Runs before the script: loads the requested build through guard.R, writes the guard's checks to CC_GUARD_OUT, and
## quits with status 3 if any check failed, so the script never runs on an unverified namespace. The script's own
## library(EMC2, lib.loc = ...) then attaches this already-verified namespace.
local({
  e <- new.env()
  sys.source(file.path(dirname(Sys.getenv("CC_GUARD_PROFILE")), "guard.R"), envir = e)
  G <- e$guard_build(Sys.getenv("CC_GUARD_PKG"), Sys.getenv("CC_GUARD_LIB"), Sys.getenv("CC_GUARD_TARBALL"),
                     Sys.getenv("CC_GUARD_MD5"), Sys.getenv("CC_GUARD_SHA"), attach = FALSE)
  utils::write.csv(G, Sys.getenv("CC_GUARD_OUT"), row.names = FALSE)
  if (!all(G$pass)) {
    cat("build guard failed before the script ran:", paste(G$check[!G$pass], collapse = "; "), "\n", file = stderr())
    quit(save = "no", status = 3)
  }
})
