## Download only the files the Simon walkthrough needs from the Zenodo data record (10.5281/zenodo.24195629), as byte
## ranges of its tar bundles, into the archive root. Every file is checked against MANIFEST.csv (size, MD5 and, where
## R has tools::sha256sum, SHA-256) before it is moved into place. Existing files are verified, never overwritten.
##   Rscript walkthrough/simon/fetch.R [set or file id ...]   sets: redraw (default, ~170 MB), refit (+8 MB), compare
##   (+237 MB); or single files by their MANIFEST.csv id, e.g. data (the Simon trials, 1.2 MB)
## Needs the curl command-line tool. Writes walkthrough/simon/output/fetch-log.csv.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(Sys.getenv("CC_ROOT", file.path(HERE, "..", "..")), mustWork = TRUE)
RECORD <- "https://zenodo.org/api/records/24195629/files/%s/content"      # the pinned version of the data record
sets <- commandArgs(TRUE); if (!length(sets)) sets <- "redraw"
M <- read.csv(file.path(HERE, "MANIFEST.csv"), stringsAsFactors = FALSE, colClasses = c(bytes = "numeric", offset = "numeric"))
bad <- setdiff(sets, c(M$set, M$id)); if (length(bad)) stop("unknown set or file id: ", paste(bad, collapse = ", "), "; sets are ", paste(unique(M$set), collapse = ", "))
if (!nzchar(Sys.which("curl"))) stop("the curl command-line tool is needed")
has_sha <- exists("sha256sum", asNamespace("tools"))
digest_ok <- function(f, m)
  c(size_ok = isTRUE(as.numeric(file.size(f)) == m$bytes), md5_ok = isTRUE(unname(tools::md5sum(f)) == m$md5),
    sha256_ok = if (has_sha) isTRUE(unname(tools::sha256sum(f)) == m$sha256) else NA)
log <- list(); out <- file.path(HERE, "output"); dir.create(out, showWarnings = FALSE)
for (i in which(M$set %in% sets | M$id %in% sets)) {
  m <- M[i, ]; dest <- file.path(ROOT, m$path); t0 <- Sys.time()
  if (file.exists(dest)) {
    ok <- digest_ok(dest, m)
    if (!all(ok, na.rm = TRUE)) stop(m$path, " exists but does not match MANIFEST.csv (", paste(names(ok)[!ok], collapse = ", "),
                                     "): move it away and fetch again; nothing was overwritten")
    status <- "present, verified"
  } else {
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    part <- paste0(dest, ".part"); hdr <- paste0(dest, ".headers"); unlink(c(part, hdr))
    rng <- sprintf("%.0f-%.0f", m$offset, m$offset + m$bytes - 1)
    st <- system2("curl", c("--fail", "--location", "--silent", "--show-error", "--retry", "3", "--max-time", "1800",
                            "--max-filesize", sprintf("%.0f", m$bytes), "--range", rng, "--dump-header", shQuote(hdr),
                            "--output", shQuote(part), shQuote(sprintf(RECORD, m$bundle))))
    if (st != 0) stop("download of ", m$path, " failed (curl exit ", st, "); partial file left at ", part)
    h <- tolower(readLines(hdr, warn = FALSE))
    if (!any(grepl(paste0("^content-range: bytes ", rng, "/"), h))) stop(m$path, ": the server did not return the requested byte range; see ", hdr)
    ok <- digest_ok(part, m)
    if (!all(ok, na.rm = TRUE)) stop(m$path, ": downloaded bytes do not match MANIFEST.csv (", paste(names(ok)[!ok], collapse = ", "),
                                     "); left at ", part)
    file.rename(part, dest); unlink(hdr); status <- "downloaded, verified"
  }
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  log[[m$id]] <- data.frame(id = m$id, path = m$path, bytes = m$bytes, status = status, sha256_checked = has_sha,
                            seconds = round(secs, 1), when = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
  cat(sprintf("%-14s %-48s %10.0f bytes  %-20s %6.1f s\n", m$id, m$path, m$bytes, status, secs))
}
L <- do.call(rbind, log); f <- file.path(out, "fetch-log.csv")
write.csv(L, f, row.names = FALSE)
cat(sprintf("%d file(s), %.1f MB, all match MANIFEST.csv%s; log %s\n", nrow(L), sum(L$bytes) / 1e6,
            if (has_sha) " (size, MD5, SHA-256)" else " (size, MD5; this R has no tools::sha256sum)", f))
