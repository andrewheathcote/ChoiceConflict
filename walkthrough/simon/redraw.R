## Redraw the Simon panels of the paper's Figure 12 from the archived predictives, with the archive's own unchanged
## figure script (code/07_figures/plot_mech_null.R) on the predictive build EMC2 3c1bcaf1:
##   Rscript --vanilla walkthrough/simon/redraw.R
## is the same as
##   CC_FIGURES=walkthrough/simon/output Rscript --vanilla walkthrough/simon/run_guarded.R 3c1bcaf1 \
##     code/07_figures/plot_mech_null.R RDM_ViSi Simon Simon
## plus a record of the time taken. The figure script runs in a fresh process whose EMC2 namespace has been verified
## by guard.R before the script starts (run_guarded.R). Run check_inputs.R first. About 5 minutes and 6 GB of memory
## (README.md, section 7). Writes walkthrough/simon/output/mech_null_RDM_ViSi_Simon_delta_Simon_caf.pdf,
## guard-plot_mech_null-3c1bcaf1.csv and redraw-log.csv.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(Sys.getenv("CC_ROOT", file.path(HERE, "..", "..")), mustWork = TRUE)
out <- file.path(HERE, "output"); dir.create(out, showWarnings = FALSE)
pdf_file <- file.path(out, "mech_null_RDM_ViSi_Simon_delta_Simon_caf.pdf")
if (file.exists(pdf_file)) stop(pdf_file, " exists: move it away first (a redraw never overwrites one)")
t0 <- Sys.time()
st <- system2(file.path(R.home("bin"), "Rscript"),
              c("--vanilla", shQuote(file.path(HERE, "run_guarded.R")), "3c1bcaf1",
                shQuote(file.path(ROOT, "code", "07_figures", "plot_mech_null.R")), "RDM_ViSi", "Simon", "Simon"),
              env = paste0("CC_FIGURES=", shQuote(out)))
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
if (st != 0 || !file.exists(pdf_file)) stop("the guarded redraw failed (exit ", st, ")")
G <- read.csv(file.path(out, "guard-plot_mech_null-3c1bcaf1.csv"), stringsAsFactors = FALSE)
stopifnot(all(G$pass))
write.csv(data.frame(file = basename(pdf_file), bytes = file.size(pdf_file), seconds = round(secs, 1), R = R.version.string,
                     build_guard = sprintf("%d of %d passed", sum(G$pass), nrow(G)),
                     when = format(t0, "%Y-%m-%d %H:%M:%S %Z")), file.path(out, "redraw-log.csv"), row.names = FALSE)
cat(sprintf("wrote %s in %.0f s\n", pdf_file, secs))
