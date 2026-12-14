## Redraw the Simon panels of the paper's Figure 12 from the archived predictives, with the archive's own unchanged
## figure script (code/07_figures/plot_mech_null.R) on the predictive build EMC2 3c1bcaf1:
##   Rscript walkthrough/simon/redraw.R
## is the same as
##   CC_FIGURES=walkthrough/simon/output Rscript code/07_figures/plot_mech_null.R RDM_ViSi Simon Simon
## plus a record of the time taken. Run check_inputs.R first. About 5 minutes and 6 GB of memory (README.md, Costs).
## Writes walkthrough/simon/output/mech_null_RDM_ViSi_Simon_delta_Simon_caf.pdf and redraw-log.csv.
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
ROOT <- normalizePath(file.path(HERE, "..", ".."), mustWork = TRUE)
out <- file.path(HERE, "output"); dir.create(out, showWarnings = FALSE)
pdf_file <- file.path(out, "mech_null_RDM_ViSi_Simon_delta_Simon_caf.pdf")
if (file.exists(pdf_file)) stop(pdf_file, " exists: move it away first (a redraw never overwrites one)")
t0 <- Sys.time()
st <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(ROOT, "code", "07_figures", "plot_mech_null.R")), "RDM_ViSi", "Simon", "Simon"),
              env = paste0("CC_FIGURES=", shQuote(out)))
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
if (st != 0 || !file.exists(pdf_file)) stop("plot_mech_null.R failed (exit ", st, ")")
write.csv(data.frame(file = basename(pdf_file), bytes = file.size(pdf_file), seconds = round(secs, 1), R = R.version.string,
                     when = format(t0, "%Y-%m-%d %H:%M:%S %Z")), file.path(out, "redraw-log.csv"), row.names = FALSE)
cat(sprintf("wrote %s in %.0f s\n", pdf_file, secs))
