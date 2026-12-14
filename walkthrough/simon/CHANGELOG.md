# Changes to the Simon walkthrough

Versioned separately from the paper archive: the archive's releases (v1.3 is the paper baseline) are unchanged.

## 0.1.0 (2026-12-14, draft for review)

- Walkthrough of the Simon RDM_ViSi example and its mechanism knockouts (README.md).
- Route B: `fetch.R` (selected files from the data record, checked against `MANIFEST.csv`), `check_inputs.R`,
  `summarise.R`, `redraw.R` (the archive's unchanged `plot_mech_null.R`).
- Routes C and E: `diagnose_fit.R`, `compare_fits.R`; route D/E: `current/` (DMC2 2542b2b6 specification, install,
  checks, fit driver).
- `inspect/`: outputs of routes B and D as run on 2026-12-14; `evidence/`: records of the two refits and the
  compatibility checks of the 2026-12-14 review.
