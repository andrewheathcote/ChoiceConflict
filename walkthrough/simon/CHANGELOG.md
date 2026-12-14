# Changes to the Simon walkthrough

Versioned separately from the paper archive: the archive's releases (v1.3 is the paper baseline) are unchanged.

## 0.2.2 (2026-12-14, draft for review)

- README.md, prerequisites section: states that the build guard identifies the compiled code by its location in the
  build's library and does not compare it byte for byte with a reference copy (the qualification Codex accepted in
  its re-review of 0.2.0). No script changed.

## 0.2.1 (2026-12-14, draft for review; answers R1 of the Codex re-review of 0.2.0)

- `check_prereqs.R`: SHA-256 support (`tools::sha256sum`, R >= 4.5.0) is an optional capability, as README.md says,
  not a need. It is reported on an `info` line (without it: files are checked by size and MD5 only) and is no longer
  counted, so the script exits with status 0 when every required tool and package is present (53 needs for routes
  B, C, D and E, was 54). Missing required tools or packages still give status 1. No check in `fetch.R`,
  `check_inputs.R` or the build guards changed.
- README.md: the prerequisites section says so.

## 0.2.0 (2026-12-14, draft for review; answers the Codex review of 0.1.0)

- Build identity (M1): new `guard.R` checks that the EMC2 or DMC2 namespace actually loaded is the intended build
  (start-up files, preloading, tarball MD5, marker, namespace and DLL paths, R source identity against the tarball);
  used by `check_inputs.R`, `current/check_current.R`, `current/fit_current.R` and `diagnose_fit.R`. New
  `run_guarded.R` and `guard_profile.R` run the archive's unchanged scripts (the redraw's figure script, route C's
  fitting driver) in a fresh process on a verified build. Every command now uses `Rscript --vanilla`.
- Wording (M2, M3, M5, S4): Si is the RDM's within-trial noise; the delta panels' RT filter, type-1 percentiles,
  all-response trials and halving are explained and kept apart from the correct-RT summary table; the limits of the
  same-seed simulator check are stated; the Vi knockout's near-zero mean correct-RT cost is stated precisely.
- Route E (M4) compares with the bundled `evidence/original-fit` summaries, so it needs only route D.
- `current/check_current.R` (S1) checks the constructed model's effective RT resolution (23 checks, was 16).
- Prerequisites (S2): new `check_prereqs.R`; a prerequisites section in README.md; `inspect/package-versions.csv`;
  `install_dmc2.sh` passes the tarball path to R as an argument and keeps the verified tarball for the guard.
- `current/fit_current.R` (S3) refuses to start if the fit, its record or a checkpoint exists, whatever its status.
- `check_inputs.R` records whether SHA-256 was available (81 checks, was 75).

## 0.1.0 (2026-12-14, draft for review)

- Walkthrough of the Simon RDM_ViSi example and its mechanism knockouts (README.md).
- Route B: `fetch.R` (selected files from the data record, checked against `MANIFEST.csv`), `check_inputs.R`,
  `summarise.R`, `redraw.R` (the archive's unchanged `plot_mech_null.R`).
- Routes C and E: `diagnose_fit.R`, `compare_fits.R`; route D/E: `current/` (DMC2 2542b2b6 specification, install,
  checks, fit driver).
- `inspect/`: outputs of routes B and D as run on 2026-12-14; `evidence/`: records of the two refits and the
  compatibility checks of the 2026-12-14 review.
