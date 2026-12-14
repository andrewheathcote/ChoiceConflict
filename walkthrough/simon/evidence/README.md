# Evidence behind routes C to E

Records copied from the independent review of the Simon example made on 14 December 2026 (Codex, on an Apple M2 Max
laptop with R 4.6.0, posterior 1.7.0; local runs only). Absolute paths of the review's working folder are replaced by
`<review folder>` and the machine name is removed; nothing else is changed. The fitted objects themselves (about 220 MB
each) are not in this repository. The numbers can be recomputed from these files with `../compare_fits.R`, which
reproduces the comparisons below exactly.

| folder | what | made by |
|---|---|---|
| `original-fit/` | diagnostics of the archived original fit (`Simon_RDM_ViSi_jm`, MD5 `822b7a63…`, downloaded from the data record and checked against its published per-fit MD5) | the review's `diagnose_refit.R` on EMC2 `d0b6cf0b`; `../diagnose_fit.R historical` is the same computation |
| `historical-refit/` | a fresh refit with the archive's `code/02_fit/fit.R`, set `jm`, EMC2 `d0b6cf0b`, seed 131447, six chains, six cores (15-minute wall cap, not reached): driver record `Simon_RDM_ViSi_jm.txt`, `resources.json`, `stage-counts.csv`, diagnostics, and its comparison with the original (`refit-comparison.*`) | the archive's driver, unchanged; diagnostics as above |
| `current-refit/` | a fresh fit with current DMC2 `2542b2b6` from the directly written specification (`../current/build_current_simon.R`), same data, prior, seed and stopping rule, `fit()` with a checkpoint every minute (15-minute cap, not reached): `driver-summary.json`, `resources.json`, `stage-counts.csv`, diagnostics, and its comparison with the original and the historical refit (`current-fit-comparison.*`) | the review's `fit_current.R` (`../current/fit_current.R` is the same with portable paths) |
| `compatibility/` | fixed-parameter likelihood comparisons (historical builds, current compiled, current R, migrated object; full model and both knockouts; 3,626 participant-by-fixture cases each), same-seed simulation comparison, migration and standalone-specification checks | the review's `legacy_fixtures.R`, `check_current.R`, `check_standalone.R` |
| `archived-predictives/` | the review's checks of the three archived predictive files and the resources of its redraw (281 s, 5.8 GB peak) | the review's `check_predictives.R`; route B's `check_inputs.R` covers the same checks and more |

The diagnostic files give, for each group mean (`mu:`), distinct covariance entry (`Sigma:`) and, in the review's
copies outside this repository, each of the 4,144 subject parameters, the posterior mean, median and SD, rank-normalised
Rhat, bulk and tail ESS and the Monte Carlo standard error of the mean. `diagnostics-summary.json` has the counts and the
paper's stopping rule recomputed from the saved fit.

Summary (from these files):

| | original | historical refit | current refit |
|---|---|---|---|
| draws per chain (6 chains) | 1,067 | 1,000 | 1,000 |
| stopping rule (must be < 1.1), recomputed | 1.093 | 1.043 | 1.030 |
| wall time, cores, peak memory | not recorded | 7 min 7 s, 6, 5.7 GB | 9 min 16 s, 6, 5.4 GB |
| group quantities with rank Rhat > 1.01 (of 44); maximum | 38; 1.092 | 35; 1.070 | 36; 1.053 |
| smallest group bulk / tail ESS | 50.5 / 140.6 | 72.9 / 209.8 | 101.2 / 235.1 |
| subject parameters with rank Rhat > 1.01 (of 4,144); smallest tail ESS | 266; 95.7 | 101; 19.9 | 97; 38.4 |
| mu:v_iMd mean; difference from original / pooled SD | −2.0411 | −2.0378; 0.089 | −2.0381; 0.083 |
| mu:s_iMd mean; difference from original / pooled SD | −0.2433 | −0.2436; −0.041 | −0.2435; −0.027 |
| largest of 44 group differences from original / pooled SD | | 0.32 | 0.16 |

These describe single runs. Agreement of selected sampled coordinates does not establish that the joint posterior, the
individual tails, natural-scale population effects or the predictions agree, and the 1.01 and 400 screens are not
pass/fail criteria.
