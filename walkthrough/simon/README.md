# What the conflict mechanisms do: a walkthrough of the Simon task example

| | |
|---|---|
| **Walkthrough version** | 0.2.2 (draft for review; `VERSION`, `CHANGELOG.md`) |
| **Paper baseline** | ChoiceConflict release v1.3, commit `2d503a55c828f99e817bbeab123fb2547d85ee22`; software record [10.5281/zenodo.24200683](https://doi.org/10.5281/zenodo.24200683), data record [10.5281/zenodo.24195629](https://doi.org/10.5281/zenodo.24195629). Nothing in the baseline is changed by this folder. |
| **Model** | `Simon_RDM_ViSi` (fit label `Simon_RDM_ViSi_jm`): racing diffusion model with the Vi and Si conflict mechanisms; 518 participants, 50,884 trials, 8 parameters per participant, 6 chains |
| **Builds** | original fit EMC2 `d0b6cf0b`; predictives and figure EMC2 `3c1bcaf1`; current route DMC2 1.0.0 at `2542b2b6` (full hashes under "Versions") |
| **Paper figure** | Figure 12, Simon columns (`figures/mech_null_grid.pdf` in this repository draws all three tasks) |

This folder shows, for one model and one task, how a claim in the paper connects to the data, to the generative model,
to its hierarchical Bayesian estimation, to predictions from the estimated model and to the checks that support each
step. It applies and interrogates an existing cognitive model; nothing here requires training a neural network or a
new likelihood. It is meant to be read by a person, and to give an AI assistant helping that person everything it needs
to verify, rerun or adapt the example without access to the authors' working folders.

## 1. The question

In the Simon task the relevant attribute of a stimulus (here its colour, blue or red) determines the correct response,
a left or right key press, but an irrelevant attribute (the side of the screen on which it appears) is associated with
the same two responses. Responses are slower and less accurate when the irrelevant attribute names the other response
(incongruent trials) than when it names the same response (congruent trials), and errors on incongruent trials are
faster than errors on congruent trials. In the race models of the paper there is one evidence accumulator per response,
and the irrelevant attribute can act on the accumulator for the response it matches in two ways: by raising its mean
rate of evidence accumulation (the Vi mechanism) and by changing the variability of accumulation (the Si mechanism). In
the racing diffusion model used here, that variability is the within-trial noise of the diffusion process (its
diffusion coefficient), not a between-trial distribution of rates as in the paper's linear ballistic accumulator
models. The racing diffusion model with both mechanisms, RDM_ViSi, was the best of its type for the Simon task.
The question this walkthrough addresses is what each mechanism contributes to the fitted model's account of the data;
that is, which features of the Simon effect each one produces.

The paper answers it with "knockouts" (Figure 12): the fitted model's predictions are recomputed with one mechanism's
effect set to zero, every other parameter left at its estimated value. When Vi is removed the mean correct-response time
(RT) cost falls to about zero (0.000 s, against 0.041 s for the full model), although the delta function is not flat
(section 6); when Si is removed the model no longer produces few fast errors on congruent trials and many on
incongruent trials.

## 2. Data

The data are the Simon task of Eisenberg et al. (2019), as analysed in the paper: 518 participants and 50,884
post-practice test trials after the exclusions described in the paper and in supplement S1
(`inputs/data/Simon/dat.RData`, rebuilt from the original trial files by `code/00_data/make_data.R`). Each row has the
participant (`subjects`), the colour (`RS`, relevant stimulus), the position recoded as the colour it is associated
with (`IS`, irrelevant stimulus), the response (`R`) and the RT in seconds. A trial is congruent when `RS == IS`; the
four colour by position cells are almost exactly balanced, and accuracy is 98.0% on congruent and 93.9% on incongruent
trials.

## 3. The model

In the racing diffusion model (RDM; Tillman et al., 2020) each response has an accumulator that gathers noisy evidence
as a Wiener diffusion process with mean rate v and diffusion coefficient s (the standard deviation of the within-trial
noise per unit time; the model has no between-trial variability in rate), from zero to a threshold B; the first
accumulator to reach its threshold determines the response, and a non-decision time t0 is added. Here the start point
has no between-trial variability (A = 0). Within a trial, the accumulator coding is the key to the conflict mechanisms:
for each accumulator (latent response `lR`), `lM` says whether it matches the colour and `iM` whether it matches the
position. Each participant has eight parameters:

| parameter | role | natural-scale meaning |
|---|---|---|
| `B`, `B_lRd` | threshold and its difference between the blue and red accumulators (response bias) | log threshold: `log B = B ± ½ B_lRd` |
| `v`, `v_lMd` | mean rate and its difference between the accumulators that match and mismatch the colour | log rate |
| `v_iMd` | **Vi**: the extra rate of the accumulator the position matches | log rate: `log v = v ± ½ v_lMd ± ½ exp(v_iMd)` |
| `s_lMd` | difference in within-trial noise (the diffusion coefficient), colour match versus mismatch (base log s fixed at 0, i.e., s = 1, for identification) | log s |
| `s_iMd` | **Si**: difference in within-trial noise, position match versus mismatch | log s: `log s = ∓ ½ s_lMd ∓ ½ s_iMd` |
| `t0` | non-decision time | log seconds |

The signs follow the archived contrasts (supplement S1 and S3; checked by `check_inputs.R`). Rate effects use
(−½, ½) for (mismatch, match), so v_lMd and exp(v_iMd) are match minus mismatch on the log-rate scale. Noise effects
use the reversed contrast (½, −½), so a negative s_iMd means that the accumulator the position matches has the larger
within-trial noise. The Vi effect is order restricted: v_iMd is sampled on the log scale (the `exp` pre-transform), so
the matching accumulator's rate can only be raised, which is the theory's claim that conflict evidence is evidence for
the response it matches. The Si effect is not restricted, so the data decide its sign.

Note that v_iMd and s_iMd are coordinates of the sampled (transformed) parameter space. The natural-scale effect of Vi
on a participant's rates is exp(v ± ½ v_lMd + ½ exp(v_iMd)) − exp(v ± ½ v_lMd − ½ exp(v_iMd)), which depends on the
participant's other parameters as well as on v_iMd. Hence the population mean of v_iMd (mu:v_iMd, about −2.04 on the
sampled scale) is not the population-average rate effect, and exp(−2.04) ≈ 0.13 is the iM difference in log rate only
for a participant whose v_iMd sits exactly at that mean. The same holds for s_iMd (mu about −0.24). The paper's
Figure 13 reports natural-scale effects computed draw by draw (supplement S8, "Parameter effects").

## 4. Estimation

The eight parameters of each participant were drawn from a multivariate normal population distribution with mean mu
and covariance Sigma, so that individual estimates are shrunk towards the population. The prior on mu was standard
normal for each sampled coordinate, and Sigma had the marginally non-informative prior of Huang and Wand (2013) with
ν = 2 and scale 0.3. RTs were treated at the 1/60 s resolution of the display (supplement S5). The fit used six chains
of the archive's sampler (EMC2 build `d0b6cf0b`, set `jm`; supplement S5) and stopped when at least 1,000 draws per
chain had been retained and the larger of the maximum group-mean Rhat and the 99th percentile of the subject-parameter
Rhats was below 1.1. The archived fit retains 1,067 draws per chain.

## 5. Predictions and the figure

The archived predictives simulate the experiment 100 times, once for each of 100 posterior draws spaced evenly through
the 6,402 retained draws: each participant's own parameter draw generates that participant's actual trials (the same
colours and positions), with seed 42, on build `3c1bcaf1` (`code/06_predict/pp_subj.R`, `code/lib/predict.R`). The
knockout predictives (`code/06_predict/pp_null.R`) repeat this with the same 100 draws and seed, but with one parameter
fixed for every participant and draw:

- **Vi = 0:** the sampled v_iMd is set to −∞, so exp(v_iMd) = 0 and the two accumulators' rates no longer depend on
  position;
- **Si = 0:** the sampled s_iMd is set to 0, so the two accumulators' within-trial noise no longer depends on position.

Every other parameter keeps its posterior draw. Because the random numbers are consumed differently once a mechanism
changes, the shared seed does not make trial-level noise identical across the three sets of predictives.

The redrawn figure (`inspect/simon_Figure12.pdf`, `.png`) has the full model in the first column and the two knockouts
in the next two. The bottom row shows conditional-accuracy functions (CAFs): accuracy as a function of RT percentile
(the bin centre, in a moving window 5% wide), with congruent trials as solid lines and incongruent trials as dashed
lines. The top row shows delta functions, drawn by EMC2's `plot_delta`. Three details of that function in the predictive
build (EMC2 `3c1bcaf1`) matter for reading them. First, each panel's trials are filtered before any percentile is
computed: the RT bounds are the minimum and the 99th percentile of the data and of the panel's predicted trials, and
only trials strictly inside the combined bounds are kept (for the full model's panel 0.170 to 1.100 s, which keeps
50,375 of the 50,884 observed trials). Second, the retained congruent and incongruent RTs of all responses, correct and
error, are summarised by type-1 (inverse empirical distribution function) percentiles from the 1st to the 99th, and
their difference is plotted against the average of the two conditions' percentiles, with points at the 10th, 30th,
50th, 70th and 90th; the archive's call passes an accuracy function, but `plot_delta` does not use it to select trials.
Third, `plot_delta` overwrites the congruent percentile with the average before subtracting, so the plotted value is
half the incongruent minus congruent difference: at the 10th percentile the retained data differ by 0.033 s and the
panel shows 0.0165 s (without the filter the difference is 0.034 s, and for correct responses only, after the filter,
0.041 s). DMC2 has since corrected the halving (`R/plot_data.R`, `delta()`). Data and predictions are filtered and
halved alike, so the comparison between them is unaffected, but the axis, labelled "RT (I−C)", shows half the effect,
and the curves are not the correct-response statistics of the table in section 6. Black lines are the data. Green lines are the median of the 100 predicted data sets
and the green regions their 2.5% to 97.5% range. Both the data and every simulated data set are pooled over
participants before the percentiles and CAFs are computed, so the curves describe the pooled trials, not an average
participant. The figure is drawn by the archive's own unchanged script, `code/07_figures/plot_mech_null.R`, which in
the paper draws the same panels in a grid with Stroop and ANT; the arrangement, axis limits and fonts differ from the
paper's grid, so this is a redraw, not a crop.

## 6. What the knockouts show

The full model captures both the rise and fall of the delta function, which peaks near the median RT, and both CAFs,
including the low accuracy of the fastest incongruent responses (about 79% in the fastest bin against 99% for congruent
responses). When Vi is removed, the delta function is no longer above zero throughout: it is slightly positive for the
fastest responses, crosses zero near the median and is negative for slow responses. The zero crossing does not by itself fix
the average; the table below shows that the mean correct-RT cost is about zero (0.000 s). Fast incongruent errors
become less frequent but do not disappear. When Si is removed, the mean
correct-RT cost is unchanged (0.041 s) but the delta function no longer turns down; it rises across the whole distribution, under-predicting
the effect for fast responses and over-predicting it for slow ones. The CAFs change more: the fastest incongruent
responses become far more accurate than in the data (about 92%), and the fastest congruent responses less accurate.
`inspect/summary_simon.csv` puts numbers on the pooled means (medians and 95% ranges over the 100 predicted data sets).
These are means of correct responses and of errors separately, over all trials without the plotting filter, so they
are not read off the delta panels, which pool correct and error responses:

| incongruent minus congruent | data | full model | Vi = 0 | Si = 0 |
|---|---|---|---|---|
| mean correct RT (s) | 0.043 | 0.041 [0.038, 0.044] | 0.000 [−0.002, 0.002] | 0.041 [0.038, 0.044] |
| accuracy | −0.040 | −0.049 [−0.052, −0.045] | −0.031 [−0.035, −0.027] | −0.017 [−0.020, −0.014] |
| mean error RT (s) | −0.138 | −0.077 [−0.106, −0.054] | −0.096 [−0.118, −0.079] | 0.018 [0.002, 0.038] |

Hence, in the fitted model, Vi produces the RT cost for correct responses, and removing it also removes about a third
of the predicted accuracy cost. Si shapes both the errors and the delta function: without it the model predicts fast
errors on congruent trials (a mean of 0.529 s against 0.583 s for the full model and 0.638 s in the data) and slower
errors on incongruent than on congruent trials, the opposite of the data, it loses about two thirds of the accuracy
cost, and it no longer produces the decline of the conflict effect for slow responses. The full model itself
under-predicts how much slower the rare congruent errors (about 520 trials, 2% of congruent trials) are than incongruent
errors.

These are conditional interventions on one fitted model, and their interpretation is limited accordingly. They show what
each mechanism does given the values the other parameters took when both mechanisms were present. They are not fits of
smaller models: fitting RDM_Vi or RDM_Si would let the other parameters move to compensate (Strickland et al., 2018),
and the paper's model selection, not the knockouts, compares those models. They are also not Bayes factors or any other
test of whether a mechanism is needed, and the two knockouts' effects do not add up to the full model's (removing
either one reduces the accuracy cost, by different amounts). Finally, they are pooled-trial summaries, so they do not
say how the mechanisms vary across participants.

## 7. Routes through the example

Five routes, from looking at the figure to fitting the model again. Each says what it needs, what it costs and what it
shows. Run every command from the root of a clone of this repository (on branch `walkthrough/simon`).

| route | needs | cost (measured on an Apple M2 Max, 12 cores, 96 GB) | evidence it gives |
|---|---|---|---|
| A. Inspect | this folder only | none | the redrawn figure, the summary table, the check results and the refit records, as produced here; nothing is recomputed |
| B. Redraw (paper baseline) | the prerequisites below; 170 MB from the data record; EMC2 `3c1bcaf1` | download 63 s; install 20 s; checks 13 s and 1.4 GB; summary 12 s and 2.0 GB; redraw 4 min 46 s to 4 min 53 s and 6.1 GB | the archived predictives are the published ones and complete, and the figure follows from them with the archive's own code |
| C. Historical refit (optional) | B, plus EMC2 `d0b6cf0b` (8 MB); for comparison the original fit (237 MB) | download 51 s; one run took 7 min 7 s with six cores, 33 core-minutes, 5.7 GB; diagnostics 35 s and 3.2 GB per fit | a new posterior from the paper's code and build; compares estimates, not predictions |
| D. Current DMC2: build and check | the prerequisites below; the Simon data (1.2 MB); DMC2 1.0.0 at `2542b2b6` (16.7 MB source) | install 29 s; checks 7 s and 0.8 GB | the same model written directly in current DMC2, with no EMC2 object or package |
| E. Current DMC2: fit (optional) | D (not C: the comparison uses the original fit's summaries bundled in `evidence/`) | one run took 9 min 16 s with six cores, 45 core-minutes, 5.4 GB; diagnostics 35 s and 3.2 GB | a new posterior from current DMC2; compares estimates, not predictions |

Timings of fits are single runs of a stochastic sampler on one machine. They are a guide to the order of magnitude, not
a promise for other hardware.

### Before you start: prerequisites and how scripts are run

- **Tested platform.** Every route was run on macOS 14 (Apple silicon) with R 4.6.0; the R packages used are listed
  with their versions in `inspect/package-versions.csv`. Linux has not been tested but uses the same commands. Windows
  has not been tested: the install scripts need a POSIX `sh` (for example the one in Rtools or Git for Windows).
- **Tools.** R ≥ 4.4 with a C++17 compiler (to install the builds), the `curl` command-line tool (routes B and C, for
  `fetch.R`) and a POSIX `sh` (`builds/install_builds.sh`, `current/install_dmc2.sh`). With R ≥ 4.5.0 files are checked
  by size, MD5 and SHA-256; with older R, `fetch.R` and `check_inputs.R` check size and MD5 only, and say so. SHA-256
  is optional: `check_prereqs.R` reports its absence as information, not as a missing need.
- **R packages.** The CRAN packages each build imports or links to, plus `posterior` and `jsonlite` for the diagnostics
  (routes C and E). `Rscript --vanilla walkthrough/simon/check_prereqs.R B C D E --dmc2 <DMC2 tarball>` lists what is
  missing for the routes named (it installs nothing) and exits with status 1 only if a required tool or package is
  missing.
- **Fresh processes.** Run every script with `Rscript --vanilla`, as below, so that no startup profile or site file can
  load a package first. Scripts that use a build load it through `guard.R`, which fails if the EMC2 or DMC2 namespace
  actually in use is not the intended build: it checks that the package was not already loaded from elsewhere, that the
  namespace and its compiled code come from the build's own library, the library's marker, the source tarball's MD5,
  and that every R function in the source tarball is identical to the loaded one. The compiled code is identified by
  its location in the build's library; it is not compared byte for byte with a reference copy. The archive's own scripts (the
  figure script of route B, the fitting driver of route C) are run unchanged through `run_guarded.R`, which starts them
  in a fresh process whose only start-up file loads and verifies the build before the script begins.

### A. Inspect

`inspect/` holds outputs of routes B and D as run on 14 December 2026. The figure, `simon_Figure12.pdf` and `.png`,
comes from a fresh clone with the Zenodo downloads (version 0.1.0; `fetch-log.csv` records those downloads); the guarded redraw of version 0.2.0 renders
pixel-identical to it at 150 dpi. The other files are from version 0.2.0, run on the authors' copy of the same files
(verified against `MANIFEST.csv`): `summary_simon.csv` (section 6; byte-identical in both runs), `checks.csv` (route B's
81 checks, all passed), `guard-plot_mech_null-3c1bcaf1.csv` (the build guard of the redraw), `redraw-log.csv`,
`current-checks.csv` (route D's 23 checks, all passed) and `package-versions.csv`. `evidence/` holds the records of the
two refits and of the compatibility checks behind routes C to E (`evidence/README.md`). Reading these is not a
recomputation: it shows what was obtained, not that it can be obtained again.

### B. Redraw from the archived predictions (paper baseline)

```sh
git clone -b walkthrough/simon https://github.com/andrewheathcote/ChoiceConflict.git && cd ChoiceConflict
Rscript --vanilla walkthrough/simon/check_prereqs.R B          # what this machine is missing, if anything
Rscript --vanilla walkthrough/simon/fetch.R redraw         # 8 files, 170 MB, each checked against MANIFEST.csv
sh builds/install_builds.sh 3c1bcaf1                       # EMC2 3c1bcaf1 into lib/3c1bcaf1 (checked against builds/MD5SUMS)
Rscript --vanilla walkthrough/simon/check_inputs.R         # 81 checks; stops with an error if any fails
Rscript --vanilla walkthrough/simon/summarise.R            # output/summary_simon.csv
Rscript --vanilla walkthrough/simon/redraw.R               # output/mech_null_RDM_ViSi_Simon_delta_Simon_caf.pdf
```

`fetch.R` downloads byte ranges of the data record's tar bundles (`MANIFEST.csv` gives bundle, offset, size, MD5 and
SHA-256 for each file), verifies each file before moving it into place, and never overwrites a file: an existing file is
verified instead. The data record publishes MD5s for whole bundles only; the per-file hashes in `MANIFEST.csv` were
computed from the authors' archive, from which the bundles were made, and the downloaded byte ranges matched them on 14
December 2026. `check_inputs.R` checks:

- **identity:** every file's size, MD5 and SHA-256 against `MANIFEST.csv`;
- **build:** the EMC2 namespace actually loaded is build `3c1bcaf1` (the seven checks of `guard.R`), and it is the
  build recorded in the predictives;
- **specification:** the parameters, formulas, contrasts, constants, pre-transform, prior, RT resolution and chains of
  section 3 and 4;
- **data:** trials, participants and factor levels;
- **predictives:** for each of the three files, 100 draws, every draw reproducing the observed number of trials in every
  participant by colour by position cell, valid responses, finite positive RTs, seed 42 and the same 100 posterior
  draws as the full model;
- **knockouts:** the fixed values are −∞ for v_iMd and 0 for s_iMd, which are the nulls that `pp_null.R`'s rule gives
  for these two parameters.

The predictives can also be recomputed rather than downloaded, with `Rscript code/06_predict/pp_null.R <cores>
Simon_RDM_ViSi_jm v_iMd Simon_RDM_ViSi_jm s_iMd` and `code/06_predict/pp_subj.R` (they need the original fit, set
`compare` of `fetch.R`, and should be run through `run_guarded.R 3c1bcaf1`; they are not part of this route and have not
been rerun for this walkthrough).

### C. Refit with the paper's code and build (optional)

```sh
Rscript --vanilla walkthrough/simon/check_prereqs.R C
Rscript --vanilla walkthrough/simon/fetch.R refit compare  # EMC2 d0b6cf0b and the original fit
sh builds/install_builds.sh d0b6cf0b
CC_REFITS=refits Rscript --vanilla walkthrough/simon/run_guarded.R d0b6cf0b code/02_fit/fit.R Simon_RDM_ViSi jm 6 6
Rscript --vanilla walkthrough/simon/diagnose_fit.R refits/Simon_RDM_ViSi_jm.RData walkthrough/simon/output/historical historical
Rscript --vanilla walkthrough/simon/diagnose_fit.R fits/Simon/RDM/Simon_RDM_ViSi_jm.RData walkthrough/simon/output/original historical
Rscript --vanilla walkthrough/simon/compare_fits.R walkthrough/simon/output/historical walkthrough/simon/output/original
```

The fitting driver is the archive's own (`code/02_fit/fit.R`), unchanged, started by `run_guarded.R` on the verified
build. `diagnose_fit.R` loads its build through `guard.R` and reads a saved fit in about 35 s with 3.2 GB of memory; run on the saved objects of the two refits
described here, it reproduced the review's diagnostics exactly (all 4,188 rows, and the stopping-rule values). `fit.R` starts from the original seed (131447) but does not reproduce the original draw for draw (README.md of the
archive, "Exact versus statistical reproduction"). One such refit was made on 14 December 2026 (`evidence/`): it met the
stopping rule after 7 min 7 s (group-mean Rhat 1.043, 99th percentile subject Rhat 1.016) with 1,000 draws per chain.
Its two mechanism coordinates differ from the original fit's by 0.089 (mu:v_iMd) and −0.041 (mu:s_iMd) pooled
posterior SDs, with posterior SD ratios of 0.97. Over all 8 group means and 36 covariance entries the largest difference
is 0.32 pooled SDs (a v_iMd covariance). Rank-normalised Rhat (Vehtari et al., 2021) exceeds 1.01 for 35 of the 44 group
quantities in the refit and 38 in the original fit (maxima 1.07 and 1.09), and the smallest tail effective sample size
of a subject parameter is 20 in the refit, so some covariance entries and individual tails are estimated with limited
precision in both fits, even though both met the paper's stopping rule.

### D. The same model in current DMC2

The repository of DMC2 is private at the time of writing, so the source tarball `DMC2_2542b2b6.tar.gz` (the `git
archive` of commit `2542b2b6`; size and hashes in `current/DMC2_SOURCE.txt`) is available from the authors on request
until it is deposited publicly (section 10).

```sh
Rscript --vanilla walkthrough/simon/check_prereqs.R D --dmc2 DMC2_2542b2b6.tar.gz
Rscript --vanilla walkthrough/simon/fetch.R data           # inputs/data/Simon/dat.RData, 1.2 MB
sh walkthrough/simon/current/install_dmc2.sh DMC2_2542b2b6.tar.gz   # into lib/dmc2-2542b2b6, after checking the tarball
Rscript --vanilla walkthrough/simon/current/check_current.R         # 23 checks; stops with an error if any fails
```

`current/build_current_simon.R` writes the model directly with DMC2's `design()`, `prior()` and `make_emc()`: the same
formulas, contrasts, constants, pre-transform and prior as the archived specification, the RT resolution named
explicitly, and no saved EMC2 object read. `check_current.R` loads DMC2 through `guard.R`, confirms that EMC2 is never
loaded, and checks the parameter names, participant order, prior, the effective RT resolution of the constructed model
(every stored RT lies on the 1/60 s grid and equals the participant's observed RT binned at 1/60 s, so a model built at
another resolution fails), accumulator coding for all 518 participants, the signs with which v_iMd and s_iMd act on the
mapped rates and noise, and that setting v_iMd to −∞ removes the rate difference. These 23 checks are of the constructed
model; they do not repeat the likelihood, migration and simulation comparisons below. The deeper compatibility checks were made once, in the review of 14 December 2026 (`evidence/compatibility/`):

- participant log-likelihoods under the historical builds and current DMC2 differed by at most 2 × 10⁻⁸ (and by at most
  4 × 10⁻⁷ summed over participants) at 3,626 fixed parameter vectors per condition (each participant's posterior mean
  and one draw from each chain), for the full model and both knockouts;
- the archived fit, migrated to DMC2 with `as_dmc2()`, kept its samples and prior unchanged and gave the same
  likelihoods as the directly built model;
- simulating each participant's trials from one posterior draw with the same seed gave identical responses and RTs under
  build `3c1bcaf1` and current DMC2, for the full model and both knockouts.

These were fixed-parameter and same-seed checks at chosen points, not a validation of DMC2 over all parameter values.

### E. Fit with current DMC2 (optional)

```sh
Rscript --vanilla walkthrough/simon/check_prereqs.R E --dmc2 DMC2_2542b2b6.tar.gz
CC_REFITS=refits Rscript --vanilla walkthrough/simon/current/fit_current.R 6
Rscript --vanilla walkthrough/simon/diagnose_fit.R refits/Simon_RDM_ViSi_current.RData walkthrough/simon/output/current current
Rscript --vanilla walkthrough/simon/compare_fits.R walkthrough/simon/output/current walkthrough/simon/evidence/original-fit
```

The current sampler differs from the archive's (DMC2 technical reports; section 10), so identical random paths are not
expected. One fit with these settings was made on 14 December 2026 (`evidence/current-refit/`): it met the paper's
stopping rule after 9 min 16 s (combined value 1.030) with 1,000 draws per chain. Its mechanism coordinates differ from
the original fit's by 0.083 and −0.027 pooled posterior SDs (posterior SD ratios 0.94 and 0.99), and from the historical
refit's by −0.007 and 0.014. The largest of the 44 group differences from the original is 0.16 pooled SDs, and rank
Rhat exceeds 1.01 for 36 of them (maximum 1.05). `fit_current.R` is that run's driver with portable paths, loading DMC2
through `guard.R`; it refuses to start if the fit, its record or a checkpoint already exists in `CC_REFITS`, whatever
their status (there is no resume: use a new folder). In this form it has not itself been run to a fit. The comparison
uses `evidence/original-fit/`, the original fit's group diagnostics as made by `diagnose_fit.R` in the review, so route
E needs neither route C nor EMC2; if route C has been run, `walkthrough/simon/output/original` can be used instead.

## 8. What has and has not been reproduced

| result | status |
|---|---|
| The Simon panels of Figure 12 | **redrawn** from the archived predictives with the archive's code and build (route B, run here from Zenodo downloads) |
| The archived predictives | **checked** (identity, completeness, design, build, knockout values); not regenerated |
| The posterior of RDM_ViSi | **refit twice**, with the paper's build and with current DMC2: selected group estimates agree closely with the original, other quantities have limited precision in all three fits |
| Predictions or knockouts from either refit | **not made** |
| DIC or model selection with current DMC2 | **not attempted** |
| The delta panels' scale | **half** the incongruent minus congruent difference of filtered, all-response percentiles, in the archived code and figures (sections 5 and 10) |

So the knockout curves have been redrawn, not reproduced from a new posterior. Before new curves are called
reproduced, the predictives and both knockouts should be simulated from each refit with the archive's scheme (100
evenly spaced draws, the participants' own trials) and compared with the archived ones statistic by statistic, using the
spread over draws in `summary_simon.csv` as the yardstick. The same-seed simulation check found identical output
across builds at the points it tested (one posterior draw per condition), which supports such a controlled comparison.
It does not show that the simulators agree at every parameter value a new posterior visits, so attributing a
difference to the posteriors rather than the simulators would need the same check at the new values, or a code-level
argument that the two simulators are equivalent. A claim that a mechanism is needed
would need the model comparisons of the paper, not knockouts, and a claim about how the mechanisms vary over
participants would need participant-level predictive checks. None of these has been run.

## 9. Versions

| item | identity |
|---|---|
| paper archive | `andrewheathcote/ChoiceConflict` v1.3 = `2d503a55c828f99e817bbeab123fb2547d85ee22` |
| data record | 10.5281/zenodo.24195629 (record 24195629; bundles `inputs.tar`, `tables.tar`, `pp_raw_Simon.tar`, `pp_null.tar`, `builds.tar`, `fits_Simon.tar`) |
| original fit | `fits/Simon/RDM/Simon_RDM_ViSi_jm.RData`, MD5 `822b7a63436d4e828c0f2f92ae29d7e3` (as `derived/tables/MD5SUMS_fits.txt`) |
| fitting build | EMC2 `d0b6cf0b17f3553026b727cca4e02d2c3b06d8b1` (`builds/BUILDS.csv`) |
| predictive build | EMC2 `3c1bcaf1e2541a007c7057966a6bd663788ad0b7` |
| current build | DMC2 1.0.0, `andrewheathcote/DMC2` main `2542b2b611886c0ee5b10089eb4ee22375f65b77` |
| R used here | 4.6.0 on macOS 14 (Apple M2 Max); package versions in `inspect/package-versions.csv` (posterior 1.7.0 for the diagnostics) |

## 10. Open items

- **DMC2 source.** Route D needs `DMC2_2542b2b6.tar.gz`, which is not yet public: it could go into a new version of
  the data record, or the route could point to the DMC2 repository once that is public. The install was tested from the
  full source tarball into a fresh library on the machine above (including from a path containing an apostrophe), with
  DMC2's dependencies already installed; it has not been tested on a clean machine or another operating system.
- **Technical reports.** The historical and current compatibility checks and the two refits are to be documented in
  `andrewheathcote/TechReports-archive` (pending; this section will link them when filed). Related reports already
  there describe the current sampler, the package rename and `as_dmc2()`, rank-normalised Rhat, and natural-scale group
  parameters.
- **Delta-function axis in the archived figures.** The halving described in section 5 is in `plot_delta` of both
  EMC2 builds that drew the archive's delta panels, `3c1bcaf1` (paper Figures 10 to 12, supplement Figure S5) and
  `4f1fa123` (paper Figure 4, supplement Figures S6 and S7). The conflict-task panels also use all responses, after the
  RT filter described in section 5, whereas supplement S8 describes them as correct RTs; doubling the axis would not
  turn them into correct-RT curves. The model comparisons
  drawn from these panels are unaffected, because data and predictions are treated alike; the misfit statistics of
  supplement S7 are computed separately (`code/lib/pp_display_lib.R`) and have not been checked for this. This
  walkthrough leaves the archived figures as they are.
- **Not linked from the archive's README.** This folder is a separate addition; whether the top-level README points to
  it is the authors' decision.

## References

Eisenberg, I. W., Bissett, P. G., Enkavi, A. Z., Li, J., MacKinnon, D. P., Marsch, L. A., & Poldrack, R. A. (2019).
Uncovering the structure of self-regulation through data-driven ontology discovery. *Nature Communications, 10*, 2319.
https://doi.org/10.1038/s41467-019-10301-1

Heathcote, A., Metz, M., Stevenson, N., & Matzke, D. (2026a). *ChoiceConflict: Code and supplement for "Racing to
Control Decision Conflict"* (Version 1.3) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24200683

Heathcote, A., Metz, M., Stevenson, N., & Matzke, D. (2026b). *Racing to control decision conflict* [Data set]. Zenodo.
https://doi.org/10.5281/zenodo.24195629

Huang, A., & Wand, M. P. (2013). Simple marginally noninformative prior distributions for covariance matrices.
*Bayesian Analysis, 8*(2), 439–452. https://doi.org/10.1214/13-BA815

Strickland, L., Loft, S., Remington, R. W., & Heathcote, A. (2018). Racing to remember: A theory of decision control in
event-based prospective memory. *Psychological Review, 125*(6), 851–887. https://doi.org/10.1037/rev0000113

Tillman, G., Van Zandt, T., & Logan, G. D. (2020). Sequential sampling models without random between-trial variability:
The racing diffusion model of speeded decision making. *Psychonomic Bulletin & Review, 27*(5), 911–936.
https://doi.org/10.3758/s13423-020-01719-6

Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner, P.-C. (2021). Rank-normalization, folding, and
localization: An improved R̂ for assessing convergence of MCMC (with discussion). *Bayesian Analysis, 16*(2), 667–718.
https://doi.org/10.1214/20-BA1221
