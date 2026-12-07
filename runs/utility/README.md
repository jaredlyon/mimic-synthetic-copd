# Utility measures for Arms A, Ah, B, C0, Cme, D, E, Cb and Ccop

Implements `Research/utility_measures.pdf` (Behseta): model-specific utility measures and
propensity-score pMSE, extended with elapsed-time serial dependence and trajectory analyses.
Code: `R Scripts/utility_measures.R`.

## Running

From `/srv/project/runs/utility`:

```sh
./run_all.sh 20 8                    # development: replicates, parallel workers
Rscript check_original_bars.R 20
Rscript check_calibrated_bars.R 20
# After the development criteria pass:
setsid nohup ./run_all.sh 50 8 > /dev/null 2>&1 &
# When the final run finishes:
Rscript check_original_bars.R        # default expected replicate count: 50
Rscript check_calibrated_bars.R
```

`run_all.sh M PAR` runs source analyses, fits C-ME once with `FIT_ONLY=1 NCORES=$PAR`
into `fits/Cme/`, generates/scores replicates, checks completeness, then runs the summary.
The fit log is `fits/Cme.log`; source and summary logs are `source.log` and `summary.log`.
Replicate seeds are `20260507 + r`; generators use their default synthetic cohort size.
Use 20 replicates during development and 50 for the final study. A run directory should
contain only the intended replicate set: summary mode reads the replicate files present.

`run_all.done` is an outcome, not a success marker by itself:
- `source failed`: source analyses failed.
- `Cme fit failed`: the fit-once stage failed; no replicates or summary are run.
- `reps failed: <list>`: one or more requested replicates lack a status line ending
  ` done exit=0`; the process exits nonzero and does not run the summary.
- `summary exit=<n>`: summary process exit code, propagated as the batch exit code.

Replicate steps retain their real exit codes in `reps/<r>/status`. The final
`done exit=<n>` records the number of failed steps; any failure makes `rep.sh` exit
nonzero. Optional arms log `step genCb skipped` / `step genCcop skipped` when disabled.
A successful replicate is skipped only if its stored `fingerprint` matches the first
16 hex characters of SHA-256 over the concatenated generator scripts used,
`arm_C_shared.R`, `utility_measures.R`, the C-ME fit, and the Cb fit when enabled.
The E generator is included in the fingerprint and runs with `NCORES=2`.
The fingerprint is written only after successful generation/scoring. Changed scripts,
fits, or enabled optional arms invalidate the cache; reruns remove stale replicate
CSV scores so disabled arms and the retired `C` label cannot leak into the summary.

All numerical results stay in files. Do not print source data or numerical logs to the
console; both bar scripts report stage/analysis labels and yes/no checks only.

## Two versions of the bars

- `check_original_bars.R [expected_replicates]`: original definitions, including
  original pMSE nulls and strict privacy in every replicate. Writes the exact
  console readout to `summary/bars_original.txt`, headed `ORIGINAL validation bars`.
- `check_calibrated_bars.R [expected_replicates]`: patient-level permutation nulls
  for patient logistic and lab logistic/CART pMSE, plus Fisher privacy comparisons
  against independent real-vs-real controls. All other bars are identical.
  Writes the exact console readout to `summary/bars_calibrated.txt`, headed
  `RECALIBRATED validation bars`.

Both scripts are self-contained and default to 50 expected replicates. Original
pMSE rows appear only in the original script's general readout; the calibrated
script's general readout shows only `*_xperm` rows. Each script ends with its own
explicitly versioned E verdict. Run both to keep the two definitions visible.


## Arms

| Label | Generator and scope |
|---|---|
| A | Parametric independent values: Daniel's `..._encounterfix_loglab.R`, negative-binomial encounters |
| Ah | Parametric independent values: `..._hurdle_loglab.R`, hurdle encounters |
| B | Revised CART generator |
| C0 | Original moment-based mixed-effects prototype, unchanged; generated in `gen/<r>/C/`, scored under `C0` |
| Cme | Primary C-ME (fit version `Cme-2`): transformed per-lab model with patient intercept + measurement-error nugget, and either one real-hour OU (`ou`, nlme REML) or fast + slow OU (`ou2`, ML Kalman filter, accepted only on likelihood gain), flagged fallback tiers, correlated within-category patient effects, per-replicate parameter draws and per-lab quantile gap law; reuses the fit in `fits/Cme/fit_params_Cme.rds` |
| D | CART block-trajectory transplant: category-level donor trees, primary patient donor across labs, window stitching and value/gap jitter; shares C-ME's lab eligibility, marginal transforms and post-processing |
| E | Smoothed-bootstrap patient records and donor lab panels; CART categorical resynthesis; raw-z COPD×time mixed-model means with parameter draws; exact-cell, variability-matched two-donor residual-window blending, iterative slope calibration and source-precision rounding |
| Cb | Bayesian OU generator, enabled only when `$CB_FIT_DIR/converged` exists; default `CB_FIT_DIR=/srv/project/runs/arm_Cb/main/full`. Copies `fit_params.rds` into `gen/<r>/Cb/` and generates with `REUSE_FIT=1`, without a top-lab restriction |
| Ccop | Optional patient-level Gaussian copula, enabled only when `R Scripts/arm_C_copula_synthetic_copd.R` exists; scores `synthetic_Ccop_patients.csv` with lab argument `-` |

C0, Cme, D and Cb reuse each A replicate's patients and lab skeleton; patient analyses
run for A, Ah, B, Ccop and E. E has its own skeleton and receives patient, lab,
slope, ACF and trajectory analyses. E defaults to `PROPER=0` and `PARAM_DRAW=1`:
the source-patient proper-bootstrap fit/pool option was tried and rejected because
replicate spread exceeded model standard errors; parameter draws remain enabled.
Ccop has no lab, slope, ACF or trajectory analyses.
Cb's convergence marker requires every diagnostics group to have `max_rhat < 1.05`
and `min_n_eff > 100`; the driver also rejects unconverged saved fits by default.

E's final generation pipeline:
- Smooth-bootstrap patient records and donor lab panels; `n_labs` is the realized
  lab-row count. Lab-count scaling is lognormal (`LAB_COUNT_LOGSD=0.2`);
  encounter kernel smoothing uses `COUNT_BW_SCALE=3.5`. Reject donor self-matches
  and CART-resynthesize race, insurance and deceased status (`RESYNTH_CATS=1`).
- Fit each lab's raw-z mixed model with COPD×time, age and gender. Transplant residual
  windows from exact COPD×age×gender cells, with broader-cell fallback, excluding
  the skeleton donor's original patient.
- Select random windows, reverse with probability `REVERSE_PROB=0.5`, and blend
  two donors matched on variability: `PAIR_CANDIDATES=20` closest-SD candidates,
  `PAIR_WEIGHT=0.5`, optional pair jitter off (`PAIR_JITTER_SD=0`).
- Use skeleton-donor timing for stitched series, appending population gaps if needed.
  Apply iterative slope-model calibration (`CALIBRATE=1`, `CALIBRATE_ITER=2`),
  then round to source reporting precision before clamping.

## Analyses

| Measure | Specification |
|---|---|
| Patient utility | COPD logistic regression, matching Arms A/B. A cohort with missing `n_encounters` or `n_labs` is rejected instead of silently shrunk |
| Lab utility | Top 10 source lab types: `z ~ copd + age group + gender + (1 \| patient)`; z uses source lab mean/SD |
| COPD x elapsed-time slope | Per top lab: `z ~ copd_public * yrs + age_group_k5 + gender_public + (1 \| pid)`, `yrs = hours / 8766`; summary level `slope` |
| Serial ACF | Consecutive within-patient, within-lab pairs over real elapsed hours; bins `[0,1)`, `[1,6)`, `[6,24)`, `[24,72)`, `[72,336)`, `[336,Inf)`. ACF is `1 - mean((z - prev_z)^2) / (2 * var(z))`, using each dataset's lab variance |
| Trajectory pMSE | One feature row per patient: lab presence/count, mean/SD, mean absolute successive change, median log gap, and patient covariates. Balanced source/synthetic stack; main-effects logistic model with 5-fold out-of-fold predictions and per-replicate permutation nulls (`trajectory` / `logistic_cv`) |

Synthetic lab times use `hours_since_series_start` when present; otherwise they are
drawn from the source per-lab gap law. This lets independent-value arms be compared
on the same elapsed-time basis. ACF bins with fewer than two pairs are not estimated.
The gap law samples only between the 1st and 99th percentiles of real gaps (privacy:
no individual extreme gaps). For the top-10 labs fewer than 1% of real consecutive gaps
are under 1 hour, so synthetic arms produce no `[0,1)` pairs there and that bin drops
out of the ACF error for every arm.

Honest combined intervals use the simple-synthesis rule (Raab, Nowok & Dibben 2016):
`qbar = mean(b_m)`, `T = ubar * (r + 1/M)`, `r = n_synthetic / n_source`.
Intercepts are excluded from aggregate specific measures. Source SE > 10 marks
quasi-separated coefficients as `unstable_in_source` and excludes them.

## C vs D

Cme and D compare parametric repeated-measures synthesis with CART block-trajectory
transplantation on the same A skeleton and lab scope. D fits and generates after Cme
in each replicate, then receives the same lab, slope, serial ACF and trajectory analyses.
`check_original_bars.R` prints `D lab IO combined > Cme` and
`D sign+sig agreement (combined) > Cme` when both lab summaries are present.
For every D pMSE row it prints `D standardized pMSE < Cme`, labeled by level and
propensity model, comparing the matching Cme row; a missing match reports `no`.
These relative comparisons do not replace the absolute criteria (2) or the separate
coverage and non-copying checks in `runs/arm_D/main/check.R`.

## Files

`source/` contains `source.rds` (including per-lab `gaps`), `patient_coefs.csv`,
`lab_coefs.csv`, `lab_varcomp.csv`, `lab_items.csv`, `slope_coefs.csv` and `serial_acf.csv`.

Per-replicate scores live in `reps/<r>/<ARM>_*.csv`: patient/lab coefficients where
applicable, lab variance components, pMSE and permutation rows, plus
`<ARM>_slope_coefs.csv` and `<ARM>_serial_acf.csv` for lab-capable arms.
Serial ACF columns are `itemid, bin, n_pairs, n_patients, acf`;
slope coefficients use analysis names `slope_<itemid>`. Trajectory rows join the
existing `<ARM>_pmse.csv` and carry their own `null_mean` and `null_sd`.
Synthetic files for replicate 1 remain in `gen/1/`; other replicates' large lab
files are deleted after scoring, including C0, Cme, D, E and Cb outputs.
D's `validation_D_privacy_noncopying.csv`, `validation_D_donor_nodes.csv` and
`validation_D_summary.csv` remain in `gen/<r>/D/`; replicate 1's D synthetic lab
file is kept in `gen/1/D/`.
E's `validation_E_privacy_noncopying.csv` and `validation_E_summary.csv` remain in
`gen/<r>/E/`; replicate 1's `synthetic_E_patients.csv` and
`synthetic_E_labevents.csv` are in `gen/1/E/`. The privacy file contains trajectory,
successive-difference, patient-profile and numeric lab-panel noncopying comparisons.
The summary records modeled coverage, donor use, mixed-model and slope-calibration
coverage, pair fallback, and proper-bootstrap status.

For one standalone E generation, run `bash runs/arm_E/main/run.sh` from `/srv/project`.
It writes `runs/arm_E/main/e/`, redirects output to `runs/arm_E/main/e.log`, and writes the
generator exit code into `runs/arm_E/main/done` (presence alone is not success).
`Rscript runs/arm_E/main/check.R [output_directory]` defaults to that `e/` directory,
checks the four exact output contracts, patient identifiers, positive privacy
comparison counts, modeled coverage and skeleton-donor exclusion, and exits
nonzero if any check fails. The standalone check and `check_original_bars.R`
require, for all four privacy comparisons, synthetic exact-match share no greater
than holdout and synthetic median nearest-neighbor distance at least 90% of holdout
in every replicate. `check_calibrated_bars.R` instead calibrates privacy failure
counts against independent real-vs-real splits, as described below.
Calibration controls in `runs/arm_E/main/` are run manually, not by `run_all.sh`:
- `split_control.R`: score independent real patient splits with the utility harness
  to assess the original pMSE gates.
- `null_control.R`: re-score those splits with patient-level permutation nulls
  while keeping lab rows grouped by patient.
- `priv_split.R`: score real-vs-real splits with E's privacy code and write the
  matching-size `privacy_control.csv` used by the final privacy bars.

Other scratch study scripts in `runs/arm_E/main/` are not part of the harness.


### `summary/`

**`specific_measures_by_coefficient.csv`**: one row per arm x analysis x coefficient.
- `J_single`, `J_combined`: interval overlap against source, using replicate 1's own
  optimistic interval and the honest combined interval.
- `I_single`, `I_combined`: probability version (maximum 0.95).
- `d_single`, `d_combined`: absolute coefficient difference / source SE;
  `d_rep_median`, `d_rep_q95` summarize its replicate distribution.
- `band_q05`, `band_median`, `band_q95`: closed-form half-normal reference band,
  scale `sqrt(1 + 1/r)`. Above the band suggests distortion; far below can suggest copying.
- `agree_single`, `agree_combined`: sign and significance (`p < 0.05`) both agree.

**`specific_measures_summary.csv`**: one row per arm x level (`patient`, `lab`, `slope`).
Includes `IO_single`, `IO_combined` (mean interval overlap), `I_mean_*`, `max_d_*`,
the associated coefficients, replicate max-d quantiles, two-sided band checks and
`sign_significance_agreement_*`. `coefficient_correlation_single` is retained for
comparison with the old measure.

**`pmse_summary.csv`**: one row per arm x level x propensity model.
- Patient logistic propensity includes two-way interactions. Lab logistic uses
  `itemid * (z + prev_z + z:prev_z)` plus covariates on a balanced row sample.
  Their ratio/standardized pMSE use Snoke et al. (2018) closed forms.
- CART uses `cp = 1e-4`, `minbucket = 5`; permutation nulls are pooled over replicates.
- Trajectory `logistic_cv` keeps its per-replicate permutation nulls, not CART's pooled null.
- Exchangeable-null rows are added wherever the corresponding original analysis is
  scored: patient `logistic_xperm`, lab `logistic_xperm` and lab `cart_xperm`.
  They reuse the original observed pMSE fits and specifications. Patient logistic
  calibration permutes labels over patient rows and refits `N_PERM` times. Lab
  calibration prefixes source/synthetic patient identifiers to keep them distinct,
  pools their complete lab series, randomly assigns the original number of source
  patients to the pseudo-source group, then rebuilds the balanced lab-row stack
  and refits both propensity models for each permutation. CART controls are unchanged.
  Each new row retains its own per-replicate null mean/SD, including in summary mode;
  `cart_xperm` is not pooled with the original `cart` null.
- Real-vs-real split-half checks in `runs/arm_E/main/split_control.R` and
  `runs/arm_E/main/null_control.R` found that the original patient logistic and lab
  logistic/CART iid-row or asymptotic nulls fail on independent real patient samples,
  while patient-level permutation calibration passes. The original rows are kept
  unchanged for continuity, not treated as attainable E gates. The added permutations
  preserve the existing random-number stream for subsequent analyses.
- Interpret pMSE alongside non-copying checks: a value near the null can also mean near-copies.

**`serial_acf_summary.csv`**: `arm, acf_abs_error_median, acf_abs_error_q95, n_replicates`.
Within each replicate, absolute ACF errors are averaged with source `n_pairs` weights
over matching cells with source `n_patients >= MIN_PATIENTS` and finite estimates on
both sides; the summary reports median and q95 across replicates.

**`lab_variance_components.csv`**: patient/residual variance and ICC per lab,
source versus each arm's replicate median.

`check_original_bars.R [expected_replicates]` keeps the interval, band, agreement and pMSE checks,
adds Cme ACF-error comparisons against A and C0 when present, plus D comparisons
against A, C0 and Cme when present, and reports `C-ME criteria (2)` and `D criteria (2)`:
the arm's lab `IO_combined > .5`, combined sign/significance agreement `>= .8`,
and every original-model standardized median pMSE `< 2` (`logistic`, `cart`,
`logistic_cv` only). C-ME coverage/fallback and privacy
checks are separate in `runs/arm_Cme/main/check.R`; D's are in `runs/arm_D/main/check.R`.

Both `E UNDER ORIGINAL BARS` and `E UNDER CALIBRATED BARS` require all
patient/lab/slope summary rows and the same 21 specific-measure bars: combined IO
above both `.5` and `.7`, single IO above `.5`, combined maximum d below
`1.96 * sqrt(1.1)`, at most 10% above the upper band, at most 50% below the lower
band, and combined sign/significance agreement at least 80%. E's median ACF error
must be below A, C0, Cme and D, with all four controls present.

Each version requires five pMSE rows, all with standardized median below 2 and
median ratio below 1.5:
- Original: patient logistic/CART, lab logistic/CART and trajectory `logistic_cv`.
- Calibrated: patient `cart`, trajectory `logistic_cv`, patient `logistic_xperm`,
  lab `logistic_xperm` and lab `cart_xperm`.

The original script retains the original pMSE definitions, not the added `*_xperm`
rows. The calibrated script uses the same observed fits but replaces the three
null calibrations that fail independent real samples.
Privacy is calibrated against an independent real-vs-real control rather than
requiring chance-sensitive privacy comparisons to pass in every replicate.
From `/srv/project`, produce the control for the final 50-replicate study with:

```sh
Rscript runs/arm_E/main/priv_split.R 50
```

The usage remains `Rscript runs/arm_E/main/priv_split.R <N_SPLITS>`. It retains its
existing console readout and also writes `runs/arm_E/main/privacy_control.csv` with
columns `gate,part,n_splits,n_fail`: one row per trajectory/difference/profile/panel
gate and exact/nearest-neighbor part.
For each of these eight parts, `check_calibrated_bars.R` prints
`E <gate> <part> failure rate not above real-vs-real control (one-sided Fisher p >= .05): yes/no`.
Each bar uses a one-sided Fisher exact test of whether E's failure rate exceeds
the real-vs-real control rate, on the failure/success table for E and the control.
It passes when the p-value is at least `.05`; only the yes/no verdict is printed.
Every control row must still have `n_splits` equal to the expected replicate count.
A raw failure-count comparison would itself reject equal-rate generators roughly
half the time. Fisher calibration instead tests for elevated failures; a copying
generator failing nearly every replicate is rejected when its rate is significantly
above the control. A passing bar is absence of detected excess failures, not proof
of equal rates or privacy.
Missing/invalid controls, missing replicate validation files, missing E directories
or an incomplete replicate set report `no`; missing files cannot merely count as
an allowed privacy failure.

The feasibility evidence uses Arm E's exact privacy code to score an independent
real patient half as synthetic. In the initial 16 splits, failures were:

| Gate | Exact-share failures | Nearest-neighbor failures |
|---|---|---|
| Trajectory | 7/16 | 0/16 |
| Difference | 6/16 | 1/16 |
| Patient profile | 7/16 | 4/16 |
| Lab panel | 8/16 | 3/16 |

The exact-share test has no tolerance, so independent real samples can fail it
at roughly chance rates; demanding all 50 replicates pass every part would
reject an honest independent generator. These initial splits motivate calibration,
not a reusable 50-replicate threshold: generate the matching-size control above.
`check_original_bars.R` still requires all eight privacy parts to pass in every
replicate. `check_calibrated_bars.R` replaces only this strict requirement with the
eight Fisher comparisons; it does not mix the original privacy verdict into its
final calibrated verdict.

Coverage and donor exclusion remain hard all-replicates bars: modeled numeric
share above `.9` and zero value-donor/skeleton-donor overlap. Both retained E
validation CSVs must match their contracts, with positive privacy comparison
counts. These hard requirements enter both final verdicts. Original strict privacy
enters `E passes every original bar: yes/no`; the eight Fisher comparisons enter
`E passes every calibrated bar: yes/no`. Each verdict ANDs every bar in its own
version, not a subset of available rows. No existing arm's original criteria are changed.

## Known caveats

- The Oct 23 run used original Arm A (`..._revised_dplyrfix.R`) with the encounter/death
  ordering bug and possible lab-count overflow to NA, silently dropped by glm. Its
  outputs remain in `prev_20261023_armA_dplyrfix/`; do not cite its A/C/Cb rows.
- The Oct top50 Cb results are **non-reportable**: the fit was unconverged and used
  the first-row OU likelihood bug. Cb is excluded until
  `runs/arm_Cb/main/full/converged` exists (or the explicitly configured converged
  `CB_FIT_DIR` marker). Historical top50 outputs are not an eligible saved fit.
- Arm B fits lab trees on a seed-dependent random sample, so its replicates vary
  the fitted generator as well as the synthesis.
- pMSE depends on the propensity model; each file names that model.
- Cb was fitted twice at full coverage after the first-row fix: `full` (lognormal
  length-scale hierarchy) and `full_v2` (inverse-gamma length-scale prior, measurement-error
  nugget, Kalman likelihood). Neither converged; in both, length-scale draws reached below
  0.25 h and above 2000 h. The gate blocked generation, so Cb is absent from all summaries.
- Final study status (Oct 31, frozen): C-ME passes interval overlap, sign/significance and
  privacy, and has lower ACF error than A and than C-ME v1, but fails standardized pMSE < 2
  (no arm passes at lab or trajectory level) and has higher ACF error than C0. C0's
  estimator is fitted to successive differences, the same quantity the ACF score uses.
  Earlier runs are archived in `prev_20261027_before_armC_rebuild/` (old harness) and
  `prev_20261031_dev20_cme1/` (C-ME v1, 20 reps).
