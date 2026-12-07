# Synthetic MIMIC-IV COPD cohort: final product

This folder turns the raw MIMIC-IV COPD extract (`Data/SmallCopd.csv`) into a synthetic patient table and lab-event table. The goal is that a researcher's analyses come out the same on the synthetic files as on the real data, while no synthetic record is a real patient. Everything needed to build and check the dataset is in this folder. It calls no code outside it.

## Pipeline

1. **`prep.R`** reads the raw extract. It derives each patient's gender, age band, race group, insurance group, COPD and death status, and encounter and lab counts. Lab events keep their timing, values, reference ranges and flags.
2. **`stage1.R`** builds 8,000 synthetic patients, 10 per real patient.
   - **Patients:** encounter counts are kernel-smoothed on the log scale. Race and insurance are redrawn by CART within COPD-matched groups of at least 5 real patients. Death status is drawn last, from a logistic model on every patient field and both counts.
   - **Lab schedule and timing:** each patient's lab schedule (which labs, how many of each) blends the whole panels of the 5 real patients nearest to it on every patient field, never its own profile donor. Equal-weight lab shares are split, by a multinomial draw, into exactly the patient's lab total, so the patient table is unaffected. Each lab's metadata comes from one of those 5 donors. Gaps come with the residual window, so values and their spacing keep their serial dependence; stitched series use that lab's schedule donor's gaps. All gaps get about 10% noise. `PANEL_METHOD="model"` switches to a conditional Gaussian-copula panel model instead.
   - **Values:** baseline values come from a per-lab mixed model. Residual windows come from two other real patients in the same COPD x age x gender cell, so no real patient's values are copied. Residual patient levels are then reordered across the 30 most prevalent labs to match the real cross-lab rank correlation (Iman and Conover 1982). The reordering happens within lab x covariate cell x series-length strata, so each lab's value distribution is unchanged.
3. **`stage2.py`** redraws the lab values on stage 1's patients and schedule with a learned model. The transformer makes the final dataset; the VAE is the documented alternative. Corrections then map back to the real training patients:
   - each lab's distribution;
   - each series' level and spread, with the mean spread matched within each COPD x age x gender cell;
   - the correlation by time gap.
4. **`stage2_finish.R`** reorders patient levels across labs as in stage 1. It then shifts the learned values until each lab's slope-model coefficients match stage 1's, and recomputes the abnormal flags.
5. **`score.R` and `bars.R`** score the result against the real data. `gate.R` applies [gate v1](GATE.md). `run.sh` releases the `FINAL_ENGINE` dataset only when Level 1 passes and that file is a typical draw from the validated generator, judged against the dev replicates. A release also needs a byte-identical rerun.

| Here | In the project history |
|---|---|
| stage 1 | Arm E (hybrid of Arms A-D) |
| stage 2, `tf` | Arm F transformer (`Ftf1`, with the gap re-tune) |
| stage 2, `vae` | Arm F VAE (`Fvae1`) |

What stage 1 takes from the earlier arms:
- **A:** parameter draws from the fitted model, and Gaussian draws for labs too sparse to model.
- **B:** CART resynthesis of categorical fields.
- **C:** the per-lab mixed model with COPD x time, and the gap distributions.
- **D:** runs of consecutive real residuals from same-cell donors.

## Running

All commands run on the groupproj container from this folder. Outputs go to `out/`, which git never tracks.

| Command | What it does | Time |
|---|---|---|
| `./setup.sh` | Builds `.venv` (PyTorch, NumPy, pandas) and checks the R packages. Run once. | minutes |
| `./fake.sh` | Self-test on wholly artificial data with planted effects. Needs no MIMIC access. | under an hour |
| `./run.sh` | Builds the release; requires the typical-file rule and gate v1 Level 1 before writing final files. | ~30 min |
| `./validate.sh dev` / `confirm` / `reserve` / `fresh` / `cycle1` / `cycle2` | 50 seeded replicates, real-vs-real controls and machine-readable bar reports. | ~4-6 h |
| `PRIVACY_SEED_BASE=<base> ./privacy.sh` | Five 80/20 holdout builds; disclosure attacks and train-on-synthetic utility checks. | ~1.5 h |
| `PRIVACY_SEED_BASE=<base> ./outlier.sh` | Targeted in/out profile and schedule attacks on stage 1; information only. | depends on build settings |
| `Rscript gate.R out/validate/<set> out/privacy <arm> [<control_privacy_root>]` | Writes the two-level verdict and distinct diagnostics; optional pre-fix positive control. | report only |

- **Seeds:** `config.sh` fixes the release seed (20261207) and the seed sets. Any fix is debugged on `dev`. A headline set runs once on frozen code; do not rerun `validate.sh` on an existing set. Earlier headlines used `confirm`, `reserve`, then `fresh`. The round-3 privacy base was 19000. The next cycles use `cycle1` (seed base 1320261400, privacy base 29000) and `cycle2` (1520261500, privacy base 39000). `GATE_SET` defaults to `fresh`; set it for a different headline. See [GATE.md](GATE.md) for the two-cycle stop rule and the 2026-12-03 deadline.
- **Coding:** `SCHEME=k5` switches to the earlier arms' coarser coding (3 age bands; 3 race groups, merged at 80+). This gives like-for-like comparisons with Arms A-D.
- **Final engine:** `FINAL_ENGINE=tf` stays fixed for the current code, selected on round-3 dev before the fresh validation results. From the next cycle, choose on dev with a privacy screen, before the headline:
  1. Consider only engines passing Level 1.
  2. Prefer more Level 2 checks passed.
  3. On a tie, prefer more distinct diagnostics passed.
  4. If still tied, prefer tf. If none passes Level 1, release none.
- **Python override:** `STAGE2_PYTHON=<python>` makes `py.sh` use another interpreter.

On the fake data some report lines read "no" by construction, and none of them is part of the fake gate:
- **Two-way tables and patient pMSE:** every fake patient has nearly the same lab count.
- **Labs ranked 11-20:** the fake set has only nine modellable labs.
- **Release gate:** not evaluated, because it compares the release with 10+ dev replicates and the fake run has 3.

Stage 1 does align residual patient levels across labs (Iman–Conover, see Pipeline), yet the planted lab pair's correlation still comes out at about half its fake-source value in every arm: the alignment matches the ranks of residual levels, not the scored patient-mean regression. The real-data SHAPE and HELD-OUT cross-lab bars measure this.

## Released files (`out/release/`)

- **`synthetic_copd_patients.csv`:** `synthetic_patient_id, gender, age_band, race_group, insurance_group, copd, deceased, n_encounters, n_labs`.
- **`synthetic_copd_labevents.csv`:** `synthetic_patient_id, synthetic_labevent_id, synthetic_lab_index`, the six patient fields, `n_encounters, itemid, category, fluid, priority, flag, valueuom, valuenum, ref_range_lower, ref_range_upper, hours_since_series_start`.

There is no calendar time. `hours_since_series_start` counts from the first value of each patient's series for that lab.

### Analysing one synthetic file

The file has 10 times as many patients as the real cohort. Fitted to it, a model's standard errors come out about a third of what the real data would give, so more results look significant than they should. Multiply every estimated variance by r + 1 = 11 (standard errors by sqrt(11) ≈ 3.3) before testing or building intervals. This is the single-file rule for simple synthesis in Raab, Nowok and Dibben (2016), *Practical data synthesis for large samples*, Journal of Privacy and Confidentiality 7(3). The single-file checks use this rule.

A single file still differs from the real data by estimation noise: its coefficients sit about one real standard error from the real estimates. Significance calls for borderline coefficients therefore differ between files. Conclusions that hold across the 50 validation replicates are the ones the validation supports.

**Lab and slope models need wider intervals still.** The combining rule assumes each replicate's estimates vary by `ubar * r` around the real value. For many lab and slope coefficients, the observed between-replicate variance is larger than that rule allows. The bar reports count them on a "(not a bar)" line per level. Stage 1 draws its coefficients from their sampling distribution, and both stages calibrate toward the draw. For lab-model and slope-model inference, take the variance of the estimate across several synthetic files as the uncertainty when it is larger than the single-file rule gives. Patient-model coefficients show no excess.

## Validation (`validate.sh`, `bars.R`)

[Gate v1](GATE.md), frozen on 2026-11-27, separates release requirements from broader research targets. **Level 1** requires 2 validity checks, 17 privacy vetoes and 10 utility checks (Daniel's 8 plus train-on-synthetic). **Level 2** additionally requires all 24 held-out and slope checks. The 46 distinct diagnostics are always reported, never gate a release, and never by themselves trigger a generator change. Privacy cannot be traded for utility.

Every numerical acceptance cutoff is a project rule unless explicitly described as a contextual literature heuristic. The gate structure and the Level 2 95%-inside rule were chosen after fresh results were seen; they are not retroactive prespecification. Historical section counts and results below remain unchanged. `REFERENCES.md` maps the evidence; `LITERATURE.md` holds the research notes.

| Section | Bars | What passes |
|---|---|---|
| PRIMARY (Daniel's 8) | 8 | Patient COPD model and lab mixed models: CI overlap > 0.5 (Karr et al. 2006), largest coefficient gap inside 1.96·sqrt(1.1) source SEs, sign + significance agreement ≥ 80%, CART propensity pMSE standardised < 2 (Snoke et al. 2018). Combined over 50 replicates. |
| CALIBRATED (diagnostic) | 41 | Historical recalibrated bars, including ACF against the real-vs-real control. Duplicates, PRIMARY/Level 2 twins and replicate-1-only checks do not add diagnostic votes. |
| ORIGINAL (diagnostic) | 33 | The pre-recalibration bars, without the ACF-vs-arm bars. Real-vs-real splits fail some of them. |
| HELD-OUT (diagnostic) | 21 | Death, lab count, abnormal share, variability, cross-lab association, and lab/slope models on labs ranked 11-20. Historical every-coefficient rules stay here. The label does not mean wholly unfitted: eligible lab and slope effects are calibration targets, and death/cross-lab dependence are modelled. |
| LEVEL 2 | 24 | Slope plus the seven held families: combined CI overlap > 0.5; at least 95% of stable non-intercept coefficients strictly inside 1.96·sqrt(1.1) source SEs; sign + significance agreement ≥ 80%. Expected replicate counts required. |
| SHAPE (diagnostic) | 9 | KS distance of lab values, within-patient SD, successive changes, gaps, follow-up, lab and encounter counts, plus ICC and cross-lab correlation differences. Each is within the real-vs-real 95th percentile (project rule). |
| TABLES (diagnostic) | 1 | Two-way tables of the patient fields: worst pMSE ratio < 10; < 3 is information. These are contextual synthpop heuristics, adopted as project rules. |
| VALIDITY | 2 | No impossible records (out-of-range values, backwards time, unknown categories, flags contradicting ranges, duplicate ids), and every real patient category present. |
| SINGLE FILE | report | How many of the 50 replicates pass the single-file checks at their absolute levels: CI overlap > 0.5, at most 50% of coefficients too close, sign + significance ≥ 80% with SEs × sqrt(11), and coverage > 90%. |

**Train-on-synthetic utility (Level 1).** COPD and death forests trained on synthetic patients are tested on untouched real non-members. Each AUROC must be within 0.05 of the corresponding real-trained forest (project rule). `privacy.sh` computes these two checks, but they are utility, not disclosure-risk evidence.

**Typical-file release rule (`run.sh`, `bars.R release`).** Every single-file check is computed on the released file. The file must be no worse than 90% of the dev validation replicates on each check (project rule). Absolute levels are reported beside it. This rule is necessary but not sufficient: `run.sh` also requires gate v1 Level 1. Missing gate inputs stop release. A byte-identical rerun is also required.

This rule replaced a fixed-threshold gate on 2026-11-22, after the first release under the fixed rule failed sign + significance agreement for the patient and lab models. The cause was single-file noise: stage 1 draws its coefficients from their sampling distribution, so one file's estimates sit about one real SE away from the real ones. The agreement measure also counts sign flips on non-significant near-zero coefficients. The change was made after seeing that result and is disclosed as such. There is no reseeding.

**Privacy (`privacy.sh`, `attacks.R`).** Each of five folds builds the whole generator on 80% of the patients and holds 20% out.

| Test | What is measured | What passes |
|---|---|---|
| Membership | AUC of members vs non-members by distance to the nearest synthetic patient, in six views: profile, lab panel, full schedule, lab presence only, lab counts only, first lab values | Panel, schedule, presence and counts: mean AUC ≤ 0.55 and at most 5% of members caught at 1% false alarms (set 2026-11-27 before any result). Profile and first values: ≤ 0.60. These are project rules; the literature gives no accepted threshold. |
| Attribute disclosure | COPD and death guessed from the nearest synthetic patient on known fields | Accuracy on members at most 5 points above non-members (project rule) |
| Reference-calibrated membership | Profile, schedule and trajectory scores adjust nearest-synthetic distance by distance to an independent holdout reference subset | Mean AUC ≤ 0.60, 0.55 and 0.60 respectively (project rules); reference patients are excluded from evaluation |
| Singling out | Synthetic-derived predicates isolating one record; member success compared with holdout and naive baselines | Every fold estimable and normalised excess risk ≤ 0.09 (project rule) |
| Linkability | Overlap of synthetic nearest-neighbour sets on demographics and lab-count features | Every fold estimable and normalised excess risk ≤ 0.09 (project rule) |
| Targeted outlier attack (`outlier.sh`) | Rebuild stage 1 with and without rare and random targets; compare profile/schedule distances and donor-cell presence | Information only; in/out AUC ≥ 0.90 or in-only cell presence are reported (project rules) |

Intervals, raw counts, rare-group results, naive-baseline comparisons and pre-fix positive controls remain information. Gate v1 uses point-estimate vetoes, not upper-confidence-bound vetoes. The 0.09 excess-risk cutoff borrows an analogy from EMA/Health Canada identity-risk guidance; those regulators did not validate it for these attacks.

**Port proof.** `runs/arm_F/20261122_final_port_gate_jlyon/gate.sh` checks the rewrite against the validated arm scripts. On the old coding and the old weights, it reproduces their outputs byte for byte.

## Limitations

- **No formal privacy guarantee.** There is no differential privacy. The non-copying checks (exact matches and nearest-neighbour distances against a real-vs-real baseline) are diagnostics, not proof; Ganev and De Cristofaro show they can pass while outliers leak.
- **Lab schedules come from real panels, blended.** Each synthetic patient's panel blends 5 real patients' panels, and each lab's metadata comes from one of them, so rare labs still trace back to real patients. All four schedule-family membership views pass at AUC ≤ 0.55, with at most 5% of members caught at 1% false alarms. The patient table is still built from one real donor's fields with resynthesis and smoothing; the profile view passes at ≤ 0.60. Under the six-band age coding, a few real patients are alone in their gender x age band x COPD combination.
- **Unique donor cells.** `stage1.R` copies gender, age band and COPD from a bootstrap-sampled donor. A unique source cell can therefore expose extract membership even when no complete synthetic profile copies a real row. The targeted in/out attack reports this mechanism; aggregate non-copying checks cannot rule it out.
- **Strict privacy and analytic-null pMSE (ORIGINAL section).** "Strict privacy gates hold in all replicates" cannot be met even by real data: two halves of the real cohort fail the same gates in 21-30 of 50 splits. The original pMSE bars use a row-level null that ignores repeated rows per patient. The CALIBRATED versions of both are the ones that hold under real-vs-real controls.
- **Slope share above band.** This calibrated bar is computed on the first replicate only, so it moves with one draw. Dev passed it (3 of 80 slope coefficients above band) and confirm missed by one coefficient (9 of 80, 8 allowed), while every combined gap stayed inside the band.
- **Holdout tests audit a twin.** They test a generator built on 80% of patients, not the released file itself.
- **Scored models overlap fitting targets.** Lab and slope models, including eligible labs ranked 11-20, are calibrated to. Death and cross-lab dependence are also modelled. The additional workload broadens validation but HELD-OUT does not mean wholly unfitted or never examined.
- **Lenient shape controls.** The real-vs-real controls compare two halves of 400 patients, whose noise is larger than that of 8,000 synthetic patients vs 800 real ones.
- **Sparse groups.** Groups with fewer than 30 real patients (age 90+, Hispanic/Latino, Other race) have wide intervals.
- **Fold-sensitive Level 1 checks.** Level 1 privacy and train-on-synthetic results come from one set of five holdout folds, and some sit close to their cutoffs. For the released generator, stage 1 only (the released tf arm was not rebuilt on these folds):
  - lab-presence membership passes on the round-3 folds (base 19000; mean AUC between 0.53 and 0.54) but fails on another fold set (base 49000; between 0.555 and 0.56), with byte-identical lab presence and counts;
  - train-on-synthetic death fails on the cycle-1 headline folds (base 29000);
  - calibrated profile membership and train-on-synthetic COPD fail on fold set 89000.

  Separately, train-on-synthetic results can move across their 0.05 cutoff with forest randomness alone. Re-ordering the feature columns, which `tstr_features` does not fix, changed one stored result on fold set 29000 from fail to pass.

  A Level 1 verdict is a verdict on one fold set, not a margin. The release's Level 1 rests on its own headline folds (19000); it is not robust across fold sets.
- **Release terms.** The synthetic files and trained weights are MIMIC-derived. PhysioNet's [derived-project policy](https://physionet.org/about/publish/) says credentialed-source derivatives are shared under the same agreement as the source. Passing attacks does not authorize open sharing. The policy recommends describing re-identification prevention and residual risk; it supplies no numerical release gate. The code is open (DUA clause 9).

## Revisions after the first confirm run (2026-11-23)

The first full dev/confirm/privacy cycle found failing bars outside PRIMARY. A read-only review traced each one to a generator gap, a metric bug or a property of the bar itself. Jared approved the following changes. Because they came after confirm results were seen, the headline numbers come from the `reserve` seed set. No threshold changed.

- **G1 (tried, reverted):** encounter counts smoothed around a covariate-predicted mean instead of the global mean. On the full dev run it fixed none of the 7 encounter two-way-table pairs. It also made the profile nearest-neighbour privacy gate fail in 37 of 50 replicates (11 before, 19 for real-vs-real), because synthetic counts stayed closer to their donors. The encounter pairs remain a known TABLES failure.
- **G6 (tried, reverted):** each lab's schedule drawn from a different covariate-matched real patient instead of one donor's whole panel. Every version passed all 8 privacy bars, including lab-panel and full-schedule membership, and every version failed PRIMARY on a 10-replicate dev screen:
  - Pools by COPD x age x gender: 5/8. Patient lab totals became sums of unrelated draws.
  - Totals then rescaled to the profile donor's: 7/8. That broke the link between each lab's count and its copied series, and patient CART pMSE, lab ACF and slope bars failed.
  - Pools also matched on total-lab-count quintile: 5/8.

  The patient model depends on the joint lab-count profile in a way per-lab recombination does not keep. Round 3 below fixed copied schedules without touching the patient table.
- **G2:** death status is drawn from a logistic model instead of a CART leaf.
- **G3 (tried, reverted):** every series took the schedule donor's gaps. On the dev screen it left gap_hours failing and broke stage 1's serial-dependence bar, so the original timing is back. Gaps remain squeezed toward the middle; SHAPE gap_hours is a known failure.
- **G4:** cross-lab reordering of patient levels, in both stages. Lab-to-lab coefficients were attenuated. A first version reordered across all patients of a lab, and the dev screen showed it shifted lab value distributions. The reordering is now done within lab x covariate cell x series-length strata.
- **Debugging:** every correction was judged on `dev` seeds only (10-replicate screens and full 50-replicate dev runs). `reserve` was run once, on the final code (commit `bf78df7`).
- **G5:** stage 2 matches the mean series spread within COPD x age x gender cells. Within-patient variability lost its covariate pattern in stage 2 only.
- **Metric fixes:**
  - Missing coefficients fail closed.
  - Held-out models check the minimum patient count on the rows actually fitted.
  - The validity audit uses the same boundary rule as flag recomputation.
  - Train-on-synthetic is two-sided ("within 0.05").
  - Membership bootstrap intervals resample patients jointly across folds, and rare-group minima count distinct patients.
- **Reporting:** an info line per level counts coefficients whose between-replicate variance exceeds the combining rule.

## Results after round 2 (code `bf78df7`, superseded by round 3)

**`reserve` seed set (50 replicates, run once).** `FINAL_ENGINE=vae`, chosen by the pre-fixed engine rule on dev (PRIMARY + CALIBRATED: vae 49, tf 48).

| Section | stage1 | tf | vae (then released) |
|---|---|---|---|
| PRIMARY | 8/8 | 8/8 | 8/8 |
| CALIBRATED | 39/41 | 39/41 | 40/41 |
| ORIGINAL | 25/33 | 25/33 | 26/33 |
| HELD-OUT | 18/21 | 15/21 | 16/21 |
| SHAPE | 7/9 | 8/9 | 7/9 |
| TABLES | 0/1 | 0/1 | 0/1 |
| VALIDITY | 2/2 | 2/2 | 2/2 |

- **Calibrated miss shared by every arm:** "profile exact failure rate not above real-vs-real control". The gate failed in 31 of 50 reserve replicates against 21 of 50 control splits (one-sided Fisher p < .05, but p ≥ .01). On dev, the same code failed it in 20 of 50 against 21. Pooled across both sets (51 of 100 against 42 of 100), the same test gives p ≥ .05; this pooled figure is not a bar. The patient file comes from stage 1 in every arm, so the miss is a stage-1 patient-profile property, not an engine one. It is borderline and depends on the seed set, so it is reported, not fixed.
- **Second calibrated miss, stage1 and tf only:** "trajectory logistic_cv standardized pMSE < 2". vae passes it.
- **Lab CART** passes against a 25-permutation null in every arm.
- **Release:** the release gate (typical-file rule against dev) passes for stage1, tf and vae. Running `run.sh` twice reproduces both released files byte for byte.
- **Privacy (`privacy.sh`, 5 folds), every arm, 5 of 8 project rules:**
  - Pass: profile and trajectory membership, both attribute-inference tests, and train-on-synthetic COPD.
  - Fail: lab-panel and full-schedule membership (copied schedules), and train-on-synthetic death.

## Round 3: stop copying lab schedules (2026-11-27)

A review of PhysioNet policy, the synthetic-EHR privacy literature and the project documents concluded that copied schedules had to be fixed before publishing the dataset. The schedule-view membership attack had mean AUC above 0.80. That is a serious release concern under current standards (Carlini et al. 2022, Stadler et al. 2022, Pilgram et al. 2025). It also conflicts with the project's own requirement that the synthetic data not contain real patient records. How `SmallCopd.csv` was extracted is undocumented, so membership in it cannot be treated as uninformative.

- **New fix point:** G6 failed because it changed each patient's lab total, which the patient PRIMARY models and patient CART use. Round 3 rebuilds the schedule after the patient table is final. It keeps each patient's exact lab total, so `synthetic_patients.csv` is byte-identical to the round-2 code at the same seed. This was checked on fake data and on one real seed.
- **Two builders, screened on 10 dev replicates and the existing privacy folds:**
  - **blend:** whole panels of 5 profile-matched donors.
  - **model:** a conditional Gaussian-copula panel model.

  Both passed PRIMARY 8/8 and every privacy bar. Blend won the tie-break, fixed before the screens: more PRIMARY + CALIBRATED bars in every arm (46 against 43-45).
- **Value windows** also exclude each lab's schedule donor, not only the profile donor.
- **Privacy bars, set before any result:**
  - New presence-only and counts-only membership views.
  - The four schedule-family views must reach mean AUC ≤ 0.55 and catch at most 5% of members at 1% false alarms, so that a fix cannot pass by hiding the signal from one view.
- **Headline protocol:**
  - Debugging used `dev` and the existing privacy folds.
  - The headline used the never-run `fresh` seed set and new privacy folds (`PRIVACY_SEED_BASE=19000`), each run once.
  - The engine rule on round-3 dev 50 gave a PRIMARY + CALIBRATED tie (46-46), then SHAPE + HELD-OUT tf 24, vae 23. So `FINAL_ENGINE=tf` was committed before any `fresh` validation result was read. The fresh privacy lines had already been read; they were identical for all three arms.
- **Cost:** three CALIBRATED bars now fail in every arm: slope max gap and the trajectory pMSE pair. Not copying schedules costs that much fidelity.

## Final results (final code `ccaedf2`)

**Headline: `fresh` seed set (50 replicates) and new privacy folds, each run once.** The released engine is the transformer.

| Section | stage1 | tf (released) | vae |
|---|---|---|---|
| PRIMARY | 8/8 | 8/8 | 8/8 |
| CALIBRATED | 38/41 | 38/41 | 38/41 |
| ORIGINAL | 23/33 | 23/33 | 23/33 |
| HELD-OUT | 16/21 | 16/21 | 16/21 |
| SHAPE | 7/9 | 8/9 | 8/9 |
| TABLES | 0/1 | 0/1 | 0/1 |
| VALIDITY | 2/2 | 2/2 | 2/2 |
| Privacy bars | 14/14 | 14/14 | 14/14 |

- **Calibrated misses, every arm:** slope max gap, and trajectory logistic pMSE (standardized and ratio). The ACF bar and the profile-exact privacy gate pass.
- **Lab CART** passes against a 25-permutation null in every arm.
- **Privacy (5 new folds), every arm, all 14 bars:**
  - membership in all six views;
  - the four low-false-alarm bars;
  - both attribute-inference tests;
  - train-on-synthetic for COPD and for death.
- **Release:** the release gate (typical-file rule against round-3 dev 50) passes for stage1, tf and vae. The released files are the transformer's. Running `run.sh` twice reproduces both files byte for byte.
- **Still failing:**
  - encounter two-way tables;
  - gap timing and successive changes (SHAPE);
  - held-out abnormal share, variability, cross-lab and labs 11-20 slopes;
  - the ORIGINAL pMSE and strict-privacy bars, which real-vs-real splits also fail.
- **Interval guidance:** between-replicate variance exceeds the combining rule for 39 of 60 lab and 58 of 80 slope coefficients (tf), and 0 of 11 patient coefficients. See "Analysing one synthetic file".

## Future experiments

None of these was adopted, because each changes the generating algorithm and would need fresh validation:
- model each lab's presence and counts from covariates with a shared dependence structure (built as `PANEL_METHOD="model"` in round 3; it passed the privacy bars and lost to blending on PRIMARY + CALIBRATED);
- condition death on lab summaries as well as patient fields, which may strengthen the death-lab relationships at some cost in disclosure risk;
- give stage 2 each lab's time since its last measurement, and which labs were drawn together;
- repeat the patient's static fields at every step;
- treat simultaneous labs as one panel.

## Data rule

The real extract is covered by the PhysioNet DUA, and the PI's rule is that it is never sent to online LLMs. Scripts print stage names, file names and yes/no lines only. Values stay in files under `out/`. Develop and debug on fake data (`fake.sh`).

## Gate v1 verdict

Current release (code `ccaedf2`, engine tf). Validation: `fresh` set, 50 replicates. Privacy: headline folds, base 19000. Positive control: round-2 copied-schedule folds (`out/privacy_v3`, base 9000). Gate code: `09ea646`. The gate was applied after these results had been seen (see `GATE.md`, Disclosure).

| Block | stage1 | tf (released) | vae |
|---|---|---|---|
| Validity | 2/2 | 2/2 | 2/2 |
| Privacy veto | 17/17 | 17/17 | 17/17 |
| Utility (Daniel's 8 + train-on-synthetic) | 10/10 | 10/10 | 10/10 |
| **Level 1** | **yes** | **yes** | **yes** |
| Level 2 (held-out and slope) | 22/24 | 20/24 | 21/24 |
| **Level reached** | **1** | **1** | **1** |
| Distinct diagnostics passed | 29/46 | 31/46 | 31/46 |

- **Level 2 not passed (tf):** abnormal-flag share (band and decisions), within-patient variability (decisions), cross-lab regression (band; 4 of 63 coefficients outside, 3 allowed). Stage 1 misses only abnormal; vae misses abnormal and variability.
- **New privacy vetoes (all arms):**
  - reference-calibrated membership passes for profile, schedule and trajectory;
  - singling-out and linkability excess risk are at most 0.09.
  - The singling-out attack does not beat its naive baseline, so it is weak evidence either way.
- **Positive control:** plain schedule membership, calibrated schedule membership and linkability all flag the round-2 generator that copied schedules.
- **Upper 95% bounds (information):** five of the six membership views stay under their cutoff; lab presence does not (its point estimate passes).
- **Targeted outlier attack (stage 1, information):**
  - At least one rare target is distinguishable on profile.
  - At least one rare target's gender x age band x COPD combination appears in the synthetic data only when that patient is in the training data. This is the unique-cell exposure described under Limitations.
  - No random target is distinguishable on profile, and none has a cell that appears only with them. At least one random target is distinguishable on schedule.
- **Release:** `run.sh` passes the typical-file rule and Level 1 and writes the tf files. A rerun reproduced both files byte for byte, identical to the files released before the gate.
- **Outcome:** both generator cycles the `GATE.md` stop rule allows have been used, and neither was adopted (below). Cycle 1 failed Level 1 at its headline; the final cycle stopped at its pre-registered pre-screen. This release (tf, code `ccaedf2`) stays.

## Cycle 1 (2026-11-30 to 2026-12-01): not adopted

Plan, audit and decisions: generator-cycle plan revision 2 with its amendment (approved by Jared). Cycle 1 adds no direct calibration to Level 2 regression coefficients. It reuses stage 1's modelled dependence and spread structure. Mechanisms were chosen after seeing Level 2 development results, partly from a single-replicate offline prototype on dev replicate 1, with fresh replicate 1 used only to check direction.

**Changes (commit `a4643ba`, engine choice `e95ddcc`)**
- **Same-sex range metadata** (`panel_blend.R`). Each lab's metadata (reference range, units, flag) came from one of the 5 profile-nearest donors, regardless of sex. In 3 of the 6 scored labs with sex-specific ranges, synthetic rows carried the wrong-sex range more than 5 points more often than real rows. Metadata now comes from same-sex donors when any holds the lab; the mismatch fell to 0 of 6.
- **Lab panels from 8 donors instead of 5** (`panel_blend.R`). The screen found the presence veto failing on a new fold set for the round-3 generator itself (see Limitations). On a stage-1-only pre-screen over two fold sets, 8 donors passed all 17 vetoes; 10 also passed, but 8 was the smallest.
- **Stage 2 inherits stage 1's patient structure** (`stage2_finish.R`). Stage-2 series take stage 1's series means and, within lab x length group, the ranks of stage 1's series spreads. This replaces the realignment to a real-data cross-lab target.
- **Rejected variant:** mapping stage-1 values onto the real lab distribution failed train-on-synthetic COPD on its screen.

**Screens and dev**
- Rescreen at privacy base 59000: Level 1 passes in every arm.
- Dev, 50 replicates: tf and vae both pass Level 1 with Level 2 22/24 and 29/46 diagnostics. Variability and cross-lab pass; only abnormal misses. The engine rule keeps tf at its final tie-break.

**Headline `cycle1`** (50 replicates, privacy base 29000)

| Block | stage1 | tf | vae |
|---|---|---|---|
| Validity | 2/2 | 2/2 | 2/2 |
| Privacy veto | 17/17 | 17/17 | 17/17 |
| Utility | 8/10 | 9/10 | 9/10 |
| **Level 1** | **no** | **no** | **no** |
| Level 2 | 22/24 | 22/24 | 22/24 |
| Distinct diagnostics passed | 29/46 | 30/46 | 29/46 |

- **Not passed:**
  - train-on-synthetic COPD AUROC within 0.05, in every arm;
  - stage 1 also misses the PRIMARY lab CART pMSE;
  - Level 2 misses only the two abnormal checks.
- **Privacy:** every veto passes, and all six membership upper 95% bounds are now under their cutoffs, presence included.
- **Outlier attack:** same pattern as round 3.
  - At least one rare target is distinguishable on profile, and at least one has a unique sex x age band x COPD cell.
  - No random target is distinguishable or unique.
- **Decision:** under the GATE.md replacement rule, cycle 1 does not replace the release. Commit `9d7abe9` restores the round-3 generator files from tag `release-r3`. `GATE_SET=fresh ./run.sh` then reproduces both released files byte for byte. Cycle-1 outputs are kept under `out/*_c1`, the screens under `out/screen_c1*`.
- **Control.** On the same 29000 folds:
  - the round-3 code's stage 1 keeps the COPD gap between 0.03 and 0.05, so cycle 1 widened it;
  - the round-3 code fails train-on-synthetic death on those folds.
  - Cycle 2 starts from a stage-1-only diagnosis of which cycle-1 change widened the COPD gap.

## Final cycle (2026-12-01): stopped at the pre-screen; release unchanged

The last cycle the GATE.md stop rule allows. It was planned from a brainstorming pass: 5 reviewer angles and 5 literature reviews (54 primary sources). Its rules were pre-registered before any result.

**Diagnostic** (report-only): refitting the train-on-synthetic forests on one feature family at a time showed that cycle 1's COPD deficit on fold set 29000 sits in the value features (per-lab mean, spread and step size), not in presence or counts. The conditional presence model (`panel_model.R`) was therefore not pursued.

**Packages**, both on cycle 1 (`a4643ba`), as temporary switches in `stage1.R`:
- **C1:** residual-window donors are sought only among same-COPD pools when any exists (short windows are stitched there), and level smoothing steps through the same-COPD pools before using the whole category.
- **C2:** C1, plus each series of 3 or more values keeps its first donor's spread (with 10% log-scale jitter).

**Pre-screen** (stage 1, fold sets 79000 and 89000, never used before). Advance rule: both train-on-synthetic checks within 0.05 and all 17 privacy vetoes passed, on both fold sets.

| Stage 1 | 79000: COPD / death / vetoes | 89000: COPD / death / vetoes |
|---|---|---|
| Control (cycle 1) | ≤ 0.03 / ≤ 0.03 / 17 of 17 | > 0.07 / ≤ 0.03 / 16 of 17 |
| C1 | 0.05–0.07 / ≤ 0.03 / 17 of 17 | 0.05–0.07 / ≤ 0.03 / 16 of 17 |
| C2 | 0.03–0.04 / ≤ 0.03 / 17 of 17 | 0.04–0.05 / ≤ 0.03 / 16 of 17 |
| Release generator (round 3) | not run | > 0.05 / ≤ 0.05 / 16 of 17 |

- **No package advanced.** On fold set 89000, every variant fails `membership calibrated profile mean AUC <= 0.60`.
  - That view scores the patient table, which no cycle changed: the round-3 generator builds byte-identical patient tables on all 5 folds.
  - C2 was the only variant to keep both train-on-synthetic checks within 0.05 on both fold sets.
- **Decision:** under the pre-registration, the cycle stopped and the round-3 release stays. The screen, dev, confirmation and `cycle2` headline runs were not made. No generator change was committed. HEAD's generator files equal tag `release-r3`, and `out/release` was not touched.
- **Where the next work would go** (future work):
  - the patient-table generator's profile-membership margin;
  - C2-style value coupling;
  - a disclosed gate v2 that estimates train-on-synthetic and membership checks over several fold sets and fixes the forest feature order. It would apply to the release too.
