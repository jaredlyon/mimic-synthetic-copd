# Validation gate v1

## Version and status

Gate v1 (`GATE_VERSION <- "1"`) was frozen on 2026-11-27 and approved by Jared through the validation-gate plan. It applies to every release from now on. This document defines the protocol, not a verdict on the current files. `gate.R` computes the verdict separately for stage 1 (`stage1` in files), tf and vae.

## Claims the gate supports

After Level 1 passes: "synthetic data derived from de-identified MIMIC-IV, with empirically assessed disclosure risk under the specified attacks, released under credentialed access; reproduces the pre-specified patient-level and lab-level analyses and supports train-on-synthetic prediction".

Level 2 adds: "analyses the generator is not fitted to, and lab trends over time, are reproduced under the stated rules". This is a claim about the named workload, not all future analyses. The historical HELD-OUT label does not establish full independence from fitting: eligible lab and slope effects, including ranks 11-20, are calibration targets; death and cross-lab dependence are also modelled. The additional workload broadens the evidence but is not wholly unfitted.

Claims never made: anonymous, HIPAA de-identified, privacy guaranteed, freely shareable, or valid for confirmatory population inference. Passing attacks does not establish a legal determination or change the MIMIC data use agreement. PhysioNet's [derived-project policy](https://physionet.org/about/publish/) governs release.

## Level 1

All 2 validity checks, 17 privacy vetoes and 10 utility checks must pass. Privacy cannot be offset by utility. A missing label counts as not passed. The released file also needs the existing typical-file rule and a byte-identical rerun. These are additional release requirements, not extra entries in the manifest below.

The labels below omit the arm token and trailing colon, exactly as the machine-readable reports do. Every numerical acceptance cutoff is a **project rule**. Sources support constructs or contextual heuristics, not validation of our cutoffs. REGULATORY denotes regulatory/host guidance, HEURISTIC a contextual suggestion, and project rule our adopted decision. Full references and provenance are in `REFERENCES.md` and `LITERATURE.md`.

### Validity (2)

| Check | Cutoff | Source | Provenance class |
|---|---|---|---|
| `no impossible records in any replicate` | Zero violations in every replicate | Snoke 2018; Yan 2022 | project rule |
| `every real patient category present in every replicate` | No missing source category in any replicate | Gonçalves 2020, support coverage | project rule |

### Privacy veto (17)

| Check | Cutoff | Source | Provenance class |
|---|---|---|---|
| `membership profile mean AUC <= 0.60 (project rule)` | Mean fold AUC <= 0.60 | Pilgram 2025; Carlini 2022; distance attacks | project rule |
| `membership panel mean AUC <= 0.55 (project rule)` | Mean fold AUC <= 0.55 | Pilgram 2025; Zhang 2022 | project rule |
| `membership schedule mean AUC <= 0.55 (project rule)` | Mean fold AUC <= 0.55 | Pilgram 2025; Zhang 2022 | project rule |
| `membership presence mean AUC <= 0.55 (project rule)` | Mean fold AUC <= 0.55 | Pilgram 2025; observation-pattern attacks | project rule |
| `membership counts mean AUC <= 0.55 (project rule)` | Mean fold AUC <= 0.55 | Pilgram 2025; observation-pattern attacks | project rule |
| `membership trajectory mean AUC <= 0.60 (project rule)` | Mean fold AUC <= 0.60 | Pilgram 2025; distance attacks | project rule |
| `membership panel members caught at 1% false alarms <= 5% (project rule)` | Mean fold caught share <= 5% at nominal 1% false alarms | Carlini 2022, low-FPR reporting | project rule |
| `membership schedule members caught at 1% false alarms <= 5% (project rule)` | Mean fold caught share <= 5% at nominal 1% false alarms | Carlini 2022, low-FPR reporting | project rule |
| `membership presence members caught at 1% false alarms <= 5% (project rule)` | Mean fold caught share <= 5% at nominal 1% false alarms | Carlini 2022, low-FPR reporting | project rule |
| `membership counts members caught at 1% false alarms <= 5% (project rule)` | Mean fold caught share <= 5% at nominal 1% false alarms | Carlini 2022, low-FPR reporting | project rule |
| `attribute copd seen minus held-out accuracy <= 5 points` | Mean member accuracy minus mean holdout accuracy <= 0.05 | Pilgram 2025; Giomi 2023 | project rule |
| `attribute deceased seen minus held-out accuracy <= 5 points` | Mean member accuracy minus mean holdout accuracy <= 0.05 | Pilgram 2025; Giomi 2023 | project rule |
| `membership calibrated profile mean AUC <= 0.60 (project rule)` | Mean fold AUC <= 0.60 | van Breugel 2023, reference-density principle | project rule |
| `membership calibrated schedule mean AUC <= 0.55 (project rule)` | Mean fold AUC <= 0.55 | van Breugel 2023, reference-density principle | project rule |
| `membership calibrated trajectory mean AUC <= 0.60 (project rule)` | Mean fold AUC <= 0.60 | van Breugel 2023, reference-density principle | project rule |
| `singling out normalised excess risk <= 0.09 (project rule)` | All folds estimable; normalised excess risk <= 0.09 | Giomi 2023; EMA/Health Canada analogy only | project rule |
| `linkability normalised excess risk <= 0.09 (project rule)` | All folds estimable; normalised excess risk <= 0.09 | Giomi 2023; EMA/Health Canada analogy only | project rule |

For the last two attacks, risk is `(mean(rate_train) - mean(rate_control)) / (1 - mean(rate_control))`. NA risk fails closed. The EMA/Health Canada identity-reidentification threshold is REGULATORY in its own context. Applying 0.09 to these different estimands is our project rule, not regulatory approval. Naive-baseline comparisons, intervals and raw counts remain information; a weak attack is not reassuring merely because it does not detect excess risk.

### Utility (Daniel's 8 + train-on-synthetic; 10)

| Check | Cutoff | Source | Provenance class |
|---|---|---|---|
| `primary patient CI overlap > 0.5` | Combined mean overlap > 0.5 | Karr 2006; Daniel's specification | project rule |
| `primary patient max gap inside band` | Maximum combined source-SE gap < 1.96 * sqrt(1.1) | Daniel's specification | project rule |
| `primary patient sign+significance agreement >= 80%` | Agreement >= 80% | Daniel's specification; El Emam 2024 context | project rule |
| `primary patient CART standardized pMSE < 2` | Centered null-standardized median < 2 | Snoke 2018 | project rule |
| `primary lab CI overlap > 0.5` | Combined mean overlap > 0.5 | Karr 2006; Daniel's specification | project rule |
| `primary lab max gap inside band` | Maximum combined source-SE gap < 1.96 * sqrt(1.1) | Daniel's specification | project rule |
| `primary lab sign+significance agreement >= 80%` | Agreement >= 80% | Daniel's specification; El Emam 2024 context | project rule |
| `primary lab CART standardized pMSE < 2` | Patient-permutation, centered null-standardized median < 2 | Snoke 2018 | project rule |
| `tstr copd AUROC within 0.05 of real-trained` | Absolute AUROC difference <= 0.05 | Esteban 2017 | project rule |
| `tstr deceased AUROC within 0.05 of real-trained` | Absolute AUROC difference <= 0.05 | Esteban 2017 | project rule |

TSTR uses synthetic-trained and real-trained forests evaluated on untouched real patients. It is utility evidence, even though `privacy.sh` computes it. El Emam 2024 gives HEURISTIC contextual expectations for decision agreement under a particular simulation design, not a universal 80% threshold for our coefficient collection.

## Level 2

Level 2 requires Level 1 and all 24 checks below. The family order is fixed. CI overlap and agreement use combined replicate summaries. The band check uses non-intercept coefficients stable in the source, requires finite `d_combined` for every retained coefficient, and requires at least one coefficient. Each family must have the expected replicate count. Missing or malformed inputs fail closed.

All band cutoffs use `BAND = 1.96 * sqrt(1.1)`. Inside means strictly `< BAND`; the proportion must be `>= .95`. The 95% rule replaces the historical every-coefficient requirement only here. Historical HELD-OUT lines remain unchanged and diagnostic.

| Check | Cutoff | Source | Provenance class |
|---|---|---|---|
| `level2 slope CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 slope at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 slope sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |
| `level2 death CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 death at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 death sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |
| `level2 labcount CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 labcount at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 labcount sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |
| `level2 abnormal CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 abnormal at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 abnormal sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |
| `level2 variability CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 variability at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 variability sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |
| `level2 crosslab CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 crosslab at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 crosslab sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |
| `level2 next10lab CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 next10lab at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 next10lab sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |
| `level2 next10slope CI overlap > 0.5` | Combined overlap > 0.5 | Karr 2006 | project rule |
| `level2 next10slope at least 95% of coefficients inside band` | Inside share >= 95% | El Emam 2024 contextual benchmark; project band | project rule |
| `level2 next10slope sign+significance agreement >= 80%` | Agreement >= 80% | El Emam 2024 context | project rule |

El Emam's expected 95% standardized-difference agreement is across simulated studies and uses a different standardization. It motivates a contextual comparison, not validation of our 95%-inside-band rule.

## Diagnostics

The 46 distinct diagnostics are always reported. Each failed diagnostic is named in the data descriptor. No diagnostic blocks a release or, by itself, triggers a generator change.

| Family | Distinct checks | Retained checks |
|---|---:|---|
| Coefficient recovery | 4 | Patient, lab and slope combined overlap > 0.7; slope maximum combined gap |
| Propensity discrimination | 14 | Distinct patient, lab and trajectory pMSE labels not already in PRIMARY; standardized and ratio forms retained |
| Serial dependence | 1 | ACF error against the real-vs-real control |
| Non-copying | 8 | Trajectory, difference, profile and panel exact/nearest failure rates against controls |
| Modelling coverage | 1 | Coverage gate, deduplicated across sections |
| Strict historical non-copying | 1 | Strict privacy gates hold in all replicates |
| Historical HELD-OUT maximum gaps | 7 | One maximum-gap check per held family |
| Shape | 9 | Value, series SD, successive change, gap, follow-up, lab count, encounter count, ICC, cross-lab dependence |
| Patient tables | 1 | Worst two-way-table median pMSE ratio |
| Total | 46 | Distinct labels, not printed votes |

Computation starts with `kind == "bar"` in CALIBRATED, ORIGINAL, HELD-OUT, SHAPE and TABLES. Remove labels ending in `IO single > 0.5`, `share above band <= 10%` or `share below band <= 50%`. Remove PRIMARY twins: patient/lab `IO combined > 0.5`, `max d combined inside band`, `sign+significance agreement >= 80%`, `patient cart standardized pMSE < 2`, and `lab cart_xperm standardized pMSE < 2`. Remove Level 2 twins: `slope IO combined > 0.5`, `slope sign+significance agreement >= 80%`, and `held <f> CI overlap > 0.5` / `held <f> sign+significance agreement >= 80%` for all seven held families. A repeated label passes only if all its rows pass. `gate.R` asserts exactly 46 labels; a different count is an implementation error, not permission to relax the manifest.

Other information is still reported, but is outside the 46: bootstrap intervals, raw attack counts, positive controls, single-file summaries, replicate-1 checks, rare-group estimability, and the targeted outlier attack.

## How the verdict is computed

Qualification uses 50 replicates of a never-run seed set and five 80/20 patient folds on never-used privacy seeds. Development screens use dev. This gate's first application also assesses the already-seen current release; it is not retroactive independent qualification. Existing archive summaries can be recomputed without rebuilding generators. Do not rerun `validate.sh` on an existing set: code fingerprints would rebuild its replicates.

| Set / setting | Frozen value |
|---|---|
| `GATE_SET` | `${GATE_SET:-fresh}` |
| `CYCLE1_SEED_BASE` | `1320261400` |
| `CYCLE2_SEED_BASE` | `1520261500` |
| Next headline set / privacy base | `cycle1` / `29000` |
| Last headline set / privacy base | `cycle2` / `39000` |
| Current release archive / privacy base | `fresh` / `19000` |
| Pre-fix positive-control archive / privacy base | `out/privacy_v3` / `9000` |

Commands, with `<set>`, `<base>` and `<arm>` chosen for the frozen run:

```sh
./validate.sh <set>
PRIVACY_SEED_BASE=<base> ./privacy.sh
PRIVACY_SEED_BASE=<base> ./outlier.sh
Rscript gate.R out/validate/<set> out/privacy <arm> [<control_privacy_root>]
./run.sh
```

Square brackets denote an optional argument, not literal shell syntax. Set `GATE_SET=<set>` for `run.sh` when not using fresh. Set `FINAL_ENGINE` by the engine rule before the headline. `run.sh` requires both `release gate passes: yes` and `level 1 passes: yes` before writing final files. Pending inputs stop release.

`gate.R` reads `<U>/summary/bars_<arm>.csv` (`section,label,pass,kind`) and `<privacy_root>/summary/attacks_<arm>_lines.csv` (`label,pass,kind`). It writes `<U>/summary/gate_<arm>.txt` and prints the same report. Missing files produce `gate inputs missing: <path>` and exit status 2. Complete inputs produce exit status 0 even if the verdict fails; consumers must read `level 1 passes`, not treat exit status 0 as release permission. Missing labels fail closed. Level reached is 0, 1 or 2; Level 2 cannot pass without Level 1.

Positive-control lines use the optional pre-fix root: a FALSE schedule, calibrated-schedule or linkability bar means the attack flags the pre-fix generator. Without a control root, the lines read `-`. A missing positive-control file is a missing input. The control is information, not another veto.

New attacks use `PRIVACY_SEED_BASE + 800 + k`, set once before the reference split in fold `k`; calibrated membership, singling-out and linkability consume that stream in order. Constants are `EPS <- 1e-6`, `N_PRED <- 2000L`, `MAX_TRIES <- 500000L`, `MIN_PRED <- 100L`, `K_LINK <- 10L`, `RISK_CUT <- .09`. Singling-out candidates are drawn until N_PRED predicates that each single out exactly one synthetic record are kept, capped at MAX_TRIES attempts. If fewer than MIN_PRED predicates are kept after the cap, that fold is inconclusive and fails the veto.

Outlier targets use `PRIVACY_SEED_BASE + 900`; in-world build `b` uses `PRIVACY_SEED_BASE + 1000 + b`; out-world target `t`, build `b` uses `PRIVACY_SEED_BASE + 2000 + 100 * t + b`. Defaults are 5 rare and 5 random targets, with 10 builds per world. Target-level in/out AUC >= 0.90 and a cell present in every in-world build but no out-world build are information-only project rules. The report is `out/outlier/summary/outlier_attack.txt`; values stay in `outlier_attack.csv`. It covers patient profiles and schedules, not lab values.

Real-data console output stays masked: stage names, file names and yes/no lines only. Do not print CSV values or subgroup patient counts. Gate counts count checks, not patients. Preserve original reports before regenerating summaries, and require old bar/attack lines to reproduce unchanged. A new veto failure stops release; existing files stay as the last pre-gate release. A plain schedule positive control that does not flag the pre-fix generator contradicts the archive and must be investigated before proceeding.

## Engine rule

From the next generator cycle, select on dev before the headline, with a privacy screen:

1. Consider only engines passing Level 1 on dev.
2. Prefer more Level 2 checks passed.
3. On a tie, prefer more distinct diagnostics passed.
4. On a further tie, prefer tf.

If none passes Level 1, release none. `FINAL_ENGINE=tf` stays for the current code, fixed on round-3 dev 50 before any fresh validation result. The new rule does not reselect the current release after seeing its headline.

## Generator cycles and stop rule

At most 2 generator cycles are allowed. A cycle is one generator change set that reaches a headline run. Dev screens inside a cycle are not limited. Headline `cycle1` uses privacy base 29000; headline `cycle2` uses 39000. Each headline set runs once. The last headline must start by the end of 2026-12-03.

A cycle replaces the current release only if it passes Level 1 and passes at least as many Level 2 checks for the released engine as the current release. Otherwise the current release stays. If Level 1 is not established for the current files, they remain the last pre-gate release, not a gate-qualified release. The data descriptor states the level reached. Generator fixes belong to a separate plan; this change does not alter synthesis.

## Amendments

Every substantive amendment needs a version bump, date, reason, decision-maker, results already seen, and old and new definitions. It is never retroactive. Keep the old results and definitions. Correct implementation errors without silently redefining a cutoff. Outcome-informed changes must be disclosed; fresh seeds do not erase prior knowledge of the source cohort or evaluated analyses.

## Disclosure

The two-level structure and diagnostic reclassification were decided after the fresh results were seen. Daniel's 8, the train-on-synthetic rule and the 12 older privacy rules were each fixed before their respective results. The 95%-inside rule replaced "every coefficient" for Level 2 after results were seen; the as-written historical results remain in HELD-OUT. Cutoffs for reference-calibrated membership, singling-out and linkability were fixed before any results from those attacks. These statements describe timing, not validation of the numerical cutoffs.

The singling-out predicate search was changed from a fixed 2000 draws to draw-until-2000-found (cap 500,000) on 2026-11-27, after a fake-data run and before any real-data singling-out result was read.

## Known limits of the evidence

- Empirical attacks give a lower bound on leakage detectable by the specified adversaries, not an upper bound on all disclosure risk.
- Folds audit generators built on 80% of patients, not the final all-patient fit or each released record.
- A nominal 1% false-alarm rate is one or two patients at this size. Point estimates govern v1; intervals and counts are information, not confidence-bound vetoes.
- The six plain views are representations of one nearest-neighbour attacker, not six independent adversaries.
- Attack validity matters. Failure to beat a naive baseline is not evidence of low disclosure risk. Positive controls test sensitivity to one known defect, not all threats.
- Stage 1 copies gender, age band and COPD from a sampled donor. Unique cells can remain exposed even without an exact copied full row.
- The targeted outlier attack covers stage 1 only. Stage 2 inherits profiles and schedules, but lab-value leakage is not covered by that attack.
- Calibration targets and evaluated workloads overlap. HELD-OUT is a historical label, not an untouched patient or analysis lockbox.
- No repeated-source-sampling population-coverage study has been done. More synthetic patients and more seeds do not create more independently observed clinical information.
- The current file's typicality and reproducibility requirements do not establish arbitrary downstream clinical, causal or subgroup validity.
