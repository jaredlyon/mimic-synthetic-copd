# Synthetic Longitudinal COPD Cohorts from MIMIC-IV

**Comparing parametric, tree-based and hybrid generators on utility and privacy**

Haroon Ahmed, Daniel Birouty, Jared Lyon, Adithya Rajendra, Ethan Sartory, Leo Zheng · Advisor: Sam Behseta
Master of Data Science capstone (team MDS 07), University of California, Irvine, 2026

Restricted clinical data limits biomedical research, and de-identified releases can still leak. This project builds synthetic COPD cohorts (a patient table plus repeated, unequally spaced lab measurements) from a MIMIC-IV extract. It compares six generator families on how well a researcher's analyses carry over to the synthetic data and on whether synthetic records copy real patients. Repeated labs carry within-patient and elapsed-time dependence that independent generators discard, and most of the work here is about keeping that dependence.

**No data is included.** This repository holds code only: no MIMIC-IV records, no synthetic files, no trained weights and no run outputs.

## Generator arms

| Arm | Approach | Script(s) | Used by the utility harness |
|---|---|---|---|
| A | Parametric, labs independent (patient logits, negative-binomial encounters/labs, per-lab Gaussians) | `R Scripts/arm_A_parametric_multivariate_synthetic_copd_*.R` | A = `..._encounterfix_loglab.R`, Ah = `..._hurdle_loglab.R` |
| B | CART resynthesis, labs independent | `R Scripts/arm_B_cart_tree_synthetic_copd*.R` | `..._revised.R` |
| C | Mixed effects for repeated measures; C0, C-ME and Cb reuse an Arm A run's patients and lab schedule (the final study used a hurdle Arm A skeleton), while C-copula generates patients only | `arm_C_mixed_effects_synthetic_copd.R` (C0 prototype), `arm_C_me_synthetic_copd.R` + `arm_C_shared.R` (C-ME), `arm_C_copula_synthetic_copd.R` (C-copula), `arm_C_bayes_synthetic_copd.R` + `arm_C_bayes*.stan` (Cb, Bayesian OU) | C0, Cme, Ccop; Cb only when its fit has converged (it never did) |
| D | CART block-trajectory transplants on the Arm A skeleton | `arm_D_cart_trajectory_synthetic_copd.R`, `arm_D_exact_cells_adithya.R` (exact-cell variant) | `arm_D_cart_trajectory_synthetic_copd.R` |
| E | Hybrid of A-D: smoothed-bootstrap patients, CART categoricals, COPD x time mixed-model means, exact-cell residual-window donors, slope calibration | `R Scripts/arm_E_hybrid_synthetic_copd.R` | yes |
| F | ML hybrid: a transformer or VAE redraws lab values on Arm E's patients and schedules | `runs/arm_F/main/arm_F_ml_synthetic_copd.py` + `arm_F_finish.R` | own harness in `runs/arm_F/main/` |

`final/` is the standalone release pipeline: stage 1 is Arm E, stage 2 is Arm F (transformer by default, VAE as the alternative), followed by scoring, a two-level validation gate and a privacy-attack suite. `final/README.md` documents it in full, and `final/GATE.md` defines the gate.

## Headline results

All arms were scored on the same 50 fresh-seed replicates. Full numbers are in the poster and the final report.

- Every longitudinal generator (C, D, E and both F implementations) passes all 8 primary tests: coefficient CI overlap, largest coefficient gap inside the reference band, sign and significance agreement, and standardized CART pMSE, each against its fixed threshold.
- Arm E passes every team-calibrated bar after its donor and count fixes. Real-vs-real splits of the source data fail some of the original bars, so the primary tests lead, and E and both F variants pass most but not all original bars.
- C misses the slope, trajectory and serial-ACF bars.
- Non-copying: in every replicate of C-F, synthetic trajectories sit farther from real records (median nearest-neighbour distance) than a fixed multiple of a real holdout's distance.
- Non-copying checks are not formal privacy. Differential privacy is the natural next step.

## Data access

The source is a COPD subset of [MIMIC-IV](https://physionet.org/content/mimiciv/) (patients joined to hospital lab events). MIMIC-IV requires PhysioNet credentialed access, CITI human-subjects training and a signed data use agreement, and each user needs their own approval. Neither the data, anything derived from it, nor the synthetic files and trained models built from it may be shared outside that agreement.

The scripts expect:

- `Data/SmallCopd.csv`: the extract, one row per lab event with patient fields joined (`subject_id`, `hadm_id`, `itemid`, `charttime`, `valuenum`, `valueuom`, reference ranges, `flag`, `label`, `category`, `gender`, `anchor_age`, `copd`, `deceased`, `insurance`, `race`, ...);
- `runs/inputs/deid/`: the de-identified files written by `R Scripts/copd_reidentification_simulation_pipeline_k5_enforced_revised (2).R` (`02_patient_summary_baseline.csv`, `04_baseline_deidentified_release.csv`, ...);
- `runs/inputs/armA_skeleton/`: an Arm A run, which C0, C-ME, D and Cb reuse as their patient and lab-schedule skeleton.

The code was developed on a shared server, and many scripts hard-code the project root `/srv/project`. Clone to that path, or symlink it, to run them unchanged.

Some scripts and docs also point at material that stays private: personal run folders (`runs/arm_*/2026xxxx_*`), earlier result archives (`prev_*`), the advisor's `Research/utility_measures.pdf`, and the Arm F port-gate folder. The poster's figure script (`poster/figures.R`), the C0 metrics runner and a few archived Arm A tests depend on those paths. All shipped generators, the utility harness and `final/` run without them.

## Running without MIMIC access

Each of these runs on wholly artificial data with planted effects:

- `final/fake.sh`: end-to-end self-test of the final pipeline (`final/make_fake.R` builds the data). Run `final/setup.sh` once first to build the Python environment and check the R packages.
- `Rscript fake/make_fake.R /tmp/armc-fake`: fake fixture with known truth for the Arm C fits (see `fake/README.md`).
- `python3 db/fake_csv.py /tmp/fake.csv`: fake rows in the extract's schema, for testing `db/build.sql`.
- `Rscript poster/build.R --placeholder`: builds the poster from fabricated figure data.

On real data, `runs/utility/run_all.sh M PAR` runs M seeded replicates of Arms A-E (plus Cb and C-copula when enabled) with PAR workers, then `check_original_bars.R` and `check_calibrated_bars.R` write yes/no bar reports (see `runs/utility/README.md`). Arm F has its own harness in `runs/arm_F/main/` (`run_all.sh`, `rep.sh`), and its `py.sh` points at a local virtual environment you will need to adjust. `final/run.sh` builds a release and `final/validate.sh` runs the validation sets.

Requirements:

- R: dplyr, tidyr, tibble, readr, stringr, purrr, forcats, data.table, lubridate, MASS, nnet, rpart, partykit, ranger, pROC, lme4, nlme, glmmTMB, pscl, mvtnorm, rstan, readxl, openxlsx, patchwork, ggplot2, and their dependencies;
- poster: officer, flextable, systemfonts, ragg, Lato fonts, and LibreOffice/Poppler for the PDF and PNG exports;
- Python 3 with PyTorch, NumPy and pandas, for Arm F and `final/` stage 2 (Arm F's script also imports Ray);
- DuckDB, for `db/`.

## Repository layout

```
R Scripts/            arm generators A-E, shared C code, utility measures, de-identification pipeline
R Scripts/archive/    earlier Arm A encounter/lab development scripts and their tests
runs/utility/         shared utility harness: replicates, scoring, original and calibrated bar checks
runs/arm_*/           per-arm run wrappers and yes/no checks (arm_F/main holds the Arm F code)
runs/scoreboard/      scoreboard for the primary tests
final/                standalone release pipeline, validation gate and privacy attacks
fake/                 fake-data fixture for Arm C
db/                   DuckDB schema build for the extract, plus a fake CSV generator
poster/               poster build (content.md is the text source)
```

## License and citation

Code is released under the [MIT License](LICENSE). It covers the code only. MIMIC-IV and anything derived from it remain under the PhysioNet data use agreement.

```bibtex
@misc{mimicsyntheticcopd2026,
  title  = {Synthetic Longitudinal {COPD} Cohorts from {MIMIC-IV}: Comparing Parametric, Tree-Based, and Hybrid Generators on Utility and Privacy},
  author = {Ahmed, Haroon and Birouty, Daniel and Lyon, Jared and Rajendra, Adithya and Sartory, Ethan and Zheng, Leo},
  year   = {2026},
  note   = {Master of Data Science capstone, University of California, Irvine. Advisor: Sam Behseta},
  url    = {https://github.com/jaredlyon/mimic-synthetic-copd}
}
```

MIMIC-IV: Johnson, A. E. W. et al. (2023). MIMIC-IV, a freely accessible electronic health record dataset. *Scientific Data* 10, 1.
