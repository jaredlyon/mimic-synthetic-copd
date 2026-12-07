---
title: Synthetic Longitudinal COPD Cohorts from MIMIC-IV: Comparing Parametric, Tree-Based, and Hybrid Generators on Utility and Privacy
authors: Haroon Ahmed, Daniel Birouty, Jared Lyon, Adithya Rajendra, Ethan Sartory, Leo Zheng · Advisor: Sam Behseta
affiliation: Master of Data Science, University of California, Irvine
team: MDS 07
---

## intro | The Research Problem
- **Access and privacy.** Restricted clinical data limits biomedical research, while de-identification may still pose privacy risks.
- **Why synthetic data?** Synthetic data aims to preserve clinical relationships while protecting patient privacy.
- **Scientific contribution.** Unequal repeated lab measurements carry within-patient and elapsed-time dependence that independent generators discard.

## methods | Approach
{{diagram:grid | Arm A · Parametric; Arm B · CART; Arm C · Mixed effects; Arm D · CART trajectories; Arm E · Hybrid; Arm F · ML hybrid}}
{{diagram:pipeline | MIMIC-IV COPD extract; De-identify; Generate data (Arms A–F); Evaluate utility and non-copying}}
- **Structure.** A and B treat labs as independent baselines. C and D draw patients and lab schedules from a hurdle Arm A; F is an ML hybrid (transformer or VAE) on E's patients.
- **Shared harness.** 50 seeded replicates assess regression recovery, pMSE, serial dependence and non-copying.

## outputs | What Each Arm Produces
- **Synthetic patient profiles.** 8,000 patients per replicate (10× the 800-patient source), preserving demographic, clinical and healthcare-utilization characteristics.
- **Synthetic laboratory records.** Multiple lab measurements per patient, with test types, numeric values, flags, reference ranges and elapsed times.
- **Validation metrics.** Statistical distributions, clinical relationships, and distinguishability between real and synthetic data.

## data | Data
- **Source.** MIMIC-IV COPD subset: 800 patients; 414,977 lab events. PhysioNet credentialed DUA and training required.
- **Records.** patients holds demographic, COPD and mortality information; lab_events links encounters, lab tests, values, units and timestamps.
- **Inputs.** Generators use de-identified patient fields plus restricted timestamped lab events for longitudinal modeling.

## results_a | Results
> Every longitudinal generator (C, D, E and both F implementations) passes all 8 primary tests on the same 50 independent replicates.

{{table:primary | Primary tests, 50 fresh-seed replicates per arm: coefficient CI overlap > 0.5, max gap inside band, sign + significance agreement ≥ 80%, standardized CART pMSE < 2.}}
{{figure:dist | Real vs synthetic, replicate 1 of each arm; peak-normalized; counts and gaps on log(1+x) scales.}}

## results_b | Results (continued)
{{figure:acf | Elapsed-time ACF error: replicate median, bar to 95th percentile.}} {{figure:icc | Per-lab ICC: synthetic (median of replicates) vs real; dashed line = equal.}}
- **C · hurdle skeleton.** Drawing patients and lab schedules from a hurdle Arm A gives mixed effects 8/8.
- **E · donor and count fixes.** COPD-matched donors and variance-preserving count smoothing lifted E from 7/8 and 43/44 to 8/8 and all 44 team-calibrated bars.
- **F · two ML implementations.** Raw-scale path and dithered calibration take the transformer (from 7/8, 37/44; plus gap re-tuning) and the VAE to 8/8 and 44/44.
- **Non-copying.** In all 50 replicates of C–F, synthetic trajectories' median nearest-neighbor distance to real records is at least 0.9× the holdout's.

## limits | Limits and Next Steps
- **Benchmark.** Real-vs-real splits fail some original bars, so the 8 primary tests lead; E and both F variants pass 30/37 original bars.
- **Limits and next steps.** C misses slope, trajectory and serial-ACF bars (35/44); non-copying is not formal privacy, so differential privacy is next.

## references | References
- Johnson et al. (2023). MIMIC-IV, a freely accessible EHR dataset. *Scientific Data*.
- Snoke et al. (2018). General and specific utility measures for synthetic data. *JRSS A*.
- Karr et al. (2006). A framework for evaluating the utility of data altered to protect confidentiality. *Am. Stat.*
- Reiter (2005). Using CART to generate partially synthetic public use microdata. *J. Off. Stat.*
- Raghunathan et al. (2003). Multiple imputation for statistical disclosure limitation. *J. Off. Stat.*
- Sweeney (2002). k-anonymity: A model for protecting privacy. *IJUFKS*.
- Nowok, Raab & Dibben (2016). synthpop: Bespoke creation of synthetic data in R. *J. Stat. Softw.*
- Bates et al. (2015). Fitting linear mixed-effects models using lme4. *J. Stat. Softw.*
