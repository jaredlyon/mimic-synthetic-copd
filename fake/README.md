# Throwaway Arm C fake-data fixture

Wholly artificial data: no MIMIC inputs, credentials, or existing files are read. Do not commit these throwaway files. Run them on the server in a disposable `/tmp` directory.

```sh
Rscript make_fake.R /tmp/armc-fake
```

Requires only base R and the already-installed `readr`. It fixes seed `20260507` and the RNG algorithms. It writes exactly five CSV files (overwriting those paths on a rerun):

- `p/02_patient_summary_baseline.csv`: 150 source patients, the nine source-02 columns in the corresponding source file's column order.
- `p/03_internal_analytic_dataset.csv`: the nine source-03 columns in the corresponding source file's column order; UTC timestamps are `YYYY-MM-DD HH:MM:SS`.
- `a/synthetic_A_parametric_patients.csv`: 600 synthetic patients, the exact twelve A patient columns and order.
- `a/synthetic_A_parametric_labevents.csv`: the exact nineteen A lab columns and order, without an hours column.
- `truth.csv`: `itemid,param,value`. Values include numbers, labels, and coefficient names; absent parameters have empty values. Rows with itemid `all` describe fixture-wide constants.

Console output is stages, filenames, and a yes/no self-check flag only. Runnable assertions inside the generator check schemas, counts, within-patient index order, exact-duplicate coverage, integer and negative-valued labs, short series, sparse eligibility, two-timescale lab coverage, and inverse-transform reconstruction. No generated patient effects or latent trajectories are saved.

## Labs and expected tiers

| itemid | Category | Raw distribution / transform | Expected tier | Edge exercised |
|---|---|---|---|---|
| 51001 | Chemistry | Lognormal, Box-Cox lambda 0 | `ou` | Patient intercept correlated 0.6 with 51002 |
| 51002 | Chemistry | Lognormal, Box-Cox lambda 0 | `ou` | Patient intercept correlated 0.6 with 51001 |
| 51003 | Hematology | Lognormal, Box-Cox lambda 0 | `ou` | Independent patient effects within category |
| 51004 | Hematology | Rounded count-like, Box-Cox lambda 0.5 | `ou` | Integer values and output rounding |
| 51005 | Hematology | Gaussian with negatives, Yeo-Johnson lambda 1 | `ou` | Female patients only: drop the gender covariate |
| 51006 | Chemistry | Gaussian, Yeo-Johnson lambda 1 | `ri`, reason `few_series` | Every patient has one or two rows, never three; Cb initializer edge |
| 51007 | Hematology | Lognormal, Box-Cox lambda 0 | `a`, reason `few_patients` | Only eight patients, below default MIN_PATIENTS 11 |
| 51008 | Chemistry | Lognormal, Box-Cox lambda 0 | `ou` | Independent re-draws 1–4 minutes after alternate ordinary draws |
| 51009 | Chemistry | Lognormal, Box-Cox lambda 0 | `ou2` | Fast 2-hour and slow 150-hour independent OU components, equal variances, 0.15 nugget share, patient-intercept SD 0.6 |

These are intended fit outcomes, not forced convergence. Fit failures/boundary rejection should be investigated, not relabelled in truth. There are six intended single-OU labs: the five ordinary OU labs plus the minute-redraw lab; they should remain `ou` with `ou2_reason` equal to `ou2_no_gain` or `ou2_boundary`. Lab 51009 is the intended two-timescale `ou2` lab, with 150 patients and 48 observations each; its fixed covariate effects match 51001. All ordinary series have 48 measurements; 51008 has 72. Source covariates span COPD No/Yes, three age bands, and gender F/M; race, insurance, mortality, encounters, and lab counts are present. The female-only lab retains both COPD levels and all age levels.

Regular gaps are an 80/20 mixture of lognormal hours: `(meanlog=log(2), sdlog=.75)` versus `(meanlog=log(336), sdlog=.5)`. Gaps are rounded to seconds and floored at one minute **before** residual simulation. Minute re-draws are inserted in the sorted timeline before simulation, not copied or jittered after generation. Nine rows across 51001, 51003, and 51008 are then duplicated exactly, including their event IDs; they must be removed by C-ME's exact-record cleaning, whereas the minute re-draws must remain.

## Truth scale and recovery

Let `x` be the latent standardized-transform scale before the realized-sample centering used by C-ME. Each source observation is generated as

```
x = X beta + b_patient + u + eps
y_t = tmu + tsd * x
raw = inverse_transform(y_t)
```

The treatment-coded fixed-effect names and values are saved as `beta_<term>`: intercept -0.35, COPD Yes +0.55, age 60–74 +0.12, age 75+ +0.24, gender M +0.18. References are No, 40–59, F. The female-only lab cannot identify the gender effect, so its `fit_beta_gender_publicM` target is deliberately absent.

For OU labs, `sigma` is the **total** residual SD and `nugget` is its measurement-error variance fraction, exactly as in the C-ME design:

```
s2_ou = sigma^2 * (1 - nugget)
u[1] ~ N(0, s2_ou)
rho[j] = exp(-gap_hours[j] / range)
u[j] = rho[j] * u[j-1] + sqrt((1 - rho[j]^2) * s2_ou) * eta[j]
eps[j] ~ N(0, sigma^2 * nugget)
```

The first OU state is stationary, not zero. Innovations, measurement errors, and ordinary gaps are independent; all use the fixture RNG stream. For 51006, there is no OU: residuals are independent `N(0, sigma^2)` and range/nugget are absent. Patient effects have SD `sd_b`; only the Chemistry pair 51001/51002 has correlation 0.6. All other cross-lab patient-effect correlations are zero, and OU/error processes are independent between labs. Correlation is not added to row-level errors.

For 51009, replace `u` by `u_fast + u_slow`, independent stationary OU processes with ranges 2 and 150 hours. Each variance is `0.75^2 * 0.85 / 2`; measurement-error SD is `0.75 * sqrt(0.15)`. `truth.csv` includes `range_fast`, `range_slow`, `s2_fast`, `s2_slow`, `sd_n`, and `expected_tier = ou2`, plus the realized-scale `fit_s2_fast`, `fit_s2_slow`, and `fit_sd_n` targets. Its patient-intercept SD is 0.6. This is genuinely simulated with two recursions, not a mixture of single-OU series.


`transform`, `lambda`, `tmu`, `tsd`, `beta_*`, `sd_b`, `sigma`, `range`, and `nugget` are generating truth. Inverse Box-Cox is `exp(y_t)` at lambda 0 and `(1 + lambda*y_t)^(1/lambda)` otherwise. Yeo-Johnson lambda 1 is the identity on both positive and negative values. The positive-domain assertion stops rather than silently truncating a Box-Cox latent draw. Only 51004 is rounded; its transformation is therefore a discretized approximation, not an exactly continuous Gaussian model.

**Do not compare fitted standardized coefficients directly to generating coefficients.** C-ME centers/scales each observed lab after transformation. At the generating lambda, `fit_tmu` and `fit_tsd` in truth are the realized transformed mean and SD, computed without exact duplicates. Its matching targets are

```
s = tsd / fit_tsd
fit_beta_(Intercept) = (tmu + tsd * beta_(Intercept) - fit_tmu) / fit_tsd
fit_beta_<other> = s * beta_<other>
fit_sd_b = s * sd_b
fit_sigma = s * sigma
```

Range, nugget, and patient-effect correlation are unchanged by this affine rescaling. `fit_*` rows allow correctly scaled recovery comparisons; count-lab targets are approximate because of rounding. The fitted lambda is itself estimated on the specified grid, so finite-sample lambda variation also changes the standardized coefficient scale. Use continuous labs first for recovery, check the estimated lambda, and allow sampling/transform-estimation tolerance rather than requiring equality.

Two-OU variances rescale by `s^2` and its nugget SD by `s`; both ranges stay unchanged. The Cme-2 acceptance check should recover both 51009 ranges within approximately 35% of their truth, retain the single-OU tiers, generate finite values, and compare binned ACF against Cme-1. The quantile gap law uses only the 0.01–0.99 log-hour quantiles, with pooled fallback below 100 gaps or 11 contributing series. Utility source/arm smoke checks must use freshly rebuilt source artifacts, not old mixture-gap caches.


## Arm A control and flag checks

Arm A patient demographics are independently generated with the same level sets. Each synthetic patient has 16 independent Gaussian values per lab (two for 51006); 51005 is again female-only. These draws use each lab's fake-source raw mean/SD, with **no** patient effect or serial correlation. Gaussian A values are not truncated or rounded, including on the count lab: they are an intentionally independent baseline, not another OU sample. `synthetic_lab_index` is strictly increasing across all rows within each patient. Flags are `normal` or `abnormal`; units/fluid/priority are artificial metadata.

Four modeled A rows for 51001 have deliberately reversed reference bounds. C-ME must preserve their existing `normal` flags. Other modeled rows with valid bounds should get flags recomputed from their generated values. Tier-a rows for 51007 must keep A's values and have missing generated hours. C-ME must round modeled 51004 values, preserve A's original column order, append only `hours_since_series_start`, and copy the A patient file byte-for-byte.

To check fit recovery, run C-ME `FIT_ONLY=1`, inspect recovery and tier coverage against truth, then run via `FIT_FILE` with `DRAW_PARAMS=0` for point-estimate checks and `DRAW_PARAMS=1` for joint parameter-draw checks. Fit files must identify as `Cme-2`; Cme-1 reuse must be rejected. Utility source/arm/summary smoke runs can compare independent A with C-ME. Use the short-series lab in Cb smoke inputs to exercise the initializer fix; unconverged short Cb fits must still obey the convergence gate.
