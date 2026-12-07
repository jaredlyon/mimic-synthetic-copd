# Literature notes (2026-11-22)

This review covers primary sources on generation methods, utility validation, and privacy evaluation. Each claim links its source; on 2026-11-22 every link returned HTTP 200 except the Health Canada guidance. Verdicts (ADOPT / ALREADY COVERED / SKIP) were judged for irregular longitudinal lab data from 800 source patients. REFERENCES.md maps the adopted items to the bars in bars.R and attacks.R. Thresholds these notes call project rules have no literature basis.

## Part 1: generation methods

## Methods table

Sizes below are **source cohort → synthetic output**, not independent effective sample sizes. “NF” means **not found** in the inspected text. Privacy attacks are empirical checks, not differential privacy (DP). No transferable acceptance threshold was found unless stated.

| Method; demonstrated data | Generated unit; timing and missingness | Static conditioning | Privacy | Sizes; verdict |
|---|---|---|---|---|
| [HALO, 2023](https://www.nature.com/articles/s41467-023-41093-0) | Visit-code sequences; discretized inter-visit gaps and lab values; lab-presence codes, not detailed asynchronous lab streams. | Initial demographic/disease-label visit. | Membership, attribute and nearest-neighbour attacks; no DP. | MIMIC-III 46,520; claims 929,268 → training-sized outputs; lab experiment 45,000. **SKIP** full architecture; retain conditioning ideas. |
| [EHR-M-GAN, 2023](https://www.nature.com/articles/s41746-023-00834-7) | Coupled continuous/discrete trajectories; 24 hourly aggregates, imputation; explicitly cannot model original irregularity. | Outcome labels; demographics possible. | Membership attacks; optional DP-SGD experiments. | MIMIC-III/eICU/HiRID: 28,344/99,015/14,129 → task-dependent; augmentation pool 15% of cohort. **SKIP** grid-based replacement. |
| [TimeDiff, 2024](https://arxiv.org/html/2310.15290) | Gaussian value diffusion plus multinomial observation-mask diffusion on fixed grids. | Demographic conditioning not demonstrated. | Membership and nearest-neighbour risk; no DP guarantee. | MIMIC-III/IV/eICU: 26,150/21,593/62,453 ICU stays → task-dependent; augmentation up to 18,000. **SKIP** replacement; borrow mask/value distinction. |
| [TimeGAN, 2019](https://proceedings.neurips.cc/paper_files/paper/2019/file/c9efe5f26cd17ba6216bbe2a7d26d490-Paper.pdf) | Latent sequence GAN with supervised transitions; stocks, energy, simulations, private lung-cancer events including event times. | Static-feature branch in formulation. | DP deferred; no guarantee. | Clinical source/output NF. **SKIP** full GAN; borrow transition evaluation. |
| [RCGAN, 2017](https://arxiv.org/html/1706.02633v2) | eICU vital-sign sequences: four hours, 15-minute medians; incomplete patients discarded. | Labels concatenated at every timestep. | Reconstruction/MMD memorization tests; DP-SGD variant. | 17,693 patients → output NF. **SKIP** preprocessing; retain conditioning principle. |
| [PromptEHR, 2022](https://aclanthology.org/2022.emnlp-main.185.pdf) | Multimodal visit-code sequences; events within an admission treated as contemporary, not timestamped lab values. | Numerical/categorical demographic prompts. | Membership/attribute attacks; no DP. | MIMIC-III 46,520 → training-sized privacy dataset; utility experiments 5,000–50,000. **SKIP** BART replacement. |
| [SynTEG, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7936402/) | Timestamped diagnosis visits; next-visit codes/time learned before conditional GAN synthesis. | History state and age/time; demographic-conditioning experiment NF. | Membership/attribute attacks; no DP. | Vanderbilt 580,054 → total NF; evaluation samples matched held-out size. **SKIP** code generator. |
| [medGAN, 2017](https://proceedings.mlr.press/v68/choi17a/choi17a.pdf) | Aggregated patient code/count vectors; no timing or schedule. | Demographics can be vector fields; not explicit conditional generation. | Presence/attribute attacks; no DP. | MIMIC-III 46,520; Sutter 258,559/30,738 → training-sized outputs. **SKIP** longitudinal mismatch. |
| [synthpop, 2016](https://cran.r-project.org/web/packages/synthpop/vignettes/synthpop.pdf) | Sequential conditional CART; tabular rows; missingness categories/indicators synthesized separately. | Earlier variables or retained predictors. | Leaf-size controls, smoothing, unique-match removal; original method non-DP. | Survey example 5,000 → 5,000. **ALREADY COVERED by stage-1 CART.** |
| [Bonnéry et al., 2019](https://mldscenter.maryland.gov/egov/Publications/publishedresearch/SyntheticLongitudinalData.pdf) | synthpop longitudinal education/workforce application; wide person-level panels, then back-transposition; missingness retained. | Predictor ordering/selection. | Disclosure assessment; no DP. | Approximately 30,000/60,000 → NF. **SKIP** wide expansion for irregular labs. |
| [Tucker et al., 2020](https://www.nature.com/articles/s41746-020-00353-9) | Bayesian-network patient profiles; missing states/nodes and latent variables; not demonstrated asynchronous lab synthesis. | Joint demographic/clinical network. | Clone/inlier/outlier analysis; no DP. | CPRD extract 122,328 → 100,000 draws. **SKIP** replacement. |
| [Health Gym / PhysioNet](https://physionet.org/content/synthetic-mimic-iii-health-gym/1.0.0/) | MIMIC-III hypotension/sepsis GAN datasets; hourly/four-hour grids; measurement indicators. | Sepsis includes age/gender; explicit conditioning NF. | Exact-copy and disclosure-risk checks; no DP. | 3,910/2,164 → same counts. **SKIP** as irregular-data benchmark. |
| [Informative Missingness, 2026](https://arxiv.org/html/2606.17106v1) | MIMIC-III DACMI labs and masks jointly diffused; four-hour bins, seven-day windows. | Observation-recency conditioning; demographics NF. | Privacy assessment NF. | 8,267 admissions, 16,580 windows → 16,000 windows. **ADOPT** recency idea, not resampling. |
| [Latent SDE, 2025 preprint](https://arxiv.org/html/2511.16427v1) | Continuous-time stochastic state-space forecasts; original timestamps, masked missing observations; ICU experiment uses three vitals, not labs. | Baseline covariates/treatments. | Privacy assessment NF. | Approximately 12,000 ICU stays → forecasts, not released synthetic cohort. **SKIP** replacement. |
| [MeLD, 2026](https://www.nature.com/articles/s41467-026-74492-0) | HIV visit trajectories; generated gaps, missingness and termination masks; latent diffusion. | Demographic prefix. | Empirical privacy attacks; no DP. | 49,606 → ten datasets of 42,165. **SKIP** new model; relevant schedule precedent. |
| [TimeAutoDiff, 2025](https://arxiv.org/html/2406.16028v3) | Mixed-type latent diffusion; nonclinical benchmarks; supplied timestamps and task masks. | Metadata conditioning. | Train/test closest-record audit; small-data replication observed. | Dataset-dependent; output counts NF. **SKIP** replacement at n=800. |

## Design ideas that transfer to us

1. **Condition values on observation recency and testing context.** The DACMI paper adds per-lab elapsed-since-observation inputs. Its ablation improved mean marginal EMD from 0.11 to 0.10 against a real–real reference of 0.05, but underestimated missingness; no pass threshold. **ADOPT** an experimental recency/panel-context input: small code, **algorithm change**, therefore outside the byte-identical port.

2. **Evaluate next-observation predictive utility.** TimeGAN/TimeDiff train predictors on synthetic sequences and evaluate real next-step error, comparing against real-trained predictors; lower error and proximity to real performance counted as better, without a universal cutoff. Adapt to actual elapsed gaps, using patient holdouts. **ADOPT** small evaluation-only addition; no generator change.

3. **Check training loss respects structural absence.** [Mosquera et al.](https://link.springer.com/article/10.1186/s12874-023-01869-w) synthesize baselines with trees, then condition an LSTM on them; attribute loss includes only attributes relevant to each event. They used 100,000 training/20,000 validation patients and reported 68% mean hazard-ratio CI overlap. **ADOPT** padding/absent-lab loss audit; small code if needed, **algorithm change if corrected**.

4. **Keep static context available throughout generation.** RCGAN repeats labels at every step; PromptEHR’s demographic prompts improved held-out perplexity. **ADOPT** an ablation of repeated context versus prefix-only conditioning; small code, **algorithm change**, not evidence that it necessarily helps our transformer.

5. **Preserve sequence-level variation, not merely marginals.** [Kühnel et al.](https://www.nature.com/articles/s41598-024-62102-2) encoded longitudinal visits jointly on 1,312 participants; improved temporal dependencies mattered beyond matching distributions. **ALREADY COVERED by our ICC, within-patient spread and temporal tests**; wholesale VAMBN adoption unnecessary.

## Things the literature does that we deliberately should not copy

- **Regularization by destroying the schedule:** EHR-M-GAN aggregates/imputes; RCGAN excludes incomplete patients. **SKIP** both: they change the target population/process.
- **Treating nonsignificant tests as equivalence:** Tucker reports distribution-test p-values, but also compares real–synthetic against real–real distances. **ADOPT** the latter principle, already planned; **SKIP** “p>0.05 means faithful.”
- **Assuming large-model results transfer to 800 patients:** TimeAutoDiff explicitly found replication on some datasets below 5,000 sequences. **SKIP** architecture escalation without patient-held-out evidence.
- **Claiming DP inevitably destroys utility at n=800:** these papers do not establish that threshold. **SKIP** that claim; non-DP release remains an empirical-risk decision.

## How others handle timestamps and lab schedules

HALO, SynTEG, Mosquera and MeLD **generate timing variables**. TimeDiff and Health Gym generate grid-based observation patterns; they do not reproduce unrestricted event timestamps. Latent SDE evaluates values at supplied times.

TimeAutoDiff explicitly treats timestamps as auxiliary inputs. MeLD specifically warns that reusing real timestamps can increase privacy vulnerability. **ADOPT** schedule-only linkage testing on lab identities, counts and gaps—not just values or panel-count summaries. A numerical schedule-copying safety threshold was **not found**.

## Open questions for our team

1. Does stage 2 condition on per-lab recency and concurrent panels?
2. Are ties handled as simultaneous panels rather than arbitrary causal order?
3. Does privacy evaluation attack complete schedule fingerprints?
4. Are padding masks distinct from genuinely unobserved labs?

### Upstream code references

External reference files:

- [`models/ETDiff/mixed_diffusion.py`](https://github.com/MuhangTian/TimeDiff/blob/main/models/ETDiff/mixed_diffusion.py) — Value/mask objectives.
- [`evaluate/utility.py`](https://github.com/MuhangTian/TimeDiff/blob/main/evaluate/utility.py) — Predictive utility reference.
- [`evaluate/privacy.py`](https://github.com/MuhangTian/TimeDiff/blob/main/evaluate/privacy.py) — Privacy-metric reference.

A directly matched mixed-effects irregular-lab synthesizer was not found. Empirical attack success does not establish anonymity.
## Part 2: utility validation

## Metric inventory

“None stated” means no numerical acceptance cutoff—not that the source lacks a preferred direction. Holdout means independent patients, not randomly separated lab events.

| Metric | Source | Definition; comparison | Source’s good convention; holdout? |
|---|---|---|---|
| Dimension-wise distribution | [Yan, Table 1/Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9734113/) | Mean absolute prevalence difference for binary features; Wasserstein distance for continuous features, real versus synthetic. | Lower; none stated. No. |
| Column-wise correlation | Yan | Mean absolute cellwise difference between Pearson correlation matrices. | Lower; none stated. No. |
| Latent cluster analysis | Yan | Stack datasets, PCA retaining **80% variance**, cluster; calculate log mean squared deviation of cluster real proportions from **0.5**. | Lower; none stated. No; equal-size convention. |
| Clinical knowledge violation | Yan | Frequency of contradictory records; study tested gender-specific diagnosis violations. | Lower; none stated. No. |
| Medical concept abundance | Yan | Normalized Manhattan distance between histograms of distinct concepts/patient; **20 bins**, Methods. | **0** identical, **1** maximally different; no cutoff. No. |
| TSTR | Yan; [Esteban §3.1.2](https://arxiv.org/html/1706.02633v2) | Train synthetic, test independent real; compare AUROC/AUPRC with real-trained baseline. | Close to baseline; none stated. Yes. |
| TRTS | Yan; Esteban | Train real, test synthetic; examines feature–label consistency. | Higher; none stated. Independent real training/evaluation used. |
| Feature selection | Yan | Shared important features divided by number selected; SHAP-ranked features retaining **90%** real-model performance. | Higher; none stated. Prediction evaluation uses holdout. |
| MMD | [El Emam, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9030990/) | Kernel distribution discrepancy: \(E k(R,R')+E k(S,S')-2E k(R,S)\). | Lower; none stated. Not intrinsically. |
| Copula Hellinger | El Emam | Distance between Gaussian-copula representations of joint distributions. | **0** identical; range **0–1**; no cutoff. No. |
| Wasserstein; cluster measure | El Emam | Transport distance; cluster-wise real/synthetic mixing discrepancy. | Lower; none stated. No. |
| predictionMSE | El Emam | Distinguishability based on predictions on held-out real/synthetic records, unlike in-sample propensityMSE. | Lower; none stated. Yes. |
| Standardized pMSE | [Snoke §4](https://arxiv.org/html/1604.06651v2) | \(pMSE=N^{-1}\sum(\hat p_i-c)^2\); ratio \(pMSE/E_0(pMSE)\), or centered null-standardized score. | Null means **1**, **0**, respectively; not cutoffs. No. |
| Cross-classification | [Gonçalves, Eq. 8 onward](https://link.springer.com/article/10.1186/s12874-020-00977-1) | Predict each variable from others; compare performance across real/synthetic test domains by ratio. | “Close to **1** is ideal”; no tolerance. Yes. |
| Support coverage | Gonçalves | Mean categorical support-cardinality ratio, synthetic/real. | **1** perfect coverage, assuming valid categories. No. |
| Log-cluster | Gonçalves, Eq. 7 | \(\log[G^{-1}\sum_g(n_{gR}/n_g-c_R)^2]\), with \(c_R=n_R/(n_R+n_S)\). | Lower; none stated. No. |
| α-precision; β-recall | [Alaa, Eqs. 4–6](https://arxiv.org/html/2102.08921v2) | Synthetic mass inside real α-support; real mass inside synthetic β-support. | Ideal curves \(P_\alpha=\alpha,\ R_\beta=\beta\); integrated scores **1**. No cutoff; no intrinsic holdout. |
| Authenticity | Alaa §4 | Fraction whose nearest-training distance exceeds that neighbour’s nearest-other-training distance. | Higher; none stated. Requires training records, not holdout. |

These are **all eight Yan utility metrics** and all six El Emam broad metrics, including propensityMSE. El Emam validated **method ranking**, not universal acceptance thresholds: copula Hellinger ranked logistic-prediction utility best in their experiment.

## Replication-of-analysis studies

- **[Foraker](https://pmc.ncbi.nlm.nih.gov/articles/PMC7886551/):** judged distributions sufficiently similar when comparisons were nonsignificant, **\(P>0.05\)**; also compared correlations, spatial patterns and sepsis-model accuracy, precision, recall, F1 and AUROC. Sepsis evaluation included **20% holdout** and five-fold CV. No numerical equivalence margin or CI-overlap gate was stated.  
  **SKIP** nonsignificance-as-equivalence; low power with 800 patients can conceal important errors.

- **[Reiner Benaim](https://pmc.ncbi.nlm.nih.gov/articles/PMC7059086/):** compared proportions, ORs, HRs and survival curves across five synthetic datasets. Reported synthetic estimates/curves lying within **real 95% confidence limits**, consistent conclusions and comparable CI widths. For three studies, **1,000 syntheses** estimated bias—mean synthetic estimate minus real estimate—and its range. No universal standardized-difference cutoff.  
  **ALREADY COVERED by coefficient recovery and planned held-out analyses**; point-in-real-CI is complementary, not equivalent to overlap.

- **[Azizi](https://pmc.ncbi.nlm.nih.gov/articles/PMC8055130/):** used average proportional CI overlap for Goodman–Kruskal tau and Cox HRs, setting disjoint overlap to zero. All bivariate overlaps exceeded **50%**; headline HR overlaps were **61%/86%**. These are reported outcomes, not a validated universal pass threshold.  
  **ALREADY COVERED by CI overlap**.

- **[Rankin](https://pmc.ncbi.nlm.nih.gov/articles/PMC7400044/):** compared TSTR versus real-trained accuracy, precision, recall, F1 and whether the winning classifier stayed the same; **10 randomized 75/25 splits**, five classifiers, 19 datasets. No acceptance cutoff.  
  **ADOPT** paired predictive comparisons, not winner agreement alone.

The project's **80% sign/significance** requirement is a project rule; these papers do not establish it.

## Longitudinal and time-series specific tests

**[TimeGAN §5](https://papers.neurips.cc/paper/8789-time-series-generative-adversarial-networks.pdf)** uses post-hoc sequence discrimination and synthetic-trained next-step prediction, scored by MAE. Its [official implementation](https://github.com/jsyoon0823/TimeGAN/blob/master/metrics/discriminative_metrics.py) defines discriminative score as \(|accuracy-0.5|\): **0**, not 0.5, is ideal. No acceptance cutoff. Its irregular-events dataset includes event timings; irregular labs therefore require timing/type inputs, not event index alone. **ADOPT** prediction; sequence discrimination largely overlaps trajectory pMSE.

**[EHR-M-GAN](https://www.nature.com/articles/s41746-023-00834-7)** compares ACF curves using RMSE, timepoint means/SDs and lagged cross-feature correlation matrices. It uses fixed hourly grids—not native irregular sampling. **ALREADY COVERED by elapsed-time ACF and planned correlation/spread tests**, except lagged cross-lab dependence.

**[SDMetrics InterRowMSAS](https://docs.sdv.dev/sdmetrics/data-metrics/quality/interrowmsas)** is \(1-KS\) between pooled consecutive-value differences; **1** ideal, no cutoff. **ADOPT** only gap-stratified; unconditioned differences confound physiology with sampling intervals. [LSTM efficacy](https://docs.sdv.dev/sdmetrics/metrics/metrics-in-beta/ml-efficacy-sequential) uses synthetic/real predictive-score ratios. [Detection documentation](https://docs.sdv.dev/sdmetrics/metrics/metrics-in-beta/detection-sequential) inconsistently describes a best score of 1 while specifying \(1-accuracy\); **SKIP** as an acceptance gate without implementation verification.

[Synthcity’s temporal evaluator](https://github.com/vanderschaarlab/synthcity/blob/main/src/synthcity/metrics/eval_performance.py) passes observation times and compares real-trained/synthetic-trained \(R^2\), including out-of-training-real evaluation. No cutoff. **SKIP** importing the framework; reuse the evaluation design.

## Verdicts for our suite

Ranked additions; adaptations below are proposed implementation choices, not published thresholds:

1. **ADOPT paired TSTR:** predict COPD/death from prespecified patient-level trajectory summaries; report synthetic-minus-real AUROC/AUPRC on identical untouched patients. Match training sizes for the primary comparison. **No convention: calibrate against real-vs-real control.** [Esteban](https://arxiv.org/html/1706.02633v2)

2. **ADOPT next-observation forecasting:** per-lab, patient-averaged MAE predicting the next observed value from past values, lab identity and next gap; compare synthetic-trained versus real-trained predictors. **No convention: real-vs-real control.** [TimeGAN](https://papers.neurips.cc/paper/8789-time-series-generative-adversarial-networks.pdf)

3. **ADOPT low-order utility tables:** two-way tables, selected three-way tables, fixed real-derived continuous bins; report null-standardized pMSE and worst cells. [Synthpop §4–5](https://cran.r-project.org/web/packages/synthpop/vignettes/utility.pdf) suggests ratios **“below 10,” preferably “below 3”**—a practical heuristic, not longitudinal validation.

4. **ADOPT schedule fidelity:** KS distances for per-lab gaps/counts and total follow-up, stratified by COPD; include zero-measurement frequencies. **No convention: real-vs-real control.** Timing inclusion is supported by [TimeGAN](https://papers.neurips.cc/paper/8789-time-series-generative-adversarial-networks.pdf); these specific distances are our adaptation.

5. **ADOPT clinical/support audit:** invalid-category and deterministic relational-violation fractions; categorical coverage \(|S\cap R|/|R|\). Zero impossible records is a project requirement; coverage’s published ideal is **1**. [Yan](https://pmc.ncbi.nlm.nih.gov/articles/PMC9734113/); [Gonçalves](https://link.springer.com/article/10.1186/s12874-020-00977-1)

**ALREADY COVERED:** marginals by planned KS; linear dependence by planned cross-lab correlation; discrimination by patient/trajectory pMSE; replication by coefficient recovery; authenticity’s purpose by non-copying and planned attacks.

**SKIP:** TRTS alone—it misses mode collapse; additional MMD/Hellinger/log-cluster gates—representation-sensitive, redundant at this sample size; t-SNE overlap or trajectory clustering as pass criteria—no transferable cutoff found.

## Conventions for reporting

Report per-release results plus stochastic variability: El Emam averaged **20 draws**; Yan trained **five times and selected three**—disclose selection rather than copying it silently. [Raab](https://journalprivacyconfidentiality.org/index.php/jpc/article/download/407/390/419) distinguishes population inference from reproducing original-sample analyses; 10× synthesis does not supply 10× independent clinical information.

[Dankar’s institutional abstract](https://research.uaeu.ac.ae/en/publications/a-multi-dimensional-evaluation-of-synthetic-data-generators/) separates attribute, bivariate, population and application fidelity. **Abstract only:** publisher full text was blocked. Report these dimensions alongside privacy, not one aggregate score. [Snoke](https://arxiv.org/html/1604.06651v2) warns that tuning to analysis models can conceal model inadequacy.

### Upstream code references

- `metrics/discriminative_metrics.py` — TimeGAN score definition.
- `metrics/predictive_metrics.py` — TimeGAN forecasting reference.
- `src/synthcity/metrics/eval_performance.py` — Temporal holdout design.

Risk: literature heuristics do not establish equivalence or privacy guarantees.
## Part 3: privacy evaluation

## Attack and metric inventory

Notation: \(T\)=training patients, \(H\)=untouched holdout, \(S\)=released synthetic patients. **Observed results are not acceptance thresholds.**

| Name/source | Threat model and exact procedure | Holdout/control | Output and stated interpretation | Verdict |
|---|---|---|---|---|
| Attribute inference—[Yan 2022](https://www.nature.com/articles/s41467-022-35295-1) | Knows demographics plus 256 common phecodes; Euclidean 1-NN predicts remaining attributes. Entropy-weighted binary F1/continuous accuracy; continuous closeness threshold 0.1. | Targets training patients; no control correction. | [0,1]. Results section calls <0.333 “low” by dividing the range into thirds—not a validated safety boundary. | **ADOPT** attack, not cutoff. |
| Membership—[Yan](https://www.nature.com/articles/s41467-022-35295-1) | Knows complete target record; declares membership when minimum Euclidean distance to \(S\) is <2; sensitivity experiment uses 5. Continuous fields normalized [0,1]. | Training versus evaluation patients, split 70:30. | F1 [0,1]; same heuristic <0.333 classification. | **ALREADY COVERED by planned nearest-synthetic MIA**, except reporting. |
| Meaningful identity disclosure—[El Emam 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7704280/), [Yan](https://www.nature.com/articles/s41467-022-35295-1) | Identified population registry plus quasi-identifiers. Risk \(=\max\{N^{-1}\sum w_s/f_s,\ n^{-1}\sum w_s/F_s\}\), where \(w_s=(1+\lambda_s)I_sR_s/2\); \(f,F\)=sample/population equivalence sizes, \(I\)=synthetic match, \(R\)=meaningful sensitive-information gain. | Population counts, not holdout. | [0,1]; El Emam Methods uses **0.09**, with ≥5% sensitive variables learned. Yan uses ≥1%. | **SKIP** full estimator without defensible population counts. |
| NNAA/privacy loss—[Yale open companion, §2.2](https://raw.githubusercontent.com/TheRensselaerIDEA/synthetic_data/master/paper/Synthesizing%20Quality%20Open%20Data%20Assets%20from%20Private%20Health%20Research%20Studies.pdf) | \(AA(A,B)\)=balanced fraction whose nearest *other* neighbour belongs to their own set; loss \(=AA(H,S)-AA(T,S)\). | Equal-sized samples; Yan repeatedly subsamples. | AA [0,1], ideal 0.5; signed loss [-1,1], ideal 0. Yan attributes **0.030** acceptance to Yale. | **SKIP** as additional gate: weaker than attacks. |
| Anonymeter—[Giomi 2023, §§4–5](https://petsymposium.org/popets/2023/popets-2023-0055.pdf) | **Singling out:** synthetic-derived predicates isolating exactly one real record. **Linkability:** disjoint known feature sets yield intersecting synthetic k-NN indices. **Inference:** closest synthetic record on known fields supplies secret. | Same attacks against \(T,H\), plus random baseline. \(R=(r_T-r_H)/(1-r_H)\); singling-out adjusts unequal dataset sizes. | Implementation clips risk/CIs to [0,1]. No universal cutoff; attacks failing to beat random baseline are invalid, not reassuring. | **ADOPT** control-calibrated attacks. |
| Privacy gain—[Stadler 2022, §§3–4](https://www.usenix.org/system/files/sec22-stadler.pdf) | Knows generator algorithm, reference data and target. Train shadow generators with/without target; classify synthetic summaries using RF. Advantage \(=\mathrm{TPR}-\mathrm{FPR}\); \(PG=1-\mathrm{Adv}\) for membership. | Explicit target-in/target-out experiments. | PG ideal 1; 0 means no improvement over raw release. No release cutoff. | **ADOPT** targeted outlier experiment. |
| DOMIAS—[van Breugel 2023](https://proceedings.mlr.press/v206/breugel23a/breugel23a.pdf) | Knows \(S\), target and independent reference data; score \(\hat p_S(x)/\hat p_{\mathrm{population}}(x)\), using BNAF or KDE. | Independent reference plus member/nonmember evaluation. | AUROC, accuracy, high-score precision; chance AUC 0.5. No acceptable-risk cutoff. | **ADOPT** low-dimensional calibrated attacker. |
| LOGAN—[Hayes 2019, §4](https://petsymposium.org/popets/2019/popets-2019-0008.pdf) | Black-box: train GAN on generated samples; rank candidate records by discriminator output, select known training-set count. White-box uses victim discriminator. | Candidate nonmembers; auxiliary-information variants. | Top-ranked recovery “accuracy”; baseline depends on membership prevalence. No cutoff. | **SKIP** image-GAN machinery. |
| Tabular reconstruction MIA—[Hyeong 2022, §2.2](https://arxiv.org/html/2208.08114v2) | Black-box nearest generated record by Euclidean reconstruction distance; white-box optimizes latent input. | Members/nonmembers; split fraction not found. | AUROC: 0.5 random, 1 perfect; no cutoff. | **ALREADY COVERED by planned distance MIA**. |
| CAP/TCAP—[Taub thesis, chs.6/8](https://pure.manchester.ac.uk/ws/portalfiles/portal/188967004/FULL_TEXT.PDF) | Known categorical key \(K\), secret \(V\). CAP \(=\hat P_S(V_{\mathrm{true}}\mid K)\). TCAP selects synthetic key groups with homogeneous secret, then measures correctness in real matches. | CAP compares original and marginal-frequency baseline; TCAP excludes unmatched keys as undefined. | [0,1]; TCAP near 0 safer, near 1 riskier; no numeric cutoff. | **ADOPT** with attack coverage reported. |
| Presence/attribute disclosure—[medGAN, §4.4/App.F](https://proceedings.mlr.press/v68/choi17a/choi17a.pdf) | Presence: threshold minimum Hamming distance. Attribute: known random codes, k-NN majority vote predicts unknown codes. | 80:20 split; presence samples equal member/nonmember counts; attribute targets 1% of training patients. | Precision/recall; no formal cutoff. | **ALREADY COVERED by planned attacks**, after strengthening. |
| Longitudinal signatures—[Zhang 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8766950/) | Contrastively encode episode sequences using conditional proxy augmentations; rank membership by aggregate or maximum embedding similarity. | Equal source/holdout/auxiliary thirds. | Precision versus targeted fraction; 0.5 chance under balanced candidates. No universal cutoff. | **ADOPT** schedule-signature concept, not large encoder. |
| DCR/NNDR—[Ganev–De Cristofaro, §2.3](https://arxiv.org/html/2312.05114v4) | DCR \(=d_1\); NNDR \(=d_1/d_2\), synthetic-to-real nearest neighbours. | Reviewed convention compares synthetic→training against holdout→training. | DCR ≥0; NNDR [0,1]. Reviewed tests require synthetic **5th percentile ≥ control**, not universal standards. | **ALREADY COVERED by non-copying diagnostics**. |

## Membership inference: design details that matter

**AUC ≤0.60 has no validated acceptance support in these sources; it is a project-chosen tolerance.** Yale’s open companion instead flags AUC >0.50 as potential leakage.

Experimental designs differ: Stadler uses **10 shadow models**, five random and five outlier targets; DOMIAS reports **eight runs**, balanced member/nonmember evaluation, and examples with 500 training/10,000 reference records. Zhang uses thirds, not 80:20. None establishes a mandatory split or repetition count.

[ Carlini 2022](https://arxiv.org/html/2112.03570) recommends TPR at low FPR, e.g. **≤0.1%**, because AUC can conceal confidently exposed individuals. With 160 holdout patients, empirical FPR resolution is **1/160=0.625%**: 0.1% cannot be resolved. Report counts, ROC/AUC, uncertainty and supportable low-FPR operating points—not interpolated certainty.

## Attribute disclosure: design details that matter

Exclude the secret from matching features: demographics→COPD/death, then demographics plus known schedule/lab summaries→secret. These are proposed adaptations, not paper-standard feature sets.

**CHANGE** raw accuracy comparison to Anonymeter’s normalized excess risk, retaining raw training/control success and population-majority baselines. Report COPD/death separately, including positive-class precision/recall; majority accuracy can conceal minority disclosure. Supplement 1-NN with a synthetic-trained classifier; the [official implementation](https://github.com/statice/anonymeter) supports custom inference models. The **five-percentage-point tolerance has no established convention**.

## Outliers and small groups

Stadler finds sharply worse protection for rare categories and numerical extremes; DOMIAS specifically recommends subgroup excess-risk reporting. **ADOPT** attacks separately on demographic uniques, smallest cells, extreme counts and unusual schedules.

**[INFERENCE]** Ten noisy descendants of one schedule may preserve a distinctive signature despite changed values. Test schedule-only attacks before adding lab values; temporal-signature attacks are motivated by [Zhang](https://pmc.ncbi.nlm.nih.gov/articles/PMC8766950/). A low pooled AUC must not override successful unique-patient attacks.

## Criticism of distance-based privacy checks

[Ganev–De Cristofaro](https://arxiv.org/html/2312.05114v4) constructs releases passing exact-match/DCR/NNDR tests while leaking training outliers: aggregate percentiles dilute individual exposure. Filtering close records can itself reveal “holes.” Their reconstruction attack additionally assumes model/metric-query access—stronger than the project's single-file threat model.

**KEEP** distances as diagnostics, not privacy certification. Their recommendation is end-to-end DP; stronger empirical attacks still provide only lower bounds on leakage.

## Verdicts for our suite

- **Membership—CHANGE:** retain patient-level 80:20 splitting, but exclude holdout patients from **both stages, calibration and donor selection**. Attack the actual release size using distance and reference-calibrated scores; add uncertainty, low-FPR counts and subgroup results. Label 0.60 project policy, not literature safety.
- **Attribute—CHANGE:** retain holdout comparison; add normalized excess risk, majority baseline, separate secret/class results and stronger attacker, following Giomi.
- **Release qualification:** **[INFERENCE]** refitting on all 800 patients removes the genuine holdout; an audit of a 640-patient fit does not directly certify that final file.

Additional tests, ranked:
1. **Targeted in/out schedule MIA:** paired fits differing in one unique patient; report TPR−FPR/privacy gain. **No convention**—Stadler.
2. **Singling out:** univariate/multivariate predicates, control-calibrated risk/CIs. **No convention**—Giomi.
3. **Linkability:** demographics versus schedule/lab feature sets; overlapping k-NN indices, control-calibrated risk. **No convention**—Giomi.
4. **TCAP:** homogeneous-secret keys; report correctness **and matched-target coverage**. **No convention**—Taub.

Health Canada’s [§6.2](https://www.canada.ca/en/health-canada/services/drug-health-product-review-approval/profile-public-release-clinical-information-guidance/document.html) encourages **0.09 re-identification risk**, not MIA AUC or attribute excess.

### Upstream code references

Upstream references only:
- `src/anonymeter/stats/confidence.py` — Risk normalization/CIs.
- `src/anonymeter/evaluators/inference_evaluator.py` — Controlled inference.
- `src/anonymeter/evaluators/singling_out_evaluator.py` — Unique-predicate attacks.

Yale’s Neurocomputing full text was inaccessible; its definitions were checked in the authors’ open companion, but the attributed 0.030 cutoff was not independently verified. Passing attacks cannot certify privacy.

## Part 4: validation-gate research (2026-11-27)

This part condenses the five primary-source reports: MIMIC precedents, de-identification standards, utility standards, gate design and internal bar coupling. It supplements, and where stated corrects, Parts 1-3. [GATE.md](GATE.md) freezes the adopted protocol; the numbered sources below are catalogued with opened URLs in `REFERENCES.md` [45]-[124]. This is research and design evidence, not a verdict on the current files.

**Provenance classes:** VALIDATED = tested within the named study and setting; REGULATORY = legal/regulator/host guidance, with scope stated; HEURISTIC = contextual suggested rule; OBSERVED = reported outcome, not a boundary; NONE = no acceptance threshold. No reviewed source establishes a universal synthetic-health privacy or utility cutoff. Every adopted cutoff without direct literature support remains a **project rule**.

### 4.1 Constructs and threshold provenance

| Construct | Opened evidence | Implication for this pipeline |
|---|---|---|
| Membership and attribute disclosure | Pilgram 2025 [56]; Giomi [13]; Carlini [9]; DOMIAS [27] | Evaluate all patients with true nonmember and guessing baselines. Add targeted attacks; do not replace comprehensive coverage with hand-picked outliers. |
| Singling out, linkability and inference | WP216 [61]; EDPB [62]; Giomi [13] | Distinct disclosure constructs, not new names for distance percentiles. The 2026 EDPB text is a consultation draft, not final binding guidance. |
| Stand-alone similarity | Pilgram recommendation R3; Ganev–De Cristofaro [18]; Yao [68] | Non-copying metrics can pass while outliers leak. Keep them diagnostic, not disclosure certification. |
| Structural and clinical validity | Snoke [3, 46]; Yan [5]; Gonçalves [7] | Impossible records disqualify a release under the adopted rule. Support coverage is distinct from statistical fidelity. |
| Analysis replication | Karr [45]; El Emam 2024 [48]; Reiner Benaim [14]; Azizi [16] | Report estimates, interval overlap/width and decisions together. Pre-specify the intended workload. |
| Predictive utility | Esteban [8]; MIMIC precedents [104]-[118] | TSTR belongs to utility, even when computed in a privacy script. Compare paired performance on the same untouched real patients. |
| General and temporal fidelity | Snoke [46]; Raab [47]; Tucker [26]; Platzer [92]; Perkonoja [99] | Use real-real references and patient-level temporal summaries. A reference design does not validate our chosen quantile. |
| Population inference | Raab [55]; Reiter–Kinney [54]; Decruyenaere [51, 52]; Räisä [53] | Source-sample analysis reproduction is not population coverage. A larger synthetic file does not add independently observed patients. |
| Release terms and threat model | HIPAA [57]; MIMIC [59]; PhysioNet [60]; ICO [80]; ONS [79] | Source-record linkage is not automatically named-person identification. Credentialing changes context, not permission or the need to assess disclosure. |

| Criterion / number | Provenance | What the source actually establishes |
|---|---|---|
| Identity-reidentification risk 0.09 | REGULATORY | EMA [63] / Health Canada [64], in clinical-data identity-risk settings. Not membership AUC or normalized excess risk. Our transfer to attack risk is a project rule. |
| Ontario identity-risk tiers 0.09/0.075/0.05 | REGULATORY | Contextual guidance [65], not our attack estimands. |
| Relative membership F1 <= 0.2 | HEURISTIC | El Emam 2022 [69] transfers a precedent from Mendelevitch/Lesh [70], whose metric is `2*(precision-0.5)` at recall >= 50%, not relative F1. Pilgram [56] reached consensus on uncertainty about the boundary. |
| Low-FPR attack reporting, e.g. <= 0.1% FPR | HEURISTIC reporting example | Carlini [9] recommends low-FPR evaluation, not an acceptable TPR threshold. |
| AUC <= 0.55/0.60; caught share <= 5% at nominal 1% FPR; attribute excess <= 5 points | NONE for literature acceptance | All are project rules. No reviewed source validates them as safe-release limits. |
| Singling-out/linkability excess risk <= 0.09 | NONE for this transfer | Giomi [13] supplies the normalized risk and control/naive comparisons, not a universal cutoff. Our threshold is a project rule by regulatory analogy. |
| CI overlap > 0.5 or > 0.7 | NONE for acceptance | Karr [45] supports the metric, not a cutoff. Azizi and El Kababji [50] report observed overlaps. Project thresholds remain project rules. |
| Decision agreement 80%; estimate agreement 83%; standardized-difference agreement at least 95% | HEURISTIC contextual expectations | El Emam [48]: 80%-power simulated studies, equal-variance assumptions and repeated-study agreement. Not universal heterogeneous-coefficient cutoffs. |
| At least ten same-sized synthetic datasets | VALIDATED within study | El Emam [48], logistic/sequential synthesis setting only. Does not validate our longitudinal combining rule or require ten released files. |
| pMSE ratio below 10, preferably below 3 | HEURISTIC | Raab [47], exemplified on one application. Their standardized pMSE notation denotes the ratio, not our centered standardized score. |
| Centered pMSE < 2; ratio < 1.5; maximum gap < 1.96*sqrt(1.1); too-close share <= 50% | NONE for acceptance | Project rules, not downstream-validated literature limits. Snoke warns centered scores may be oversensitive. |
| Real-real 95th percentile; TSTR AUROC difference <= 0.05; typical-file percentile | NONE for numeric acceptance | Reference and TSTR designs have support; these tolerances are project rules. |
| Health Gym 70% utility rule; EHR-Safe 0.04 AUROC margin | HEURISTIC | Respectively explicitly arbitrary [104] and illustrative [105]. Neither is a transferable clinical standard. |
| Nominal 95% coverage / 5% type-I error | NONE as release tolerance | Inferential targets, not a published accepted departure. Repeated-source sampling and generator refits are needed to study calibration. |
| Zero impossible records; complete category support | HEURISTIC / NONE | Snoke's normative release warning; Gonçalves' ideal support coverage. Both are adopted as project rules here. |

**Small-sample uncertainty.** A nominal low false-alarm operating point is coarse at this cohort size. A 1% rate is one or two held-out patients per fold. Zero observed false alarms does not establish a sufficiently small population rate. NIST [75] supports exact small-count intervals where assumptions hold; overlapping folds and repeated patient scores need dependence-aware uncertainty [74]. Repeating seeds does not create new source patients. Gate v1 intentionally retains point-estimate vetoes, with intervals and raw counts informational; it does not implement the researchers' proposed upper-confidence-bound decision rule.

**Credentialed context.** PhysioNet [60] says credentialed-source derivatives follow the source agreement and recommends residual-risk descriptions; it supplies no numerical validation gate. The DUA prohibits identification attempts and onward access sharing. For recipients who already hold source values, extract membership can still be new information [INFERENCE]. Reference-data and shadow-model attacks may be more plausible in that setting. HIPAA Expert Determination is a documented legal process, not the outcome of our empirical tests. No claim of legal de-identification follows from this gate.

### 4.2 Utility, inference and gate-design rules

| Design rule | Evidence and limit | Adopted interpretation |
|---|---|---|
| Few essential endpoints; report the rest | FDA multiple-endpoints guidance [76] warns about power with more than two co-primary trial efficacy endpoints. This is not a legal limit on privacy safeguards. | Level 1 is a fixed conjunction. Broader utility is Level 2; distinct diagnostics never become an expanding veto list. |
| AND and OR claims differ | EMA [77]: all-primary success does not need ordinary alpha splitting for a valid intersection-union test, but loses power. | Our arbitrary bar rules are not thereby calibrated hypothesis tests. No project-wide false-failure rate can be inferred from the count of bars. |
| Privacy is a hard constraint | ONS [79], NIST [67, 81, 82], Vallevik [85] support context, governance and transparent profiles. | Utility cannot compensate for failed privacy. Pareto rank or a weighted score alone is not qualification. |
| Margins require an intended-use justification | ICH/FDA [78]; Lakens [93] | Overlapping intervals or nonsignificance are not equivalence. No transferable synthetic-health non-inferiority/TOST margin was verified. |
| Real-real noise is a reference, not clinical permission | Tucker [26]; Platzer [92] | Match sampling unit, sample sizes, preprocessing and clustering. Our chosen percentile is a project rule, not proof of clinical equivalence. |
| Separate calibration from validation | Snoke [46]; Raab [47] | Matching fitted coefficients can conceal inadequacy. Historical HELD-OUT does not guarantee untouched or wholly unfitted quantities. |
| Freeze and disclose amendments | Nosek [86]; Dwork [87]; Gelman–Loken [88]; SPIRIT [89] | Preserve old definitions/results; record timing, reason and decision-maker. Outcome-informed changes cannot become retroactive prespecification. |
| Stop over-optimization | El Emam's hinge-loss precedent [91] | Improvements beyond targets need not earn new rewards. The project's two-cycle limit and deadline are project decisions, not literature rules. |
| Keep rankings contextual | SynthEval [83], Synthcity [84], SDNist [82] | Relative benchmark scores and aggregation code do not establish absolute acceptance. |

Illustration only: independently failing bars can make an all-pass target unlikely even for a satisfactory generator. Actual bars here are correlated and do not have demonstrated equal failure probabilities. Do not turn an independence calculation into an estimated project failure rate. Recht [90] attributed benchmark drops mainly to harder data, not demonstrated adaptive overfitting.

Raab's variance formulas [55] depend on the synthesizing-distribution assumption and whether synthesis is plug-in, posterior-predictive, complete or partial [54]. Single-file variance inflation is not a universal correction for arbitrary deep longitudinal generators. Decruyenaere [51] observed severe undercoverage even after a simple correction; estimand-specific debiasing [52] and noise-aware multiple imputation [53] have conditions, not universal guarantees. Fifty syntheses from one source cohort assess conditional generation variability, not repeated-population coverage. ADR UK [95], Census [96], Royal Society [97] and FDA research [98] support task-bound use, not unrestricted confirmatory substitution.

### 4.3 MIMIC precedents and release inventory

The tally is a bounded convenience sample, not a systematic prevalence estimate. Its 11 method papers are Health Gym, medGAN, CorGAN, HALO, EHR-M-GAN, EHR-Safe, TimeDiff, TimEHR, EHRDiff, PromptEHR and original SynEHRgy.

| Construct in that sample | Tally (OBSERVED from opened papers) | Interpretation |
|---|---|---|
| Held-out TSTR or dimension-wise prediction | 10/11 | Methods vary: AUROC, F1, recall, MAE. Health Gym instead compares RL actions. No common cutoff. |
| Marginals | At least 8/11 | Common construct, not a shared acceptance statistic. |
| Pairwise dependence | 6/11 | Includes code bigrams and numeric correlations; these are not one identical metric. |
| Membership attacks | 10/11 | Majority family, not a majority-approved AUC threshold. Health Gym uses other risk checks. |
| Attribute inference | 5/11 | medGAN, HALO, EHR-Safe, EHRDiff, PromptEHR. |
| NNAA | 3/11 | HALO, TimeDiff, TimEHR; no transferable accepted tolerance. |

| Precedent | Relevance / limit | Release evidence |
|---|---|---|
| Health Gym [104] | Cohort-specific numerical time series, but fixed grids; heuristic fallback utility tests, not all-tests-must-pass. | Actual credentialed CSV release. |
| EHR-Safe [105] | Mixed static/time/mask data with patient holdout; illustrative 0.04 margin. | No synthetic deposit verified; do not label as open data or confidently code-only. |
| HALO [106] | Longitudinal visit codes and discretized lab experiments; empirical MIA/attribute tests. | Figshare metadata verifies public synthetic archive and CC BY 4.0. This does not authorize our release. |
| EHR-M-GAN [107] | Hourly aggregation/imputation; cannot model original irregularity. | Public code; synthetic folder inspected was empty except `.gitkeep`. |
| TimeDiff [108] | MIMIC-IV glucose is included, but resampled to a grid; stay split is not verified patient-disjoint. | Generation/evaluation code; no synthetic cohort deposit verified. |
| TimEHR [109] | Time-bin value/mask images; ablation shows mask generation matters for memorization. | Public code; no synthetic deposit verified. |
| EHRDiff [110] | Aggregate MIMIC vectors; separate ECG study is not MIMIC longitudinal-lab evidence. | Code; processed original data are not a verified synthetic release. |
| medGAN / CorGAN [111, 112] | Aggregate codes; no native MIMIC timing. | Code verified; CorGAN implementation partial; no supplied synthetic cohort verified. |
| PromptEHR [113] | Admission-code events, not continuous lab-value streams. | Public synthetic demo and pretrained model verified. |
| Original SynEHRgy [118] | Irregular labs/vitals but quantized values/gaps and much larger cohort. | Later v2 lists MIMIC-IV synthetic datasets; current download terms/content unverified. Do not transfer original-paper results to v2. |
| SynTEG [114]; Yan [5] | Original SynTEG is Vanderbilt; Yan is UW and VUMC, not MIMIC. | Methodological comparators, excluded from MIMIC tally. |
| DPGAN / PATE-GAN [115-117] | DP intent/accounting needs implementation audit; budgets are experimental choices. | No actual MIMIC synthetic-output deposit verified; original PATE-GAN MIMIC evaluation unverified. |
| PhysioNet text derivatives [119-124] | Notes, QA, dialogue and mentions are not independent longitudinal lab cohorts. Some preserve source notes or vitals. | SynNotes, QA, TriageSim and generated summaries credentialed; trial questions restricted registered-user DUA; synthetic mentions historically open. |

No inspected precedent combines this source-cohort scale, native irregular labs, mixed-model analysis replication and the same release route. Health Gym is closest in actual numerical credentialed release; EHR-Safe in mixed time/mask shape; TimEHR in the relevant memorization ablation; SynEHRgy in irregular events. None supplies our mixed-model coefficient band, 80% agreement, six-view schedule tolerances, real-real quantile, worst-table pMSE or typical-file percentile as a validated release standard.

**Four corrections to earlier readings.**

1. Health Gym's cited 5% is El Emam's `L` learning parameter; the overall identity-risk threshold is 0.09. It is not a membership-AUC cutoff.
2. Yan 2022 is UW/VUMC, not MIMIC. Its thirds-of-range classification is heuristic.
3. Relative membership-F1 0.2 was transferred from a different Mendelevitch/Lesh precision-based metric. The number is not independently validated across those estimands.
4. HALO's MIMIC-III-derived synthetic release is genuinely public on Figshare. Historical open examples do not establish permission for this MIMIC-IV derivative; current source/host terms govern.

### 4.4 Internal bar coupling and adopted disposition

The read-only source inspection found 115 printed utility bars but 81 distinct predicates before further exclusions. Twenty-one coefficient labels repeat between CALIBRATED and ORIGINAL. PRIMARY repeats existing predicates. Patient outputs are inherited across stage 1, tf and vae. Nine distinct checks use the first replicate only; their `q95`/`q05` names refer to analytic coefficient-gap bands, not replicate quantiles.

| Coupling / control | Consequence for interpretation |
|---|---|
| Stage 1 directly calibrates eligible lab/slope effects; stage 2 finishes toward stage 1 | Ranks 11-20 are not wholly unfitted; recovery is not independent validation. |
| Death is drawn from a model with the held-death predictors; cross-lab dependence is targeted | Historical HELD-OUT is a broader workload, not seven wholly independent distribution dimensions. |
| Blended panels preserve final patient lab totals and change schedule allocation | Patient scores can be unchanged while trajectory and slope statistics change. |
| Trajectory logistic pMSE uses presence, log counts, level, spread, change and gaps | Standardized/ratio failures are related multivariate evidence, not independent clinical failures. |
| Fisher non-copying controls, analytic/permutation pMSE nulls, real-half shape controls and fixed coefficient bands differ | The section name CALIBRATED does not mean every threshold has the same reference or independent acceptance calibration. |
| Maximum combined source-SE gap takes the worst stable coefficient | It is not a replicate-error quantile. Multiple correlated coefficients and source/scoring preparation differences matter. |

Gate v1 preserves existing report lines and cutoffs. Level 1 is 2 validity + 17 privacy + 10 utility checks. Level 2 is 24 checks: slope and seven historical held families, each with overlap, 95%-inside and decision agreement. The 46 diagnostics deduplicate labels, remove PRIMARY/Level 2 twins and exclude first-replicate-only checks. Additional attack uncertainty, positive controls and outlier evidence remain informational. The gate structure and 95%-inside amendment were chosen after fresh results; new veto cutoffs precede their results. These are disclosed project decisions, not retrospective claims of untouched validation.

### 4.5 UNVERIFIED lists and boundaries

| Report | Not verified / not established |
|---|---|
| MIMIC precedents | Budu 2024 full text/MIMIC experiment; original PATE-GAN full text/MIMIC evaluation; synthcity MIMIC benchmark; current SynEHRgy download access/content; exact HALO MIMIC attack sampling; independently justified NNAA 0.030 threshold; permission bases for historical open releases. |
| De-identification standards | HHS explanatory guidance full text; ISO/IEC 27559 normative text; final post-consultation status of EDPB 02/2026; project final-file qualification. The binding HIPAA regulation and EDPB consultation text were opened. |
| Utility standards | Budu and Lautrup review full texts; original Raghunathan–Reiter–Rubin 2003 and Reiter 2003 PDF extraction. Later primary papers verify the cited combining formulas. No transferable synthetic-health TOST margin found. |
| Gate design | No universal number of bars, pruning correlation, privacy–utility weight, transferable non-inferiority margin or validated joint failure rate. Vallevik publisher-version identity not checked; author manuscript opened. ICH own hostname failed; complete FDA-hosted texts opened. |
| Bar coupling | No patient data, actual failure values, causal attribution, partition-generation scripts or final running implementation checked. Source coupling is evidence of dependence, not measured safety or clinical equivalence. |

Earlier research recommendations are not all implemented by gate v1. Confidence-bound vetoes, broader sensitive-attribute attacks, repeated-population coverage, next-observation forecasting, AUPRC/fairness studies and DP were not silently added. The approved gate deliberately freezes a narrower specified protocol. Passing it supports only its stated task-bound claims and leaves residual disclosure and inferential risk.