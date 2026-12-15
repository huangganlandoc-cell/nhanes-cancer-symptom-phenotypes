# Revision analysis plan, written 12 December 2026 before any of the analyses below were run

Manuscript: *Symptom phenotypes and mortality in US cancer survivors: a cohort study*, submitted to BMC Public
Health (version 2.0); revision requested on 12 December 2026.

This plan is committed to the public repository before the first analysis it describes is run, so that the
commit time records when it was fixed. Deviations will be appended at the end, each with its date and reason;
the body of the plan will not be edited.

**What was known when this plan was written.** All results of the submitted manuscript (version 2.0), and the
reanalyses reported in the reviewers' comments. None of the analyses below has been run by the authors.

Terminology: "symptom class" replaces "phenotype" throughout.

---

## 1. Corrections applied in every analysis

1.1 **Physical activity (2007–2018).** MET-minutes per week = Σ days per week × minutes per day × MET over the
five Global Physical Activity Questionnaire domains: vigorous work (PAQ605, PAQ610, PAD615; MET 8), moderate work
(PAQ620, PAQ625, PAD630; 4), walking or cycling for transport (PAQ635, PAQ640, PAD645; 4), vigorous recreation
(PAQ650, PAQ655, PAD660; 8) and moderate recreation (PAQ665, PAQ670, PAD675; 4). Valid days 1–7; valid minutes
1–1,440; refused or unknown codes are missing. A domain answered "no" contributes 0. If a domain answered "yes"
has missing days or minutes, the total is missing unless the other domains already reach 600, in which case the
participant is active. Active = ≥ 600 MET-minutes per week. The 2005–2006 cycle used a different questionnaire;
it keeps a separate level, "not collected (2005–2006)", and is not imputed.

1.2 **Index cancer.** The index cancer is the reported cancer type with the earliest age at diagnosis (MCQ240x in
2005–2016; MCD240A–C, matched to the order of MCQ230A–C, in 2017–2018); ties and missing ages fall back to the
order of report. Type categories: breast; prostate; colorectal (colon, rectum); melanoma; skin, non-melanoma or
type unknown; gynecologic (cervix, ovary, uterus); hematologic (blood, leukaemia, lymphoma); lung; other named
site; unknown (no interpretable site). Labelled "first-diagnosed cancer type". Years since diagnosis are computed
from the same index cancer.

1.3 **Causes of death.** Heart disease death (leading-cause recode 1) in all cycles replaces "cardiovascular or
cerebrovascular death", because the public-use files give only heart disease and cancer for 2015–2018. Cancer
death (recode 2). All other deaths form a third, residual cause. Sensitivity: heart disease or cerebrovascular
death (recodes 1 or 5), cycles 2005–2014 only.

1.4 **Survivors excluded for incomplete symptom data.** Proxy status is reported as recorded: proxy, not proxy,
not recorded, with the denominator stated.

1.5 **Degrees of freedom.** The pooled design has 214 pseudo-PSUs in 105 pseudo-strata, so the design degrees of
freedom are 109. Intervals and P values for single coefficients use t₁₀₉. Joint Wald tests use the adjusted Wald
F statistic, F = (d − k + 1) W / (d k) on (k, d − k + 1) degrees of freedom with d = 109 (Korn and Graubard).
After multiple imputation, single coefficients are combined by Rubin's rules with the Barnard–Rubin degrees of
freedom (complete-data df 109), and joint tests by the D1 statistic with the degrees of freedom of Reiter (2007),
complete-data df 109 (`mitml::testConstraints`).

1.6 **Age top-coding.** The number and percentage of participants recorded at the top code (85 years in
2005–2006, 80 years from 2007), and their deaths, are reported.

1.7 **Code labels.** The class labels in code and outputs are aligned with the manuscript.

## 2. Measurement model (the exposure)

2.1 **Indicators.** The nine PHQ-9 items, each dichotomised at an item score ≥ 2; sleep duration in three
categories; previously reported sleep trouble (SLQ050). Unchanged from the submitted analysis except 2.2.

2.2 **Harmonised sleep duration.** 2005–2014 (SLD010H, whole hours): short < 6 h, long ≥ 9 h, as before.
2015–2018 (SLD012, half-hours): short < c_s and long ≥ c_l, where c_s ∈ {5.0, 5.5, 6.0, 6.5, 7.0} and
c_l ∈ {8.5, 9.0, 9.5, 10.0, 10.5} are the values whose survey-weighted proportions of short and long sleep in the
2015–2018 members of the cohort of 3,268 are closest to the weighted proportions of < 6 h and ≥ 9 h in the
2005–2014 members. A tie goes to the value closer to 6 h or 9 h. This assumes no secular change in habitual sleep
duration between the two periods; restriction to 2005–2014 is part of the sensitivity grid (section 8).

2.3 **Weighted pseudo-maximum likelihood** (Patterson, Dayton and Graubard 2002). Weights are the examination
weights divided by 7 and normalised to mean 1 in the cohort of 3,268. Fitted by EM in the cohort of 3,268, from
the item-response probabilities of the published unweighted solution and from 50 random starts (seed 20261212);
the solution with the highest pseudo-log-likelihood is kept. Convergence: relative change in the
pseudo-log-likelihood < 1e-10, or 20,000 iterations. **Implementation check**, before anything else is run: with
unit weights and the original sleep coding, the EM must reproduce the published poLCA solution (largest absolute
difference in item-response probabilities < 1e-4).

2.4 **Number of classes.** Four, as in the submitted analysis. Weighted fit statistics for one to five classes
(pseudo-log-likelihood, BIC computed with the normalised weights, relative entropy, smallest class) are reported
descriptively.

2.5 **Class order and labels.** Classes are matched to the published solution by the permutation with the smallest
summed absolute difference in item-response probabilities. The classes with the lowest and highest mean
endorsement are labelled low and high symptom burden. Of the two intermediate classes, the one whose two
highest-probability indicators are both sleep indicators (PHQ-9 sleep item, SLQ050, short sleep, long sleep) is
labelled "sleep-disturbance"; the other "mixed-symptom". If the rule gives the same label to both, the one with
the higher mean probability over three sleep indicators (short sleep, SLQ050 and the PHQ-9 sleep item) is
labelled "sleep-disturbance". The text describes each class by its modelled probabilities, and a new
supplementary table gives all item-response probabilities. (If the profiles resemble the published ones, the
mixed-symptom class corresponds to the former somatic-depressive phenotype.)

2.6 **Assignment and error matrix.** Modal assignment. The classification-error matrix is computed with the
survey weights from the posterior probabilities of all 3,268 participants.

2.7 **Local independence.** Bivariate residuals for all 55 indicator pairs under the new model, as before.

## 3. Missing covariate data

Multiple imputation by chained equations (`mice`), 20 imputations, 20 iterations, seed 20261212, in the cohort of
3,268: predictive mean matching for continuous variables (income-to-poverty ratio, body mass index, years since
diagnosis, and the Model 4 laboratory values, medication count and condition count), logistic regression for
binary variables (hypertension, diabetes, prior cardiovascular disease, physical activity within 2007–2018,
antidepressant use, functional limitation), polytomous regression for education, marital status and smoking.
Predictors: all Model 3 and Model 4 covariates, the modal class, the death indicator, the Nelson–Aalen cumulative
hazard at each participant's follow-up time (White and Royston 2009), survey cycle and the log examination
weight. Not imputed: physical activity in 2005–2006 (section 1.1) and an unknown cancer site (own category).
Convergence is checked on trace plots. The median-and-indicator method of the submitted analysis is retired.

## 4. Primary analysis

- Population: all 3,268 survivors (the full cohort, the population closest to what was planned).
- Outcome: all-cause death through 31 December 2019.
- Model: survey-weighted Cox regression (`svycoxph`, Efron ties) with the Model 3 covariates (age, sex, race and
  ethnicity, education, marital status, income-to-poverty ratio, body mass index, smoking, physical activity,
  hypertension, diabetes, prior cardiovascular disease, years since diagnosis, multiple primary cancers,
  first-diagnosed cancer type), modal class assignment, 20 imputations, t₁₀₉-based intervals.
- Primary family: the three hazard ratios of each class against the low-burden class, with Holm adjustment within
  the family. The hypothesis is unchanged: classes with a higher burden of these symptoms have higher all-cause
  mortality than the low-burden class.
- Secondary: Models 1, 2 and 4 in the same population; the corrected estimates (section 5). Every other analysis
  is exploratory and reported with point estimates and 95% intervals, without P values except the joint and
  interaction tests named below.
- The restriction to survivors with a cancer other than non-melanoma or unspecified skin cancer (2,569), the
  primary cohort of the submitted version, becomes a sensitivity analysis (section 8).

## 5. Corrected estimates (ML three-step)

- Estimator as in the submitted analysis (multinomial membership model, Cox outcome model with a Breslow
  baseline, error matrix fixed), applied in the full cohort with the weighted measurement model, in each of the
  20 imputations, under Model 3 (secondary: Model 4).
- **Simplified membership model**: the covariates of the Cox model, with continuous covariates standardised and
  entered linearly, and categories with fewer than 50 participants merged (cancer type into "other"; other
  variables into the adjacent category). The Cox part keeps the full covariate coding.
- **Ridge penalty** (weight decay 0.01) in every fit, full sample and every replicate.
- EM stopping rules as before (relative change in the pseudo-log-likelihood < 1e-9, or no class log hazard ratio
  changing by more than 1e-6 for 20 iterations, at most 3,000 iterations). An accelerated EM may be used if it
  reaches the same solution as plain EM in the full-sample fit (log hazard ratios within 1e-4).
- **Variance**: JKn jackknife (214 replicates) and Rao–Wu bootstrap (500 replicates, seed 20261213), each
  repeating all three steps: the weighted measurement model refitted with the replicate weights from the
  full-sample solution (classes matched as in 2.5), modal assignment and error matrix recomputed, then step 3.
  Within-imputation variances are combined with the between-imputation variance by Rubin's rules.
- **Reported**: the replicate distributions of the log hazard ratio (figure), t₁₀₉ intervals from both standard
  errors, bootstrap percentile intervals, the number of replicates in which the EM did not converge, and the
  largest membership coefficient.
- **Which interval is primary** is decided by the simulation in section 7, by the rule given there.

## 6. Symptom configuration versus severity

6.1 **Joint tests.** Class together with the PHQ-9 total score, entered linearly per 5 points or as a four-knot
restricted cubic spline, under Models 3 and 4; design-based joint test of the class block (section 1.5). These
analyses use modal assignment and are described as concerning modally assigned groups. The three-step correction
is not applied to them: it assumes that, given the true class, misclassification does not depend on the
covariates, and the PHQ-9 score is computed from nine of the eleven indicators, so the assumption fails by
construction.

6.2 **Discrimination.** Survey-weighted Harrell's C of Model 3 plus the PHQ-9 score (spline) without and with
class; ΔC averaged over the imputations, 95% percentile interval from 500 Rao–Wu bootstrap replicates refitting
both models in every imputation, with class assignment held fixed. For context, ΔC from adding the PHQ-9 score (spline) to Model 3.

6.3 **Wording rules (decided now).**
- Configuration is said to add information beyond severity only if the joint test of class given the score has
  P < 0.05 under both the linear and the spline specification in Model 3. Otherwise the text states that this
  study cannot determine whether symptom configuration adds to severity.
- Discrimination: if the upper 95% limit of ΔC is below 0.010, adding class "did not materially improve
  discrimination"; if the lower limit is above 0 and ΔC ≥ 0.010, it "improved discrimination"; otherwise the
  change is reported as small and uncertain, with its interval.
- A statement on risk stratification is kept only in the form allowed by this rule. The recommendation on
  distress screening is removed.

6.4 **Sample size for a future study** (replaces the calculation from the observed corrected estimate). Deaths
needed to detect a hazard ratio of 1.3, and of 1.5, for the mixed-symptom class against all other survivors at a
fixed PHQ-9 score, with two-sided α = 0.05 and 80% power (Schoenfeld), using the observed weighted prevalence of
the class, multiplied by the design effect of the class coefficient in the primary model and by 1 / (1 − R²),
where R² is from a weighted linear regression of class membership on the PHQ-9 score spline. Reported as deaths
needed and as a multiple of the deaths available.

## 7. Simulation study of the corrected estimator (ADEMP; Morris, White and Crowther 2019)

- **Aims.** (1) Bias of the modal and ML three-step estimators of the class log hazard ratios when the weighted
  measurement model is estimated in each data set; (2) performance of the JKn and bootstrap standard errors that
  repeat all three steps; (3) behaviour of the corrected estimator when a covariate affects two indicators
  directly.
- **Data-generating mechanisms.** The 3,268 participants keep their design variables, weights and Model 3
  covariates (first imputation). True class from the membership model of the primary corrected fit; the eleven
  indicators from the item-response probabilities of the primary measurement model; event times from a Weibull
  proportional-hazards model (shape 1.2) with the covariate effects of the primary corrected fit and a scale chosen
  so that the expected number of deaths equals the observed number; administrative censoring at each
  participant's observed end of follow-up (for decedents, the median end of follow-up of censored participants of
  the same cycle). Scenario S1: true hazard ratios 1.0 (sleep-disturbance), 2.0 (mixed-symptom), 1.6 (high
  burden). S2: all 1.0. S3: as S1, and prior cardiovascular disease or diabetes doubles the odds of endorsing
  fatigue and appetite change within every class, which the analysis model ignores.
- **Estimands.** The three class log hazard ratios against low burden; the mixed-symptom one is the focus.
- **Methods.** In each data set: weighted measurement model refitted (from the true parameters, classes matched as
  in 2.5), modal assignment with `svycoxph` and Taylor standard errors, and the ML three-step estimator as in
  section 5. In the first 200 data sets of S1 and S2, JKn (214 replicates) and Rao–Wu bootstrap (200 replicates)
  standard errors repeating all three steps. No missing data are simulated.
- **Performance.** 500 data sets per scenario (Monte Carlo SE of coverage ≈ 1% at 95%). Bias, empirical SE,
  mean estimated SE, relative error of the estimated SE, coverage of 95% t₁₀₉ intervals and of bootstrap
  percentile intervals, each with its Monte Carlo SE; non-convergence and penalty-related diagnostics.
  Seeds 20261214 (S1), 20261215 (S2), 20261216 (S3).
- **Decision rule.** The interval method (JKn-t, bootstrap-t or bootstrap percentile) whose coverage in S1 and S2
  is closest to 95% is used for the corrected estimates. If JKn-t is within 93%–97% in both scenarios it is used,
  as in the submitted analysis. If no method reaches 90% in either scenario, the corrected intervals are reported
  as not validated and are not used to support any conclusion.
- If the variance evaluation cannot be completed by 21 December 2026, the number of data sets for it is reduced,
  to no fewer than 100, and recorded as a deviation.

## 8. Sensitivity grid (exploratory)

A complete factorial grid of the main analytic choices (Steegen et al. 2016):

| Factor | Levels |
|---|---|
| Cohort | full (3,268); excluding survivors whose only cancer was non-melanoma or unspecified skin cancer; cycles 2005–2014 only |
| Measurement | primary (section 2); unweighted; original sleep cut-points; without sleep duration; without SLQ050; items dichotomised at ≥ 1 |
| Covariates | Model 3; Model 4 |
| Assignment | modal; ML three-step |

72 cells. Measurement variants are fitted in the full cohort (classes are not re-estimated within cohorts, as
before) and matched to the primary classes as in 2.5, comparing the shared indicators; the overlap of modal
assignment with the primary classes is reported. Each cell uses the first 5 imputations; modal cells use
Taylor standard errors; corrected cells use the interval method chosen in section 7 (bootstrap cells with 100
replicates). Presented as a specification-curve figure and a full table in the supplement; the main text reports
the range of estimates and the numbers of cells with a hazard ratio above 1 and with an interval excluding 1. No
inference is drawn across cells.

## 9. Other exploratory analyses (supplement)

- Cause-specific hazards for cancer, heart disease and other deaths under Model 3, modal assignment; Model 4 is not
  fitted for causes of death (fewer than ten events per parameter). Cumulative incidence of each cause by class
  (survey-weighted Aalen–Johansen) with 5- and 10-year values and JKn intervals. Sensitivity: heart disease or
  cerebrovascular death, 2005–2014. The perturbation of the public-use files (synthetic follow-up time or cause of
  death for selected records) is discussed.
- Selection: inverse-probability-of-inclusion weighting (Seaman and White 2013) among the 3,779 eligible
  survivors; inclusion modelled by survey-weighted logistic regression on age, sex, race and ethnicity,
  education, income-to-poverty ratio, body mass index, hypertension, diabetes, prior cardiovascular disease,
  first-diagnosed cancer type, cycle, death and log follow-up time (missing-indicator coding inside this model
  only); Cox Model 3 with examination weight / estimated probability; variance treating the weights as known.
- Age: natural spline (4 df) plus a top-code indicator, Model 3.
- Survey cycle: physical activity coded active versus not (2005–2006 as not active) with cycle indicators,
  Model 3.
- Period: class × period (2005–2014, 2015–2018) interaction, joint test.
- Stepped landmark exclusion at 1, 2, 3 and 5 years, the prespecified subgroups, proportional-hazards checks
  (piecewise at 5 years) and E-values for the primary estimates, as before.
- Comparison with the published cross-classification of this survey (ref. [26]), Model 3, described as concerning
  modally assigned groups.

## 10. Analyses not carried into the revision

Pseudo-class draws (symptom-based and inclusive), the latent class model refitted in all adults, the continuous
dimension scores and factor analysis, Model 4a, the comparison of the two intermediate classes at a fixed PHQ-9
score, the three-class solution, the single-symptom exposures other than the PHQ-9 score, the sleep-duration
splines, and the Benjamini–Hochberg multiplicity framework. They addressed questions now covered by the
designated primary analysis, the corrected estimate with validated inference or the sensitivity grid. Their
results remain in the submitted version and in code release v1.1.0.

## 11. Reporting

- The Abstract and Results report the primary analysis first, then the corrected estimate, the
  configuration-versus-severity results and a one-sentence summary of the grid; the Abstract reports no more than
  four hazard ratios.
- The corrected estimate is described by the rule of section 7 and the wording rules of section 6.3, whichever
  way the results fall.
- Every analysis other than the primary family is labelled exploratory.
- Table 4 of the submitted version is replaced by the grid; Table 2 gives Models 1 to 4 and the corrected
  estimates for the primary analysis.

## 12. Code and archives

- The code that produced the submitted version 2.0 is archived as release v1.1.0; the revised analysis as
  v2.0.0. This plan, the step 2 plan of 18 September 2026 (Chinese original and English translation) and any
  deviations are deposited in `analysis_plans/`.
- The Methods state that the scripts in `code/reconstructed/` of the earlier versions were rebuilt after the fact
  from an interactive session, and that a coding error in years since diagnosis was corrected on
  25 September 2026, before submission.

---

## Deviation log

(Entries are appended here with their date and reason.)

- 12 December 2026. Multiple imputation (section 3). Physical activity was not collected in 2005–2006. In the
  imputation model the activity indicator was set to 0 for that cycle as a placeholder, with survey cycle among the
  predictors, and the three-level variable (active, inactive, not collected) was formed after imputation. Survivors
  of unknown cancer type have no age at diagnosis; their years since diagnosis were imputed, and the unknown-type
  indicator was dropped from that imputation model as collinear.
- 12 December 2026. Measurement model (section 2.3). The check of the plan (EM from the published solution with
  unit weights reproduces the `poLCA` solution within 1e-4) was passed, with a largest difference of 1.5e-7. The
  best of 50 random starts with unit weights differed from the published solution by up to 1.6e-4 at the stopping
  rule of 1e-10 and by 7e-7 when iterated further (code/revision/rev_01_measurement.R reports both).
- 12 December 2026. Discrimination (section 6.2). The four knots of the PHQ-9 spline were placed at the 5th, 35th,
  65th and 95th percentiles (0, 1, 3 and 14 points). The bootstrap used seed 20261217, which the plan did not state.
  Participants with a replicate weight of zero were left out of the fit in that replicate.
- 12 December 2026. Corrected estimates (section 5). Replicate fits that stopped at the limit of 3,000 iterations
  were kept in the replicate variances; a fit that failed would have been dropped, and none did. The bootstrap
  percentile intervals are the 2.5th and 97.5th percentiles of the replicate estimates pooled over the 20
  imputations; the plan did not say how percentile intervals combine across imputations.
- 12 December 2026. Simulation (section 7). The bootstrap replicates used seed 20261218, which the plan did not
  state. "If no method reaches 90% in either scenario" was implemented as: no method has a coverage of at least 90%
  in both S1 and S2.
- 12 December 2026. Sensitivity grid (section 8). The bootstrap replicates of the corrected cells used seed 20261219,
  which the plan did not state.
- 12 December 2026. Exploratory analyses (section 9). Within subgroups and periods, factor levels with no members
  were dropped, and where the reference level was empty the most common level became the reference. The
  proportional-hazards check used an indicator of each non-reference class in the later period. The subgroups are
  those specified originally, with sex omitted from Model 2 in subgroups defined by sex or by a sex-specific cancer.
- 12 December 2026. Not in the plan: a decomposition of the change from the estimate of the submitted version to the
  primary estimate, for the response to reviewers (code/revision/rev_13_decomposition.R), and the comparison of
  excluded with included survivors rerun with the proxy status counted over all 511 (code/revision/rev_12_excluded.R);
  and, in the note to Table S7, the bootstrap standard error of the Model 3 high-burden log hazard ratio without the
  one replicate in which that log hazard ratio was below -17, to explain the width of its interval.
- 12 December 2026. Figures 3 and S4 are drawn to 12 years after examination; beyond that, fewer than 25 survivors
  remain at risk in some classes.
- 14 December 2026. Simulation (section 7). Coverage closest to 95% was judged for the mixed-symptom class, the
  focus estimand, as the sum of the absolute differences from 95% in S1 and S2, as implemented in
  code/revision/rev_06_simulation.R before the simulation was run; over all three classes, bootstrap percentile
  intervals were also the closest.
- 14 December 2026. Sensitivity grid (section 8). As for the corrected estimates, replicate fits that stopped at the
  iteration limit were kept (934 of the 18,000 bootstrap fits), and percentile intervals pooled the replicate
  estimates over the five imputations.
- 14 December 2026. Code labels (section 1.7). The scripts of this revision label the classes as the manuscript does.
  The scripts of the submitted version keep the labels they were run with, so that they still reproduce that version;
  code/README.md gives the correspondence.
