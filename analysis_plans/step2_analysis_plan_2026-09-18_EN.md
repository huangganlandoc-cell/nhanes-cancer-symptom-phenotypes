# Step 2 analysis plan (written before any new result was seen) — English translation

*Translation of `step2_analysis_plan_2026-09-18_original_zh.md`, made on 12 December 2026 for deposit with the
code. The Chinese file is the original and is deposited unchanged. Its file-system dates are: created
2026-09-18 20:12:44 and last modified 2026-09-19 00:20:00 (US Pacific time). Sections 1 to 5 were written on
2026-09-18 before the analyses they describe were run; the deviation log at the end was appended while the
plan was carried out, each entry dated. The file was kept in the authors' working folder and was not under
version control before 12 December 2026, so the file-system dates are the only record of when it was written.
Code references such as `data/derived/lca_fits_cancer.rds` are paths in that working folder.*

Written: 2026-09-18, after round 12 and before any new analysis was run. This file is only appended to, never
revised; deviations during execution are recorded in the "Deviation log" at the end.

## 1. Correction for misclassification

### 1.1 Primary correction: ML three-step (Vermunt 2010; Bakk, Tekle and Vermunt 2013), with a Cox model at step 3

- **Step 1**: keep the existing measurement model (poLCA, 4 classes, 3,268 survivors, unweighted; object 4 of
  `data/derived/lca_fits_cancer.rds`). The phenotypes are defined by the symptoms only; the outcome does not
  enter the classification.
- **Step 2**: modal assignment W; classification-error matrix D[t, s] = P(W = s | X = t) = Σᵢ pᵢₜ·1(Wᵢ = s) / Σᵢ pᵢₜ,
  computed unweighted from the posterior probabilities of the members of the primary cohort (2,569).
  Sensitivity: D computed in the full cohort of 3,268.
- **Step 3**: joint pseudo-likelihood of (W, T, δ) over the latent class X ∈ {1..4}:
  - class-membership model P(X = t | Z): multinomial logistic, with the same covariates Z as the Cox model;
  - outcome model h(t | X, Z) = h₀(t)·exp(β_X + γ′Z), Breslow/Efron baseline hazard, ties handled as in the
    main analysis;
  - P(W | X) fixed at D;
  - estimated by EM; survey weights normalised to mean 1 within the primary cohort and used as case weights
    (pseudo-likelihood);
  - if the multinomial logistic part shows separation (any coefficient with absolute value > 15) or fails to
    converge, refit with a small L2 penalty (nnet `decay = 0.01`) and report it.
- **Covariate sets**: Model 3 (specified in advance) and Model 4 (post hoc). The reference is low symptom
  burden; the direct contrast of the somatic-depressive versus the sleep-fatigue phenotype is taken from the
  same fit.
- **Variance**: JKn jackknife replicate weights generated from the design of all 70,190 participants (masked
  pseudo-strata and pseudo-PSUs), restricted to the primary-cohort domain; the whole EM is refitted for each
  set of replicate weights.
- **Implementation checks (must pass before any result is reported)**:
  1. with D replaced by the identity matrix, the modal-assignment Cox point estimate must be reproduced (Model 3,
     somatic-depressive, 1.80);
  2. the JKn standard errors of the modal-assignment model must be close to the Taylor-linearisation standard
     errors;
  3. simulation check: generate data with known hazard ratios from the actual covariates, the fitted class
     distribution and D (≥ 50 replicates); the ML three-step estimator should be approximately unbiased and modal
     assignment should be attenuated towards 1.
- Convergence: relative change in the pseudo-log-likelihood < 1e-9 or 1,000 iterations; in addition, start from
  5 sets of perturbed starting values to check for local maxima.

### 1.2 Auxiliary correction: inclusive pseudo-class draws done properly (Bray, Lanza and Tan 2015)

- The class-membership part of the LCA includes: the death indicator, the Nelson–Aalen cumulative hazard at each
  person's follow-up time (White and Royston 2009, replacing the log T used so far), and all covariates of the
  analysis model (fitted once for Model 3 and once for Model 4). Continuous covariates standardised. Fitting
  sample the same as for the measurement model (3,268).
- Classes matched to the main solution by their item-response probabilities; the differences in item
  probabilities from the main solution are reported.
- 100 draws, weighted Cox, combined by Rubin's rules.
- If the membership model with all covariates does not converge, enter instead the linear predictor of a Cox
  model without phenotype (a prognostic score), and report this change.

### 1.3 Withdrawn and retained

- **Withdraw** the "outcome-conditioned" specification of the current manuscript (membership model with only
  event + log T and no covariates), replaced by 1.1 and 1.2. Reason: it does not match the cited method (no
  covariates; a known log T biases the association towards the null).
- **Retain** the draws based on the symptom posteriors only, as a reference known to be attenuated towards the
  null (Bray 2015), no longer presented alongside the corrections.
- **Retain** modal assignment as the uncorrected estimate.

### 1.4 Reporting rules (whatever the direction of the results)

- The sentence in the current Abstract on "re-drawn assignment 1.25 / 1.71" is replaced by the ML three-step
  estimates (Model 3 and Model 4), whatever their size and whether or not the intervals include 1.
- If the ML three-step interval under Model 4 includes 1, the Abstract and Conclusions state that the association
  was not established once both comorbidity and classification error were taken into account.
- The sample size required for a confirmatory study is recalculated from the ML three-step Model 4 estimate and
  its standard error (same formula as before).
- Table 4, the right panel of Figure 3, the first limitation in the Discussion and the corresponding paragraphs
  of the Methods and Results are rewritten according to these results.

## 2. Local independence

- For all 55 pairs of the 11 indicators, compute the bivariate residuals (BVR) under the 4-class model: the
  Pearson χ² comparing the observed and model-implied two-way tables, divided by its degrees of freedom; computed
  in the 3,268 participants of the fitting sample.
- Pairs with BVR > 3.84 are listed in a new supplementary table. **The main model is not changed because of the
  BVRs** (a sensitivity analysis removing the PHQ-9 sleep item already exists).

## 3. A single model for the sleep estimates

- The sleep-category estimates in the Results use the model of Table 3 (Model 3, entered alone, without
  phenotype).
- The sleep spline is re-estimated under the model of Figure S3 (Model 3, without phenotype) for the P value for
  non-linearity and the nadir.

## 4. Figure 3

- Redrawn by script (`code/make_figure3.py`) from the saved outputs; the panel titles describe the content
  only, without conclusions; the right panel includes the estimates of 1.1 and 1.2.

## 5. Completing the code

- The code recovered from the Claude Science session is organised into stand-alone scripts in `code/`, rerun
  with R 4.6.1, and compared item by item with the outputs saved in `supporting/`.
- Deriving the Model 4 covariates needs raw NHANES modules not saved in the project; rebuilding them from the raw
  data requires the authors' agreement before downloading.

## Deviation log

(Any deviation during execution is appended here: date, deviation, reason.)

1. 2026-09-18 | The analysis sample at step 3 is 2,564 participants (675 deaths), not 2,569. Reason: 5 members
   of the primary cohort have missing hypertension or diabetes status, and the Cox models of the original
   manuscript (svycoxph, na.omit) already excluded them; the three-step analysis uses the same sample so that it
   can be compared directly with the modal-assignment estimates. The error matrix D is still computed from the
   2,569 as planned. Found in passing: the Methods statement that "missing categorical covariates were imputed
   with the mode" does not match what was done; to be corrected in the revision.
2. 2026-09-18 | The LCA for the inclusive draws is fitted in the 3,261 participants with complete covariates
   (7 of the 3,268 in the full cohort lack hypertension/diabetes status), not in 3,268.
3. 2026-09-18 | How check 2 was implemented: `svycoxph` on a replicate-weight design failed with a formula
   assembled in code, so a weighted `coxph` was refitted for every set of JKn replicate weights and the variance
   combined with `svrVar`. This is the same procedure as used for the three-step variance, so the object of the
   check is unchanged.
4. 2026-09-18 | The EM under replicate weights uses a relative change < 1e-8 and at most 2,000 iterations (the
   full-sample fit still uses 1e-9); the number of replicates that do not meet the criterion is reported in the
   output. Also: refitting the full sample with 1e-11 and 3,000 iterations gave hazard ratios identical to the
   1e-9 results to three decimal places.
5. 2026-09-18 | The number of JKn replicates is 214 (the number of pseudo-PSUs after pooling the 7 cycles); the
   plan did not give a number.
6. 2026-09-18 | During the first full run of `rep` the script was modified while it was running, and a
   read-misalignment error appeared at the end; the results table had been written completely before the error.
   So that the final numbers come from the final script, the analysis was rerun with the final version (the
   results of the first run were kept in a temporary session folder for comparison only).
7. 2026-09-18 | Ties in the Cox part of step 3 are handled by Breslow, not "as in the main analysis" as section
   1.1 says (the main analysis uses Efron). Reason: the EM expands each person into 4 rows, one per latent class,
   and the Efron correction would treat these rows of one person as simultaneous deaths of different people, which
   does not apply. Effect: under modal assignment the Breslow and Efron hazard ratios for the somatic-depressive
   phenotype are 1.798 and 1.801 (Model 3) and 1.473 and 1.475 (Model 4).
8. 2026-09-18 | The inclusive LCA was fitted once from the item-response probabilities of the main solution
   (poLCA `nrep = 1`), without several random starts. Reason: with a membership model of more than 30
   covariates, a single start ran for more than 15 minutes without finishing; the purpose of this model is to
   re-estimate the posterior probabilities near the main solution, for which the main solution is a suitable start.
   The plan did not specify the number of starts; recorded here for transparency.
9. 2026-09-18 | **Deviation 8 is withdrawn**, and the fallback written in advance in section 1.2 is used. The
   inclusive LCA with all covariates could not in practice be completed: a single background fit ran for more than
   45 minutes without finishing, 2 random starts did not finish within 4 minutes in a timed test, and the variance
   matrix contained NaN. The "single start" adopted in deviation 8 converges to a degenerate solution (one class
   with zero members, log-likelihood −11,372, whereas the proper solution that beats it has −11,258), so that
   change was wrong. Following the fallback: the covariates enter the membership model as a standardised
   prognostic score (the linear predictor of a Cox model without phenotype), together with the death indicator
   and the Nelson–Aalen cumulative hazard; the 10 random starts of the original analysis are restored; classes are
   matched to the main solution by item probabilities and the largest difference from it is reported.
10. 2026-09-19 | **Standard errors now repeat all three steps in every replicate** (round 14). Previously only
    step 3 was resampled, with the error matrix D and the modal assignment W held fixed, which ignores the
    uncertainty of the classification itself (Bakk, Oberski and Vermunt 2014). Now, in every JKn replicate: refit
    the LCA (started from the main solution), recompute the posterior probabilities, W and D, then run step 3.
    Because the LCA is unweighted, the JKn replicate factors are applied in the replicates as frequency weights:
    0 for the deleted PSU, n_h/(n_h−1) for the other PSUs of the same stratum, 1 otherwise. poLCA does not accept
    weights, so in practice each row is repeated round(2 × factor) times; doubling every row does not change the
    estimates, which was checked (log-likelihood/2 and posterior probabilities agree with the main solution). D is
    weighted with the same factors. Two problems were found and fixed during execution: (a) the first complete run
    only deleted the PSU without doubling the other PSUs of the stratum, so the replicate estimates did not match
    the definition of JKn; that run was discarded and its results stored in
    `review/archive_round14/jackknife_droponly/`; (b) for people with a replicate weight of 0 whose death time
    does not occur in the rest of the sample, the pseudo-log-likelihood was computed as NA, which disabled the
    log-likelihood stopping rule. The sum is now taken only over people with a weight above 0. The EM stopping rule
    in the replicates is the same as for the full-sample fit (relative change < 1e-9, at most 3,000 iterations).
    Checked in 4 replicates: compared with the results after 300 iterations, the log hazard ratios differ by no
    more than 5e-4, about 1–2% of the replicate deviation.
11. 2026-09-19 | **A Rao–Wu bootstrap (500 replicates, survey package `subbootstrap`, seed 20260919) is added as
    a check of the variance**, written down before its results were seen. Reason: modal assignment changes in
    steps as the data change, so it is a non-smooth estimator; for such estimators the jackknife variance is not
    guaranteed to be consistent, whereas the bootstrap is. The procedure is exactly as in deviation 10, with the
    replicate weights replaced by bootstrap weights. Reporting rule: the main text reports the JKn interval, and
    both standard errors are given side by side in Supplementary Table S11. If, for either of the two
    somatic-depressive estimates (versus low burden, versus sleep-fatigue) under Model 3 or Model 4, the two
    standard errors differ by more than 20%, the main text reports both intervals and states the direction of the
    difference.
12. 2026-09-19 | Results and execution of deviations 10 and 11. JKn (all three steps repeated, 214 replicates):
    all converged by the log-likelihood rule, median 21 iterations; the largest difference in LCA item
    probabilities from the main solution was 0.037. Bootstrap (500 replicates, 1,967 seconds): all converged under
    Model 3; under Model 4, 14 reached the limit of 3,000 iterations without converging and were included as they
    were. In some replicates the membership model showed separation, with coefficients above 20,000. Each stratum
    samples only 1 PSU, equivalent to a half-sample, so the LCA varies more: the largest difference in item
    probabilities from the main solution was 0.42, and the median number of participants whose assignment changed
    was 46. Removing these replicates changes the standard errors little; Model 3: 0.447 without the replicates
    with membership coefficients > 50, 0.494 without the replicates with an LCA difference > 0.15, 0.466 with all
    replicates. The bootstrap standard errors are 12%–34% smaller than JKn (somatic-depressive versus low burden:
    20% smaller under Model 3, 34% under Model 4), more than the 20% set in deviation 11. By that rule, the
    Results report both intervals and state that the bootstrap ones are smaller. Under both methods all four
    corrected somatic-depressive intervals include 1, so the qualitative conclusion does not depend on the variance
    method.
