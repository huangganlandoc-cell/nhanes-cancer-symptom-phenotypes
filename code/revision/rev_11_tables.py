"""Tables of the revision, formatted from revision/output/.

Main:   tables/Table1_characteristics.csv, Table2_hazard_ratios.csv, Table3_configuration_severity.csv
Supplementary (Additional file 1): supplementary/TableS1 ... TableS13.
A table whose inputs do not exist yet is skipped with a message.
Run from the project root:  python3 code/revision/rev_11_tables.py
"""
import os

import numpy as np
import pandas as pd

R = "revision/output/"
os.makedirs("tables", exist_ok=True); os.makedirs("supplementary", exist_ok=True)
LAB = {"Low": "Low symptom burden", "SleepDisturbance": "Sleep-disturbance", "MixedSymptom": "Mixed-symptom",
       "High": "High symptom burden"}
K3 = ["SleepDisturbance", "MixedSymptom", "High"]
ITEM = {"phq1": "Anhedonia", "phq2": "Depressed mood", "phq3": "Sleep disturbance (PHQ-9)", "phq4": "Fatigue",
        "phq5": "Appetite change", "phq6": "Worthlessness", "phq7": "Concentration", "phq8": "Psychomotor change",
        "phq9": "Thoughts of death or self-harm", "sleep": "Sleep duration", "slq050": "Previously reported sleep trouble"}


def have(*f):
    miss = [x for x in f if not os.path.exists(R + x)]
    if miss:
        print("  skipped (missing " + ", ".join(miss) + ")")
    return not miss


def lim(x):
    """An interval limit: three decimals where two would print 1.00, so that its side of 1 can be read."""
    return f"{x:.3f}" if f"{x:.2f}" == "1.00" else f"{x:.2f}"


def hr(h, lo, hi):
    return "" if pd.isna(h) else (f"{h:.2f}" if pd.isna(lo) else f"{h:.2f} ({lim(lo)}–{lim(hi)})")


def pv(p):
    if pd.isna(p):
        return ""
    return "<0.001" if p < 0.001 else (f"{p:.3f}" if p < 0.1 else f"{p:.2f}")


def save(df, path):
    df.to_csv(path, index=False, encoding="utf-8"); print("  wrote", path)


# ---------------------------------------------------------------- Table 1
print("Table 1")
if have("rev09_table1.csv"):
    t = pd.read_csv(R + "rev09_table1.csv").fillna("")
    save(t, "tables/Table1_characteristics.csv")

# ---------------------------------------------------------------- Table 2
print("Table 2")
if have("rev03_models.csv", "rev03_primary_family.csv", "rev03_joint_class.csv"):
    m = pd.read_csv(R + "rev03_models.csv"); pf = pd.read_csv(R + "rev03_primary_family.csv").set_index("term")
    jt = pd.read_csv(R + "rev03_joint_class.csv").set_index("model")["p"]
    rows = []
    names = {"Model 1": "Model 1: unadjusted", "Model 2": "Model 2: demographic", "Model 3": "Model 3: primary analysis",
             "Model 4": "Model 4: Model 3 + comorbidity, frailty and medications"}
    for mod in ["Model 1", "Model 2", "Model 3", "Model 4"]:
        d = m[m.model == mod].set_index("term")
        rows.append([names[mod] + ", modal assignment"] + [hr(*d.loc[k, ["HR", "lo", "hi"]]) for k in K3] +
                    [pv(jt.get(mod, np.nan))])
        if mod == "Model 3":
            rows.append(["    P value (Holm-adjusted)"] + [f"{pv(pf.loc[k, 'p'])} ({pv(pf.loc[k, 'p_holm'])})" for k in K3] + [""])
    if os.path.exists(R + "rev05_corrected.csv") and os.path.exists(R + "rev06_choice.txt"):
        c = pd.read_csv(R + "rev05_corrected.csv"); ch = open(R + "rev06_choice.txt").read().split("\n")[0]
        for mod, lbl in [("M3", "Model 3"), ("M4", "Model 4")]:
            vv = "jk" if "JKn" in ch else "boot"; d = c[(c.variance == vv) & (c.model == mod)].set_index("term")
            if "percentile" in ch:
                cells = [hr(d.loc[k, "HR"], d.loc[k, "lo_pct"], d.loc[k, "hi_pct"]) for k in K3]
            else:
                cells = [hr(*d.loc[k, ["HR", "lo_t", "hi_t"]]) for k in K3]
            rows.append([f"{lbl}, corrected for misclassification ({ch.replace('corrected, ', '')})"] + cells + [""])
    else:
        print("  corrected rows pending")
    save(pd.DataFrame(rows, columns=["Model and class assignment", "Sleep-disturbance, HR (95% CI)",
                                     "Mixed-symptom, HR (95% CI)", "High symptom burden, HR (95% CI)", "P, joint test of the classes"]),
         "tables/Table2_hazard_ratios.csv")

# ---------------------------------------------------------------- Table 3
print("Table 3")
if have("rev04_joint_tests.csv", "rev04_with_score.csv", "rev04_score_alone.csv", "rev04_discrimination.csv",
        "rev04_sample_size.csv"):
    j = pd.read_csv(R + "rev04_joint_tests.csv"); w = pd.read_csv(R + "rev04_with_score.csv")
    a = pd.read_csv(R + "rev04_score_alone.csv"); dc = pd.read_csv(R + "rev04_discrimination.csv"); ss = pd.read_csv(R + "rev04_sample_size.csv")
    jp = lambda mod, sev: pv(j[(j.model == mod) & (j.severity == sev)].p.iloc[0])
    wh = lambda mod, term: hr(*w[(w.model == mod) & (w.term == term)][["HR", "lo", "hi"]].iloc[0])
    r = [["Joint test of the three classes with the PHQ-9 score in the model, P", "", ""],
         ["    Score entered linearly", jp("Model 3", "linear"), jp("Model 4", "linear")],
         ["    Score entered as a natural spline", jp("Model 3", "spline"), jp("Model 4", "spline")],
         ["Hazard ratio (95% CI) with the score entered linearly", "", ""]]
    for k in K3:
        r.append(["    " + LAB[k] + " vs low symptom burden", wh("Model 3", "cls" + k), wh("Model 4", "cls" + k)])
    r.append(["    PHQ-9 score, per 5 points", wh("Model 3", "I(phq9_score/5)"), wh("Model 4", "I(phq9_score/5)")])
    r.append(["PHQ-9 score per 5 points without the classes, HR (95% CI)", hr(*a[["HR", "lo", "hi"]].iloc[0]), ""])
    d0 = dc[dc.quantity.str.startswith("Adding the PHQ-9")].iloc[0]; d1 = dc[dc.quantity.str.startswith("Adding class")].iloc[0]
    r += [["Harrell's C index (change, 95% CI)", "", ""],
          ["    Model 3", f"{d0.C_without:.3f}", ""],
          ["    Model 3 + PHQ-9 score (spline)", f"{d0.C_with:.3f} ({d0.dC:+.4f}, {d0.lo:.4f} to {d0.hi:.4f})", ""],
          ["    Model 3 + PHQ-9 score (spline) + classes", f"{d1.C_with:.3f} ({d1.dC:+.4f}, {d1.lo:.4f} to {d1.hi:.4f})", ""],
          ["Deaths needed to detect a mixed-symptom hazard ratio at a fixed PHQ-9 score (80% power, two-sided α = 0.05)", "", ""]]
    for _, s in ss.iterrows():
        r.append([f"    Hazard ratio {s.HR:.1f}", f"{int(s.deaths_needed):,} ({s.multiple:.1f} times the {int(s.deaths_available)} observed)", ""])
    T = pd.DataFrame(r, columns=["", "Model 3", "Model 4"]); T = T.replace({"−": "−"}, regex=False)
    T["Model 3"] = T["Model 3"].str.replace("-0.", "−0.", regex=False).str.replace("+0.", "+0.", regex=False)
    save(T, "tables/Table3_configuration_severity.csv")

# ---------------------------------------------------------------- Supplementary
print("Table S1")
if have("rev12_excluded_vs_included.csv"):
    save(pd.read_csv(R + "rev12_excluded_vs_included.csv").fillna(""), "supplementary/TableS1_excluded_vs_included.csv")

print("Table S2")
if have("rev01_fit_1to5.csv"):
    f = pd.read_csv(R + "rev01_fit_1to5.csv")
    save(pd.DataFrame({"Classes": f.classes, "Pseudo-log-likelihood": f.pseudo_loglik.round(1), "Parameters": f.parameters,
                       "BIC": f.BIC.round(1), "Relative entropy": f.relative_entropy.round(3).fillna("–"),
                       "Smallest class, weighted %": (100 * f.smallest_class).round(1)}),
         "supplementary/TableS2_class_fit.csv")

print("Table S3")
if have("rev02_missingness.csv", "rev02_observed_vs_imputed.csv"):
    ms = pd.read_csv(R + "rev02_missingness.csv"); oi = pd.read_csv(R + "rev02_observed_vs_imputed.csv")
    V = {"educ": "Education", "married": "Marital status", "smoke": "Smoking status", "pir": "Income-to-poverty ratio",
         "bmi": "Body mass index", "ydx": "Years since first cancer diagnosis", "htn": "Hypertension", "dm": "Diabetes",
         "pa_active": "Physical activity (2007–2018)", "hgb": "Haemoglobin", "alb": "Serum albumin",
         "egfr": "Estimated glomerular filtration rate", "n_rx": "Number of prescription medications"}
    out = ms.merge(oi[["variable", "observed_mean", "imputed_mean"]], on="variable", how="left")
    out = pd.DataFrame({"Covariate": out.variable.map(V).fillna(out.variable), "Missing, n": out.missing,
                        "Missing, %": out.pct, "Mean of observed values": out.observed_mean.round(2).fillna(""),
                        "Mean of imputed values (20 imputations)": out.imputed_mean.round(2).fillna("")})
    save(out, "supplementary/TableS3_missing_data.csv")

print("Table S4")
S4 = [["Aims", "Bias of the modal and maximum-likelihood three-step estimators of the class log hazard ratios when the "
       "weighted measurement model is re-estimated in every data set; performance of jackknife and bootstrap standard errors "
       "that repeat all three steps; behaviour of the corrected estimator when a covariate affects two indicators directly"],
      ["Data-generating mechanisms", "The 3,268 participants keep their design variables, weights and Model 3 covariates "
       "(first imputation). True class drawn from the membership model of the primary corrected fit; eleven indicators from "
       "the item-response probabilities of the primary measurement model; event times from a Weibull proportional hazards "
       "model (shape 1.2) with the covariate effects of the primary corrected fit and a scale giving the observed number of "
       "deaths; censoring at each participant's observed end of follow-up (for decedents, the median end of follow-up of "
       "censored participants of the same cycle)"],
      ["Scenario S1", "True hazard ratios 1.0 (sleep-disturbance), 2.0 (mixed-symptom) and 1.6 (high symptom burden)"],
      ["Scenario S2", "All true hazard ratios 1.0"],
      ["Scenario S3", "As S1, with prior cardiovascular disease or diabetes doubling the odds of endorsing fatigue and appetite "
       "change within every class; the analysis model ignores this"],
      ["Estimands", "The three class log hazard ratios against low symptom burden; the mixed-symptom one is the focus"],
      ["Methods", "In every data set: weighted measurement model refitted, modal assignment with design-based (Taylor) "
       "standard errors, and the maximum-likelihood three-step estimator as in the main analysis. In the first 200 data "
       "sets of S1 and S2: jackknife (214 replicates) and Rao-Wu bootstrap (200 replicates) standard errors repeating all "
       "three steps, and bootstrap percentile intervals"],
      ["Performance measures", "Bias, empirical standard error, root mean estimated standard error and its relative error, "
       "coverage of 95% intervals (t with 109 degrees of freedom, or bootstrap percentile), each with its Monte Carlo "
       "standard error; non-convergence and the largest membership coefficient"],
      ["Number of data sets and seeds", "500 per scenario; seeds 20261214 (S1), 20261215 (S2) and 20261216 (S3)"],
      ["Decision rule (fixed in advance)", "The interval method whose coverage in S1 and S2 is closest to 95% is used for the "
       "corrected estimates; the jackknife-t interval is kept if its coverage is within 93% to 97% in both scenarios; if no "
       "method reaches 90%, the corrected intervals are reported as not validated"]]
save(pd.DataFrame(S4, columns=["Element", "Specification"]), "supplementary/TableS4_simulation_design.csv")

print("Table S5")
if have("rev01_item_response_probabilities.csv"):
    ip = pd.read_csv(R + "rev01_item_response_probabilities.csv").rename(columns=LAB)
    ip = ip.rename(columns={"indicator": "Indicator (probability of endorsement, %)"})
    save(ip, "supplementary/TableS5_item_response_probabilities.csv")

print("Table S6")
if have("rev01_error_matrix.csv", "rev01_bvr.csv"):
    D = pd.read_csv(R + "rev01_error_matrix.csv"); B = pd.read_csv(R + "rev01_bvr.csv")
    rows = []
    for _, d in D.iterrows():
        rows.append([LAB[d.true_class]] + [f"{d[k]:.3f}" for k in ["Low", "SleepDisturbance", "MixedSymptom", "High"]])
    rows.append(["B. Bivariate residuals for the 55 pairs of indicators, largest first", "", "", "", ""])
    rows.append(["Indicator", "Indicator", "Bivariate residual", "", ""])
    for _, b in B.sort_values("BVR", ascending=False).iterrows():
        rows.append([ITEM[b.item1], ITEM[b.item2], f"{b.BVR:.2f}", "", ""])
    save(pd.DataFrame(rows, columns=["A. True class (rows), assigned class (columns)"] + [LAB[k] for k in ["Low", "SleepDisturbance", "MixedSymptom", "High"]]),
         "supplementary/TableS6_error_matrix_bvr.csv")

print("Table S7")
if have("rev05_corrected.csv"):
    c = pd.read_csv(R + "rev05_corrected.csv")
    out = []
    for _, d in c.iterrows():
        out.append({"Model": {"M3": "Model 3", "M4": "Model 4"}[d.model], "Variance": {"jk": "Jackknife (214)", "boot": "Bootstrap (500)"}[d.variance],
                    "Class": LAB[d.term], "HR": f"{d.HR:.2f}", "t interval": f"{d.lo_t:.2f}–{d.hi_t:.2f}",
                    "Percentile interval": f"{d.lo_pct:.2f}–{d.hi_pct:.2f}" if "lo_pct" in d and not pd.isna(d.lo_pct) else "",
                    "SE of log HR": f"{d.se:.3f}", "Within-imputation SE": f"{d.within_se:.3f}", "Between-imputation SD": f"{d.between_sd:.3f}",
                    "Fits not converged / failed": f"{int(d.not_converged)} / {int(d.failed)} of {int(d.replicates) * 20:,}",
                    "Largest membership coefficient": f"{d.max_membership_coef:.1f}"})
    save(pd.DataFrame(out), "supplementary/TableS7_corrected_estimates.csv")

print("Table S8")
if have("rev06_performance.csv"):
    P = pd.read_csv(R + "rev06_performance.csv")
    out = pd.DataFrame({"Scenario": P.s, "Class": P.term.map(LAB), "Method": P.method, "Data sets": P.n,
                        "Bias (MCSE)": [f"{b:.3f} ({m:.3f})" for b, m in zip(P.bias, P.bias_mcse)],
                        "Empirical SE (MCSE)": [f"{b:.3f} ({m:.3f})" for b, m in zip(P.empSE, P.empSE_mcse)],
                        "Mean estimated SE": [("" if pd.isna(x) else f"{x:.3f}") for x in P.modSE],
                        "Relative error of SE, %": [("" if pd.isna(x) else f"{x:.1f}") for x in P.relerr_pct],
                        "Coverage, % (MCSE)": [("" if pd.isna(x) else f"{100 * x:.1f} ({100 * m:.1f})") for x, m in zip(P.coverage, P.coverage_mcse)]})
    save(out, "supplementary/TableS8_simulation_results.csv")

print("Table S9")
if have("rev07_grid.csv"):
    g = pd.read_csv(R + "rev07_grid.csv")
    COH = {"full": "All survivors", "restricted": "Excluding skin cancer only (non-melanoma or unspecified)",
           "cycles_2005_2014": "Cycles 2005–2014"}
    MEAS = {"primary": "Primary", "unweighted": "Unweighted", "original_sleep": "Original sleep cut-points",
            "no_sleep_duration": "Without sleep duration", "no_slq050": "Without previously reported sleep trouble",
            "threshold_1": 'Items dichotomised at "several days"'}
    rows, last = [], (None, None)
    for c in COH:
        for k in MEAS:
            for cv, cvl in [("M3", "Model 3"), ("M4", "Model 4")]:
                for a, al in [("modal", "Modal"), ("ML three-step", "Corrected")]:
                    d = g[(g.cohort == c) & (g.meas == k) & (g["cov"] == cv) & (g.assignment == a)].set_index("term")
                    first = (c, k) != last; last = (c, k)          # cohort and measurement model shown once per block
                    rows.append([COH[c] if first and k == "primary" else "", MEAS[k] if first else "",
                                 f"{100 * d.agreement.iloc[0]:.1f}" if first else "", cvl, al] +
                                [hr(*d.loc[t, ["HR", "lo", "hi"]]) for t in K3])
    assert len(rows) == 72
    save(pd.DataFrame(rows, columns=["Cohort", "Measurement model", "Agreement with primary classes, %", "Covariates",
                                     "Class assignment", "Sleep-disturbance, HR (95% CI)", "Mixed-symptom, HR (95% CI)",
                                     "High symptom burden, HR (95% CI)"]), "supplementary/TableS9_sensitivity_grid.csv")

print("Table S10")
if have("rev08_cause_specific.csv", "rev08_cause_events_by_class.csv", "rev08_cumulative_incidence.csv"):
    cs = pd.read_csv(R + "rev08_cause_specific.csv"); ev = pd.read_csv(R + "rev08_cause_events_by_class.csv").set_index("Unnamed: 0")
    ci = pd.read_csv(R + "rev08_cumulative_incidence.csv")
    evc = {"Cancer": "ev_ca", "Heart disease": "ev_heart", "All other causes": "ev_other"}
    rows = []
    for _, d in cs.iterrows():
        rows.append([d.outcome, LAB[d.term], str(int(ev.loc[d.term, evc[d.outcome]])) if d.outcome in evc else "", hr(d.HR, d.lo, d.hi), ""])
    rows += [["B. Cumulative incidence, % (95% CI): years after examination", "Class", "Cancer death", "Heart disease death", "Other causes"]]
    for _, d in ci.iterrows():
        rows.append([str(int(d.years)), LAB[d["class"]]] +
                    [f"{100 * d[v]:.1f} ({100 * d[v + '_lo']:.1f}–{100 * d[v + '_hi']:.1f})" for v in ["cancer", "heart", "other"]])
    save(pd.DataFrame(rows, columns=["A. Cause of death (Model 3)", "Class", "Deaths in class", "HR (95% CI)", ""]),
         "supplementary/TableS10_cause_specific.csv")

print("Table S11")
if have("rev03_restricted.csv", "rev08_sensitivity.csv", "rev08_period_test.csv", "rev08_ph_test.csv", "rev08_ph_coefficients.csv",
        "rev08_evalues.csv", "rev08_cycle_coefficients.csv"):
    rs = pd.read_csv(R + "rev03_restricted.csv"); se = pd.read_csv(R + "rev08_sensitivity.csv")
    rows = []
    for mod in ["Model 3", "Model 4"]:
        d = rs[rs.model == mod].set_index("term")
        rows.append([f"Excluding survivors whose only cancer was non-melanoma or unspecified skin cancer (2,569; 676 deaths), {mod}"] +
                    [hr(*d.loc[k, ["HR", "lo", "hi"]]) for k in K3])
    AL = {"Inverse probability of inclusion weighting": "Weighted by the inverse probability of inclusion",
          "Age as natural spline with top-code indicator": "Age as a natural spline (4 df) with an indicator of top-coding",
          "Cycle indicators, physical activity active vs not": "Survey cycle indicators; physical activity active or not",
          "Cycles 2005-2014 only": "Cycles 2005–2014 only", "Cycles 2015-2018 only": "Cycles 2015–2018 only"}
    for L in (1, 2, 3, 5):
        AL[f"Landmark: follow-up > {L} years"] = f"Landmark: more than {L} year{'s' if L > 1 else ''} of follow-up"
    for a in dict.fromkeys(se.analysis):
        d = se[se.analysis == a].set_index("term"); rows.append([AL.get(a, a)] + [hr(*d.loc[k, ["HR", "lo", "hi"]]) for k in K3])
    ph = pd.read_csv(R + "rev08_ph_coefficients.csv").set_index("term")
    rows.append(["Proportional hazards: hazard ratio in the first five years of follow-up"] + [hr(*ph.loc["cls" + k, ["HR", "lo", "hi"]]) for k in K3])
    rows.append(["Proportional hazards: ratio of the hazard ratio after five years to that before"] + [hr(*ph.loc["late_" + k, ["HR", "lo", "hi"]]) for k in K3])
    ev = pd.read_csv(R + "rev08_evalues.csv").set_index("term")
    rows.append(["E-value for the primary point estimate (for the confidence limit closer to 1)"] +
                [f"{ev.loc[k, 'E_point']:.2f} ({ev.loc[k, 'E_ci']:.2f})" for k in K3])
    pt = pd.read_csv(R + "rev08_period_test.csv"); pht = pd.read_csv(R + "rev08_ph_test.csv")
    rows.append([f"Joint tests: class by period (2005–2014 vs 2015–2018) P = {pv(pt.p.iloc[0])}; class by follow-up period (before and after five years) P = {pv(pht.p.iloc[0])}", "", "", ""])
    cy = pd.read_csv(R + "rev08_cycle_coefficients.csv")
    rows.append(["Survey cycle hazard ratios against 2005–2006 (model with cycle indicators): " +
                 "; ".join(f"{t.replace('cyc', '')} {hr(h, l, u)}" for t, h, l, u in zip(cy.term, cy.HR, cy.lo, cy.hi)), "", "", ""])
    save(pd.DataFrame(rows, columns=["Analysis (Model 3 unless stated)", "Sleep-disturbance, HR (95% CI)", "Mixed-symptom, HR (95% CI)",
                                     "High symptom burden, HR (95% CI)"]), "supplementary/TableS11_other_exploratory.csv")

print("Table S12")
if have("rev08_subgroups.csv"):
    sg = pd.read_csv(R + "rev08_subgroups.csv"); rows = []
    for s in dict.fromkeys(sg.subgroup):
        d = sg[sg.subgroup == s].set_index("term")
        rows.append([s.replace(">=", "≥"), f"{int(d.n.iloc[0]):,}", int(d.deaths.iloc[0]), d.covariates.iloc[0]] + [hr(*d.loc[k, ["HR", "lo", "hi"]]) for k in K3])
    save(pd.DataFrame(rows, columns=["Subgroup", "Participants", "Deaths", "Covariates", "Sleep-disturbance, HR (95% CI)",
                                     "Mixed-symptom, HR (95% CI)", "High symptom burden, HR (95% CI)"]), "supplementary/TableS12_subgroups.csv")

print("Table S13")
if have("rev08_vs_ref26.csv", "rev08_ref26_cells.csv"):
    x = pd.read_csv(R + "rev08_vs_ref26.csv"); c = pd.read_csv(R + "rev08_ref26_cells.csv")
    cell = {"0-4": "PHQ-9 0–4", "5-9": "PHQ-9 5–9", "10+": "PHQ-9 ≥10", "none": "no previously reported sleep trouble",
            "trouble": "previously reported sleep trouble"}
    rows = [["A. Cells of the cross-classification against PHQ-9 0–4 without previously reported sleep trouble (Model 3)", ""]]
    for _, d in c.iterrows():
        a, b = d.term.replace("x26", "").split("."); rows.append([f"{cell[a]}, {cell[b]}", hr(d.HR, d.lo, d.hi)])
    rows.append(["B. Joint tests (Model 3)", ""])
    for _, d in x.iterrows():
        rows.append([d.block[0].upper() + d.block[1:], f"P = {pv(d.p)} (F = {d.F:.2f} on {int(d.df1)} and {d.df2:.0f} df)"])
    save(pd.DataFrame(rows, columns=["", "HR (95% CI) or test"]), "supplementary/TableS13_vs_prior_classification.csv")
print("done")
