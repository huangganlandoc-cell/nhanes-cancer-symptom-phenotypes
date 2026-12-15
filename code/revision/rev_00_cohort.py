"""Build the 70,190-row survey design frame of the revision (December 2026).

Pools NHANES 2005-2018 (7 cycles), flags self-reported cancer survivors (MCQ220), links the NCHS public-use
mortality file, derives the PHQ-9 items, sleep indicators, covariates, first-diagnosed cancer type and years since
diagnosis, and marks the analytic cohort (inAnalysis) and the survivors whose only cancer was non-melanoma or
unspecified skin cancer (only_nms, left out in a sensitivity analysis). Prints the participant flow of Additional
file 1: Fig. S1.

Inputs : data/raw_nhanes/{DEMO,MCQ,DPQ,SLQ,BMX,SMQ,BPQ,DIQ,PAQ}_{D..J}_{cycle}.csv.gz
         data/mortality/nchs_linked_mortality_2019.csv.gz
Outputs: <OUT>/nhanes_cancer_design_frame.csv.gz, <OUT>/eligible_survivors.csv.gz   (OUT defaults to data/derived_v2)
Run from the project root:  python3 code/revision/rev_00_cohort.py [OUT]

It follows code/build_cohort.py, which built the frame of the submitted version and is kept as it was run, with the
corrections of analysis_plans/revision_plan_2026-12-12.md, section 1:
  - physical activity: MET-minutes per week now multiply minutes per day by days per week (PAQ610, PAQ625,
    PAQ640, PAQ655, PAQ670), which the earlier build omitted;
  - index cancer: the reported type with the earliest age at diagnosis (ties and missing ages: order of report);
    the earlier build took the first listed named type. Years since diagnosis refer to the same index cancer.
    Melanoma (25) and non-melanoma or unknown-type skin cancer (32, 33) are separate categories;
  - causes of death: heart disease (recode 1), cancer (2) and all other deaths; the public-use files give no
    other cause for 2015-2018, so "cardiovascular or cerebrovascular" (1 or 5) is kept only for 2005-2014;
  - sleep duration: harmonised categories for 2015-2018 (SLD012) with cut-points matching the weighted
    proportions of short and long sleep in 2005-2014 (SLD010H), alongside the original categories;
  - PHQ-9 items also dichotomised at >= 1, and an indicator of age at the top code.

Notes
* The raw files are read with exact (round-trip) float parsing, so values equal those of the original XPORT files.
  The frame is then written, re-read with pandas' default parser and written again with the skin-cancer flags, as
  in the earlier build; this fixes the last digit of some WTMEC2YR, wt and time cells in the saved file.
* The age at diagnosis for 2005-2016 is read from the MCQ240 column of each reported cancer type; codes 37-39
  (thyroid, uterus, other) are MCQ240BB/CC/DD.
"""
import io
import os
import sys

import numpy as np
import pandas as pd

RAWDIR, MORT = "data/raw_nhanes", "data/mortality/nchs_linked_mortality_2019.csv.gz"
OUT = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("OUT", "data/derived_v2")
if not os.path.isdir(RAWDIR):
    sys.exit("run from the project root")
os.makedirs(OUT, exist_ok=True)

CY = [(2005, "_D"), (2007, "_E"), (2009, "_F"), (2011, "_G"), (2013, "_H"), (2015, "_I"), (2017, "_J")]
MODULES = ["DEMO", "MCQ", "DPQ", "SLQ", "BMX", "SMQ", "BPQ", "DIQ", "PAQ"]
RAW = {(y, s): {f: pd.read_csv(f"{RAWDIR}/{f}{s}_{y}-{y + 1}.csv.gz", float_precision="round_trip")
              for f in MODULES} for y, s in CY}
mo2 = pd.read_csv(MORT)
for c in ["ELIGSTAT", "MORTSTAT", "UCOD_LEADING", "PERMTH_INT", "PERMTH_EXM"]:
    mo2[c] = pd.to_numeric(mo2[c], errors="coerce")

DPQ9 = [f"DPQ0{i}0" for i in range(1, 10)]
TYPE = {14: "Breast", 30: "Prostate", 16: "Colorectal", 31: "Colorectal", 25: "Melanoma",
        32: "Skin, non-melanoma or unknown type", 33: "Skin, non-melanoma or unknown type",
        15: "Gynecologic", 28: "Gynecologic", 38: "Gynecologic",
        11: "Hematologic", 21: "Hematologic", 24: "Hematologic", 23: "Lung"}   # any other code 10-39: "Other"
LETTERS = {10: "A", 11: "B", 12: "C", 13: "D", 14: "E", 15: "F", 16: "G", 17: "H", 18: "I", 19: "J",
           20: "K", 21: "L", 22: "M", 23: "N", 24: "O", 25: "P", 26: "Q", 27: "R", 28: "S", 29: "T",
           30: "U", 31: "V", 32: "W", 33: "X", 34: "Y", 35: "Z", 36: "AA", 37: "BB", 38: "CC", 39: "DD"}


def build2(y, s, d):
    dem = d["DEMO"]; mcq = d["MCQ"]
    base = dem[["SEQN", "RIAGENDR", "RIDAGEYR", "RIDRETH1", "DMDEDUC2", "DMDMARTL", "INDFMPIR",
                "SDMVPSU", "SDMVSTRA", "WTMEC2YR"]].copy()
    acols = [c for c in ["MCQ230A", "MCQ230B", "MCQ230C", "MCQ230D"] if c in mcq.columns]
    m = mcq[["SEQN", "MCQ220"] + acols].copy()
    m["surv"] = m.MCQ220 == 1
    m["n_ca"] = m[acols].apply(lambda r: r.between(10, 39).sum(), axis=1)

    # age at diagnosis of every reported cancer: type-specific MCQ240x up to 2015-2016, and MCD240A-C (first,
    # second, third reported cancer) in 2017-2018
    if "MCQ240E" in mcq.columns:
        def ages(i):
            out = []
            for a in acols:
                c = mcq.at[i, a]
                if pd.notna(c) and 10 <= c <= 39:
                    col = f"MCQ240{LETTERS[int(c)]}"
                    v = mcq.at[i, col] if col in mcq.columns else np.nan
                    out.append((int(c), v if pd.notna(v) and v < 777 else np.nan))
            return out
    else:
        def ages(i):
            out = []
            for a in acols:
                c = mcq.at[i, a]; dc = a.replace("MCQ230", "MCD240")
                if pd.notna(c) and 10 <= c <= 39:
                    v = mcq.at[i, dc] if dc in mcq.columns else np.nan
                    out.append((int(c), v if pd.notna(v) and v < 777 else np.nan))
            return out

    def index_cancer(i):
        """(code, age) of the cancer diagnosed first; ties and missing ages fall back to the order of report"""
        v = ages(i)
        if not v:
            return np.nan, np.nan
        dated = [(age, k, c) for k, (c, age) in enumerate(v) if pd.notna(age)]
        if dated:
            age, _, c = min(dated)
            return c, age
        return v[0][0], np.nan
    idx = [index_cancer(i) for i in mcq.index]
    m["index_code"] = [c for c, _ in idx]
    m["age_dx"] = [a for _, a in idx]
    m["ca_type"] = [np.nan if pd.isna(c) else TYPE.get(int(c), "Other") for c in m.index_code]
    m.loc[m.age_dx >= 777, "age_dx"] = np.nan
    cc = [c for c in ["MCQ160B", "MCQ160C", "MCQ160E", "MCQ160F"] if c in mcq.columns]
    m["cvd"] = mcq[cc].eq(1).any(axis=1).astype(float).values
    X = base.merge(m[["SEQN", "surv", "n_ca", "ca_type", "index_code", "age_dx", "cvd"]], on="SEQN")
    dpq = d["DPQ"][["SEQN"] + DPQ9].copy()
    for c in DPQ9:
        dpq[c] = dpq[c].where(dpq[c] <= 3)
    X = X.merge(dpq, on="SEQN", how="left")
    sl = d["SLQ"].copy(); h = "SLD010H" if "SLD010H" in sl.columns else "SLD012"
    sl["sleep_h"] = sl[h].where(sl[h] <= 24); sl["slq050"] = sl.SLQ050.where(sl.SLQ050.isin([1, 2]))
    X = X.merge(sl[["SEQN", "sleep_h", "slq050"]], on="SEQN", how="left")
    X = X.merge(d["BMX"][["SEQN", "BMXBMI"]], on="SEQN", how="left")
    X = X.merge(d["SMQ"][["SEQN", "SMQ020"] + (["SMQ040"] if "SMQ040" in d["SMQ"].columns else [])], on="SEQN", how="left")
    X = X.merge(d["BPQ"][["SEQN", "BPQ020"]], on="SEQN", how="left")
    X = X.merge(d["DIQ"][["SEQN", "DIQ010"]], on="SEQN", how="left")
    pa = d["PAQ"].copy()
    if "PAQ650" in pa.columns:
        # Global Physical Activity Questionnaire, 2007-2018: MET-minutes per week over five domains
        doms = [("PAQ605", "PAQ610", "PAD615", 8), ("PAQ620", "PAQ625", "PAD630", 4), ("PAQ635", "PAQ640", "PAD645", 4),
                ("PAQ650", "PAQ655", "PAD660", 8), ("PAQ665", "PAQ670", "PAD675", 4)]
        known = np.zeros(len(pa)); unknown = np.zeros(len(pa), dtype=bool)
        for q, dd, mm, met in doms:
            if q not in pa.columns:
                continue
            days = pa[dd].where(pa[dd].between(1, 7)) if dd in pa.columns else pd.Series(np.nan, index=pa.index)
            mins = pa[mm].where(pa[mm].between(1, 1440)) if mm in pa.columns else pd.Series(np.nan, index=pa.index)
            yes = (pa[q] == 1).values
            val = (days * mins * met).values
            ok = yes & ~np.isnan(val)
            known[ok] += val[ok]
            unknown |= yes & np.isnan(val)                  # "yes" but days or minutes missing
            unknown |= ~pa[q].isin([1, 2]).values           # domain question itself refused or unknown
        pa["met_wk"] = np.where(unknown & (known < 600), np.nan, known)
        X = X.merge(pa[["SEQN", "met_wk"]], on="SEQN", how="left")
    else:
        X["met_wk"] = np.nan                                  # 2005-2006: different questionnaire, not collected
    sl_src = "SLD010H" if "SLD010H" in d["SLQ"].columns else "SLD012"
    X["sleep_src"] = sl_src
    X["cycle"] = f"{y}-{y + 1}"
    return X


FULL = pd.concat([RAW[(y, s)]["DEMO"][["SEQN", "SDMVPSU", "SDMVSTRA", "WTMEC2YR", "RIDAGEYR", "RIAGENDR"]]
                  .assign(cycle=f"{y}-{y + 1}") for y, s in CY], ignore_index=True)
D2 = pd.concat([build2(y, s, RAW[(y, s)]) for y, s in CY], ignore_index=True)
S = D2[D2.surv].copy()

acols_all = ["MCQ230A", "MCQ230B", "MCQ230C", "MCQ230D"]
codes = {"Breast": [14], "Prostate": [30], "Colorectal": [16, 31], "Melanoma": [25], "Skin_other": [32, 33],
         "Gynecologic": [15, 28, 38], "Hematologic": [11, 21, 24], "Lung": [23]}
MC = pd.concat([RAW[(y, s)]["MCQ"][["SEQN"] + [c for c in acols_all if c in RAW[(y, s)]["MCQ"].columns]]
                for y, s in CY], ignore_index=True)
for k, v in codes.items():
    S = S.merge(MC.assign(**{f"has_{k}": MC[[c for c in acols_all if c in MC.columns]].isin(v).any(axis=1)})
                [["SEQN", f"has_{k}"]], on="SEQN", how="left")

E2 = S.merge(mo2[["SEQN", "ELIGSTAT", "MORTSTAT", "UCOD_LEADING", "PERMTH_EXM", "PERMTH_INT"]], on="SEQN", how="left")
E2 = E2[E2.ELIGSTAT == 1]
E2["time"] = E2.PERMTH_EXM.fillna(E2.PERMTH_INT) / 12
E2 = E2[(E2.time > 0) & E2.time.notna() & (E2.WTMEC2YR > 0)]
B = E2.dropna(subset=DPQ9 + ["sleep_h", "slq050"]).copy()
B["wt"] = B.WTMEC2YR / 7
B["event"] = (B.MORTSTAT == 1).astype(int)
B["ev_ca"] = ((B.MORTSTAT == 1) & (B.UCOD_LEADING == 2)).astype(int)
B["ev_heart"] = ((B.MORTSTAT == 1) & (B.UCOD_LEADING == 1)).astype(int)
B["ev_other"] = ((B.MORTSTAT == 1) & ~B.UCOD_LEADING.isin([1, 2])).astype(int)
early = B.cycle.isin(["2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014"])
B["ev_hcv0514"] = np.where(early, ((B.MORTSTAT == 1) & B.UCOD_LEADING.isin([1, 5])).astype(float), np.nan)
B["phq9_score"] = B[DPQ9].sum(axis=1)
for i, c in enumerate(DPQ9, 1):
    B[f"phqi{i}"] = (B[c] >= 2).astype(int) + 1
    B[f"phqlo{i}"] = (B[c] >= 1).astype(int) + 1
B["sleepcat"] = np.select([B.sleep_h < 6, B.sleep_h >= 9], [1, 3], default=2)
# harmonised sleep categories (plan 2.2): 2015-2018 cut-points whose weighted proportions of short and long
# sleep match those of < 6 h and >= 9 h in 2005-2014, among the survivors of the cohort
late = B.sleep_src == "SLD012"
w0, w1 = B.WTMEC2YR[~late], B.WTMEC2YR[late]
p_short0 = np.average(B.sleep_h[~late] < 6, weights=w0); p_long0 = np.average(B.sleep_h[~late] >= 9, weights=w0)
def pick(cands, target, side, ref):
    best = None
    for c in cands:
        p = np.average(B.sleep_h[late] < c, weights=w1) if side == "short" else np.average(B.sleep_h[late] >= c, weights=w1)
        key = (round(abs(p - target), 12), abs(c - ref))
        if best is None or key < best[0]:
            best = (key, c, p)
    return best[1], best[2]
CS, p_short1 = pick([5.0, 5.5, 6.0, 6.5, 7.0], p_short0, "short", 6.0)
CL, p_long1 = pick([8.5, 9.0, 9.5, 10.0, 10.5], p_long0, "long", 9.0)
B["sleepcat_h"] = np.where(late, np.select([B.sleep_h < CS, B.sleep_h >= CL], [1, 3], default=2), B.sleepcat)
SLEEP_NOTE = (f"sleep harmonisation: 2005-2014 short {p_short0:.4f}, long {p_long0:.4f}; "
              f"2015-2018 cut-points {CS} and {CL} h give short {p_short1:.4f}, long {p_long1:.4f} (the cut-points of "
              f"2005-2014 would give short {np.average(B.sleep_h[late] < 6, weights=w1):.4f}, "
              f"long {np.average(B.sleep_h[late] >= 9, weights=w1):.4f})")
B["slq050b"] = np.where(B.slq050 == 1, 1, 2)
B["dep_cat"] = pd.cut(B.phq9_score, [-1, 4, 9, 27], labels=["None/minimal (0-4)", "Mild (5-9)", "Moderate+ (>=10)"])
B["race"] = B.RIDRETH1.map({1: "Mexican American", 2: "Other Hispanic", 3: "NH White", 4: "NH Black", 5: "Other/Multi"})
B["educ"] = pd.cut(B.DMDEDUC2.where(B.DMDEDUC2 <= 5), [0, 2, 3, 5], labels=["<High school", "High school", ">High school"])
B["married"] = np.select([B.DMDMARTL.isin([1, 6]), B.DMDMARTL.isin([2, 3, 4, 5])], ["Married/partnered", "Not partnered"], default=None)
B["smoke"] = np.select([B.SMQ020 == 2, B.SMQ040.isin([1, 2]), (B.SMQ020 == 1) & (B.SMQ040 == 3)], ["Never", "Current", "Former"], default=None)
B["htn"] = np.where(B.BPQ020 == 1, 1, np.where(B.BPQ020 == 2, 0, np.nan))
B["dm"] = np.where(B.DIQ010 == 1, 1, np.where(B.DIQ010.isin([2, 3]), 0, np.nan))
B["pa_active"] = np.where(B.met_wk.isna(), np.nan, (B.met_wk >= 600).astype(float))
B["pa_collected"] = (B.cycle != "2005-2006").astype(int)
B["age_top"] = (((B.cycle == "2005-2006") & (B.RIDAGEYR >= 85)) | ((B.cycle != "2005-2006") & (B.RIDAGEYR >= 80))).astype(int)
B["yrs_dx"] = (B.RIDAGEYR - B.age_dx).clip(lower=0)
B["female"] = (B.RIAGENDR == 2).astype(int)
B["multi_primary"] = (B.n_ca > 1).astype(int)

keep2 = (["SEQN", "time", "event", "ev_ca", "ev_heart", "ev_other", "ev_hcv0514", "phq9_score", "dep_cat",
          "sleep_h", "sleep_src", "sleepcat", "sleepcat_h", "slq050b",
          "race", "educ", "married", "smoke", "htn", "dm", "cvd", "pa_active", "pa_collected", "yrs_dx",
          "multi_primary", "female", "ca_type", "index_code", "INDFMPIR", "BMXBMI", "met_wk", "RIDAGEYR", "age_top"]
         + [f"phqi{i}" for i in range(1, 10)] + [f"phqlo{i}" for i in range(1, 10)] + [f"has_{k}" for k in codes])
G = FULL[["SEQN", "SDMVPSU", "SDMVSTRA", "WTMEC2YR", "cycle"]].copy(); G["wt"] = G.WTMEC2YR / 7
G = G.merge(B[keep2].rename(columns={"RIDAGEYR": "age"}), on="SEQN", how="left")
G["inAnalysis"] = G.SEQN.isin(B.SEQN).astype(int)
assert G.inAnalysis.sum() == len(B)

cols = [c for c in acols_all if c in MC.columns]
mel = MC[cols].eq(25).any(axis=1)
nms = MC[cols].isin([32, 33]).any(axis=1)
other = MC[cols].apply(lambda r: any(pd.notna(x) and 10 <= x <= 39 and x not in (25, 32, 33) for x in r), axis=1)
flag = MC[["SEQN"]].assign(only_nms=(nms & ~mel & ~other).values, any_mel=mel.values)
buf = io.StringIO(); G.to_csv(buf, index=False); buf.seek(0)
gd = pd.read_csv(buf).merge(flag, on="SEQN", how="left")
out = os.path.join(OUT, "nhanes_cancer_design_frame.csv.gz")
gd.to_csv(out, index=False, compression={"method": "gzip", "mtime": 0})

sub = gd[gd.inAnalysis == 1]
skin = sub.only_nms.astype(bool)
c32 = sub.SEQN.isin(MC.SEQN[MC[cols].eq(32).any(axis=1)])
c33 = sub.SEQN.isin(MC.SEQN[MC[cols].eq(33).any(axis=1)])
print("Participant flow (Additional file 1: Fig. S1)")
print(f"  NHANES 2005-2018 participants, pooled             {len(FULL):6,d}")
print(f"  self-reported cancer (MCQ220 = 1)                 {len(S):6,d}")
print(f"  linkage-eligible, follow-up > 0, MEC weight > 0   {len(E2):6,d}")
print(f"  complete PHQ-9 items, sleep duration and SLQ050   {len(B):6,d}   (inAnalysis = 1)")
print(f"  of these, only non-melanoma or unspecified skin cancer {int(skin.sum()):,d}")
print(f"      non-melanoma skin cancer only (code 32)       {int((skin & c32 & ~c33).sum()):6,d}")
print(f"      skin cancer of unknown type only (code 33)    {int((skin & c33 & ~c32).sum()):6,d}")
print(f"      both codes 32 and 33                          {int((skin & c32 & c33).sum()):6,d}")
print(f"  without them (sensitivity analysis)               {int((~skin).sum()):6,d}")
print("  participants (deaths) by cycle: " + "; ".join(f"{c} {len(g):,d} ({int(g.event.sum())})" for c, g in sub.groupby("cycle")))
print(SLEEP_NOTE)
print(f"wrote {out}  {gd.shape}")

# Survivors eligible before the symptom-completeness requirement (3,779), with their missingness and a few
# baseline variables, for the comparison of included and excluded survivors
# (code/revision/rev_12_excluded.R) and the inverse probability of inclusion weights (rev_08_exploratory.R).
# The design frame above does not depend on this block.
import glob
prox = pd.concat([pd.read_csv(f, usecols=["SEQN", "MIAPROXY"]) for f in sorted(glob.glob(os.path.join(RAWDIR, "DEMO_*.csv.gz")))])
X = E2.merge(prox, on="SEQN", how="left")
X["included"] = X.SEQN.isin(B.SEQN).astype(int)
X["n_phq_missing"] = X[DPQ9].isna().sum(axis=1)
X["sleep_missing"] = (X.sleep_h.isna() | X.slq050.isna()).astype(int)
X["event"] = (X.MORTSTAT == 1).astype(int)
X["wt"] = X.WTMEC2YR / 7
X = X.merge(flag, on="SEQN", how="left")
keep3 = ["SEQN", "SDMVPSU", "SDMVSTRA", "wt", "cycle", "time", "event", "included", "n_phq_missing",
         "sleep_missing", "MIAPROXY", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "DMDEDUC2", "INDFMPIR", "BMXBMI",
         "BPQ020", "DIQ010", "cvd", "age_dx", "ca_type", "only_nms"]
out2 = os.path.join(OUT, "eligible_survivors.csv.gz")
X[keep3].to_csv(out2, index=False, compression={"method": "gzip", "mtime": 0})
print(f"wrote {out2}  {X[keep3].shape}; excluded {int((X.included == 0).sum())}")
