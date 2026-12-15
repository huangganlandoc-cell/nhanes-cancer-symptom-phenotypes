"""Figures of the revision, drawn from revision/output/.

Figure 1 : analysis flow, from the measurement model to the exploratory analyses.
Figure 2 : item-response probabilities of the four classes (weighted model) and the weighted modal shares.
Figure 3 : survey-weighted Kaplan-Meier curves by modal class, all 3,268 survivors.
Supplementary Figure S1 : participant flow.  S2 : replicate distributions of the corrected log hazard ratios.
S3 : sensitivity grid (specification curve).  S4 : cumulative incidence by cause and class.
S5 : prespecified subgroups.
A figure whose inputs do not exist yet is skipped with a message.
Run from the project root:  python3 code/revision/rev_10_figures.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd

R = "revision/output/"
FIG, SUP = "figures", "supplementary"
os.makedirs(FIG, exist_ok=True); os.makedirs(SUP, exist_ok=True)
plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "figure.dpi": 200, "savefig.dpi": 300,
    "savefig.bbox": "tight", "axes.titlelocation": "left", "lines.linewidth": 1.2, "pdf.fonttype": 42})
GREY = "#888888"
LB = ["Low symptom burden", "Sleep-disturbance", "Mixed-symptom", "High symptom burden"]
KEY = dict(zip(["Low", "SleepDisturbance", "MixedSymptom", "High"], LB))
CL = dict(zip(LB, ["#9aa3ad", "#2c7fb8", "#c0392b", "#e08214"]))


def have(*files):
    miss = [f for f in files if not os.path.exists(R + f)]
    if miss:
        print("  skipped (missing " + ", ".join(miss) + ")")
    return not miss


# ------------------------------------------------------------------ Figure 1: analysis flow
import textwrap


def wbox(ax, x, ytop, w, title, body, fs=7.0, fc="#f4f6f8", ec="#555555", ls="-", center=False):
    """Box with wrapped text, in inch coordinates; returns the bottom y."""
    pad, cw = 0.08, 0.60 * fs / 72                       # padding and average character width (inches)
    n = max(int((w - 2 * pad) / cw), 10)
    tl = textwrap.wrap(title, n) if title else []
    bl = [l for par in body.split("\n") for l in (textwrap.wrap(par, n) or [""])] if body else []
    lh = 1.32 * fs / 72; h = 2 * pad + len(tl) * lh * 1.05 + len(bl) * lh + (0.04 if tl and bl else 0)
    ax.add_patch(FancyBboxPatch((x, ytop - h), w, h, boxstyle="round,pad=0,rounding_size=0.05", fc=fc, ec=ec, lw=0.7, ls=ls))
    xx, ha = (x + w / 2, "center") if center else (x + pad, "left")
    yy = ytop - pad
    for l in tl:
        ax.text(xx, yy, l, ha=ha, va="top", fontsize=fs, fontweight="bold"); yy -= lh * 1.05
    yy -= 0.04 if tl and bl else 0
    for l in bl:
        ax.text(xx, yy, l, ha=ha, va="top", fontsize=fs - 0.3); yy -= lh
    return ytop - h


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#555555", mutation_scale=7))


def canvas(W, H):
    fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    return fig, ax


print("Figure 1")
W, H = 7.0, 6.75; fig, ax = canvas(W, H); gap = 0.22; xm = 1.2; wm = W - 2 * xm
y = wbox(ax, xm, H - 0.05, wm, "Cancer survivors, NHANES 2005 to 2018",
         "3,268 with complete symptom data; 850 deaths in mortality follow-up to 2019")
arrow(ax, W / 2, y, W / 2, y - gap + 0.02); y -= gap
y = wbox(ax, xm, y, wm, "Step 1. Measurement model (symptoms only)",
         "Nine PHQ-9 items, sleep duration harmonised across cycles and previously reported sleep trouble; "
         "survey-weighted four-class latent class model")
arrow(ax, W / 2, y, W / 2, y - gap + 0.02); y -= gap
y = wbox(ax, xm, y, wm, "Step 2. Class assignment",
         "Modal class for each survivor; classification-error matrix from the posterior probabilities")
y2 = y - 0.32; cw3 = (W - 0.1 - 2 * 0.15) / 3; xs = [0.05, 0.05 + cw3 + 0.15, 0.05 + 2 * (cw3 + 0.15)]
for xc in xs:
    arrow(ax, W / 2, y, xc + cw3 / 2, y2 + 0.01)
b1 = wbox(ax, xs[0], y2, cw3, "Primary analysis",
          "Survey-weighted Cox model with modal assignment and 20 imputations\nModel 3: demographic, behavioural and clinical covariates\n"
          "Secondary: Models 1, 2 and 4 (Model 4 adds comorbidity, frailty indicators and medications)", fc="#fbe9e7", ec="#c0392b")
b2 = wbox(ax, xs[1], y2, cw3, "Step 3. Corrected estimates",
          "Maximum-likelihood three-step Cox model, Models 3 and 4\nStandard errors from 214 jackknife and 500 bootstrap replicates "
          "that repeat steps 1 to 3", fc="#e8f1f8", ec="#2c7fb8")
b3 = wbox(ax, xs[2], y2, cw3, "Configuration versus severity",
          "Class added to models that include the PHQ-9 total score\nJoint test of the class terms\nHarrell's C with and without class",
          fc="#fdf2e3", ec="#e08214")
ys = min(b1, b2, b3) - 0.35
bs = wbox(ax, xs[1], ys, cw3, "Simulation study",
          "500 data sets in each of three scenarios generated from the fitted model; bias of the estimators and coverage of the "
          "jackknife and bootstrap intervals", fc="#e8f1f8", ec="#2c7fb8")
arrow(ax, xs[1] + cw3 / 2, ys, xs[1] + cw3 / 2, b2 - 0.01)
ax.text(xs[1] + cw3 / 2 + 0.08, (ys + b2) / 2, "chooses the interval used in step 3", fontsize=6.3, color="#2c7fb8", va="center")
ye = bs - 0.25
wbox(ax, 0.05, ye, W - 0.1, "Exploratory analyses",
     "Sensitivity grid of 72 specifications (cohort, measurement model, covariates, assignment); causes of death and cumulative incidence; "
     "selection weighting; age, survey cycle and period; landmark exclusion; subgroups; proportional hazards; a published classification")
fig.savefig(os.path.join(FIG, "Figure1_analysis_flow.png")); plt.close(fig)

# ------------------------------------------------------------------ Figure 2: class profiles
print("Figure 2")
if have("rev01_item_response_probabilities.csv", "rev09_modal_shares.csv"):
    ip = pd.read_csv(R + "rev01_item_response_probabilities.csv").rename(columns=KEY)
    ip = ip[ip.indicator != "Class share (weighted model), %"].set_index("indicator")
    order = ["Anhedonia", "Depressed mood", "Worthlessness", "Concentration", "Psychomotor change",
             "Thoughts of death or self-harm", "Appetite change", "Fatigue", "Sleep disturbance (PHQ-9)",
             "Short sleep", "Long sleep", "Previously reported sleep trouble"]
    lab = {"Short sleep": "Short sleep", "Long sleep": "Long sleep", "Sleep disturbance (PHQ-9)": "Sleep disturbance (PHQ-9)"}
    sh = pd.read_csv(R + "rev09_modal_shares.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.0), gridspec_kw={"width_ratios": [2.4, 1], "wspace": 0.42})
    ax = axes[0]; y = np.arange(len(order))[::-1]
    for L in LB:
        ax.plot(ip.loc[order, L].values, y, "-o", color=CL[L], ms=3.4, lw=1.3, label=L)
    ax.axhline(y[8] - 0.5, color=GREY, lw=.7, ls=":")
    ax.set_yticks(y); ax.set_yticklabels([lab.get(o, o) for o in order]); ax.set_xlim(-3, 103)
    ax.set_xlabel("Modelled probability of endorsement (%)")
    ax.text(105, y[0], "PHQ-9\nitems", ha="left", va="center", fontsize=6.5, color=GREY, clip_on=False)
    ax.text(105, y[10], "Sleep\nindicators", ha="left", va="center", fontsize=6.5, color=GREY, clip_on=False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handlelength=1.6)
    ax.set_title("a", fontweight="bold", loc="left", x=-0.42)
    ax = axes[1]
    for k, r in sh.iterrows():
        ax.barh(3 - k, r.pct, color=CL[r["class"]], height=0.6)
        ax.errorbar(r.pct, 3 - k, xerr=[[r.pct - r.lo], [r.hi - r.pct]], color="#333333", lw=0.7, capsize=2)
        ax.text(r.hi + 2, 3 - k, f"{r.pct:.1f}% (n = {int(r.n):,})", va="center", fontsize=6.5)
    ax.set_yticks([]); ax.set_xlim(0, 100); ax.set_xlabel("Weighted share assigned (%)")
    ax.spines["left"].set_visible(False); ax.set_title("b", fontweight="bold", loc="left")
    fig.savefig(os.path.join(FIG, "Figure2_symptom_classes.png")); plt.close(fig)

# ------------------------------------------------------------------ Figure 3: survival curves
print("Figure 3")
TMAX = 12                                                      # at least 24 survivors remain at risk in every class
if have("rev09_km_curves.csv", "rev09_table1.csv") and os.path.exists("data/derived_v2/rev_modal_class.csv"):
    km = pd.read_csv(R + "rev09_km_curves.csv"); t1 = pd.read_csv(R + "rev09_table1.csv").set_index("Characteristic")
    G = pd.read_csv("data/derived_v2/nhanes_cancer_design_frame.csv.gz", usecols=["SEQN", "inAnalysis", "time"])
    A = G[G.inAnalysis == 1].merge(pd.read_csv("data/derived_v2/rev_modal_class.csv"), on="SEQN"); A["cls"] = A.cls.map(KEY)
    fig = plt.figure(figsize=(5.8, 4.3)); ax = fig.add_axes([0.32, 0.36, 0.64, 0.60]); at = fig.add_axes([0.32, 0.0, 0.64, 0.22])
    for L in LB:
        d = km[km["class"] == L]; d = d[d.time <= TMAX]
        ax.step(d.time, 100 * d.surv, where="post", color=CL[L], lw=1.3,
                label=f"{L} ({str(t1.loc['Deaths, n', L]).strip()} deaths)")
    ax.set_xlim(0, TMAX); ax.set_ylim(50, 100.5); ax.set_xticks(range(0, TMAX + 1, 2))
    ax.set_xlabel("Years since examination"); ax.set_ylabel("Survival (%), survey-weighted"); ax.legend(loc="lower left", handlelength=1.6)
    at.set_xlim(0, TMAX); at.set_ylim(-0.5, 4.2); at.axis("off")
    at.text(-0.08, 4.0, "Number at risk", fontsize=7, ha="right", va="center", fontweight="bold", transform=at.get_yaxis_transform())
    for r, L in enumerate(LB):
        y = 3 - r; at.text(-0.08, y, L, fontsize=6.5, ha="right", va="center", color=CL[L], transform=at.get_yaxis_transform())
        for tt in range(0, TMAX + 1, 2):
            at.text(tt, y, f"{int((A[A.cls == L].time >= tt).sum()):,}", fontsize=6.5, ha="center", va="center")
    fig.savefig(os.path.join(FIG, "Figure3_survival_curves.png")); plt.close(fig)

# ------------------------------------------------------------------ Figure S1: participant flow
print("Figure S1")
if have("rev09_counts.csv"):
    c = pd.read_csv(R + "rev09_counts.csv").set_index("item")["value"]
    W, H = 6.4, 4.45; fig, ax = canvas(W, H); xm, wm, gap = 0.1, 3.0, 0.42
    steps = [("NHANES 2005 to 2018, seven cycles", "70,190 participants", "66,408 without self-reported cancer"),
             ("Self-reported cancer or malignancy (MCQ220)", "3,782 participants", "3 not eligible for linkage, without follow-up time or without an examination weight"),
             ("Eligible for mortality linkage, with follow-up and an examination weight", "3,779 participants",
              "511 with incomplete symptom data: 460 missing all nine PHQ-9 items, 34 missing one to eight items, 17 missing sleep duration or previously reported sleep trouble"),
             ("Analytic cohort: complete PHQ-9 items, sleep duration and previously reported sleep trouble",
              f"3,268 participants, {int(c['deaths'])} deaths", None)]
    y = H - 0.05
    for k, (ti, bo, ex) in enumerate(steps):
        yb = wbox(ax, xm, y, wm, ti, bo, center=True)
        if ex:
            arrow(ax, xm + wm / 2, yb, xm + wm / 2, yb - gap + 0.02)
            ym = yb - gap / 2; ax.plot([xm + wm / 2, xm + wm + 0.25], [ym, ym], color="#555555", lw=0.7)
            wbox(ax, xm + wm + 0.25, ym + 0.17, W - (xm + wm + 0.25) - 0.05, None, "Excluded: " + ex, fs=6.6, fc="white", ec="#999999")
        y = yb - gap
    ax.plot([xm + wm / 2, xm + wm / 2, xm + wm + 0.25], [yb, yb - 0.3, yb - 0.3], color="#999999", lw=0.7, ls="--")
    wbox(ax, xm + wm + 0.25, yb - 0.1, W - (xm + wm + 0.25) - 0.05, "Sensitivity analysis",
         f"Excluding the 699 whose only cancer was non-melanoma or unspecified skin cancer: {int(c['restricted_n']):,} participants, "
         f"{int(c['restricted_deaths'])} deaths", fs=6.6, fc="white", ec="#999999", ls="--")
    fig.savefig(os.path.join(SUP, "FigureS1_participant_flow.png")); plt.close(fig)

# ------------------------------------------------------------------ Figure S3: sensitivity grid
print("Figure S3")
if have("rev07_grid.csv"):
    g = pd.read_csv(R + "rev07_grid.csv"); g["term"] = g.term.map(KEY)
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 7.4), sharex=False)
    from matplotlib.lines import Line2D
    LO, HI = 0.25, 16                                  # intervals beyond these limits end in an arrow
    for ax, L in zip(axes, LB[1:]):
        d = g[g.term == L].sort_values("HR").reset_index(drop=True)
        mk = np.where(d.assignment == "modal", "o", "D"); col = np.where(d["cov"] == "M3", CL[L], "#555555")
        for i, r in d.iterrows():
            if not np.isnan(r.lo):
                ax.plot([i, i], [max(r.lo, LO), min(r.hi, HI)], color=col[i], lw=0.6, alpha=0.6)
                if r.hi > HI:
                    ax.plot(i, HI, "^", color=col[i], ms=2.5, clip_on=False)
                if r.lo < LO:
                    ax.plot(i, LO, "v", color=col[i], ms=2.5, clip_on=False)
            ax.plot(i, r.HR, mk[i], color=col[i], ms=3, mfc=col[i] if r.assignment == "modal" else "white")
        vals = pd.concat([d.HR, d.lo.clip(lower=LO), d.hi.clip(upper=HI)]).dropna()
        ylo, yhi = max(LO, vals.min() / 1.1), min(HI, vals.max() * 1.1)
        ax.axhline(1, color=GREY, lw=0.7, ls=":"); ax.set_yscale("log"); ax.set_ylim(ylo, yhi); ax.set_xticks([])
        tk = [t for t in ([0.5, 0.7, 1, 1.5, 2, 3, 5] if yhi / ylo < 6 else [0.25, 0.5, 1, 2, 4, 8, 16]) if ylo <= t <= yhi]
        ax.set_yticks(tk); ax.set_yticklabels([f"{t:g}" for t in tk]); ax.minorticks_off()
        ax.set_ylabel("Hazard ratio"); ax.set_title(f"{L} versus low symptom burden ({len(d)} specifications)")
        ax.legend(handles=[Line2D([], [], marker="o", ls="", color=CL[L], ms=4, label="Modal assignment"),
                           Line2D([], [], marker="D", ls="", color=CL[L], mfc="white", ms=4, label="Corrected"),
                           Line2D([], [], color=CL[L], lw=2, label="Model 3"), Line2D([], [], color="#555555", lw=2, label="Model 4")],
                  loc="upper left", ncol=4)
    axes[-1].set_xlabel("Specifications ordered by hazard ratio")
    fig.tight_layout(); fig.savefig(os.path.join(SUP, "FigureS3_sensitivity_grid.png")); plt.close(fig)

# ------------------------------------------------------------------ Figure S2: replicate distributions
print("Figure S2")
if os.path.exists("data/derived_v2/rev05/boot_replicates.rds") and have("rev05_corrected.csv"):
    import subprocess
    subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "-e",
                    'for (s in c("jk","boot")) { x <- readRDS(sprintf("data/derived_v2/rev05/%s_replicates.rds", s)); x$variance <- s; '
                    'write.csv(x[, c("variance","rep","model","imp","clsSleepDisturbance","clsMixedSymptom","clsHigh")], '
                    'sprintf("revision/output/rev05_%s_replicates.csv", s), row.names = FALSE) }'], check=True)
    rep = pd.concat([pd.read_csv(R + f"rev05_{s}_replicates.csv") for s in ("jk", "boot")])
    fits = pd.read_csv(R + "rev05_corrected.csv")
    # rows: jackknife, bootstrap (each on its own axis: a jackknife replicate omits one unit and varies little);
    # columns: classes; Model 3 in the class colour, Model 4 dashed grey; bootstrap axis cut at +/-3
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.4))
    BT_LIM = 3.0
    jv = rep[rep.variance == "jk"][["clsSleepDisturbance", "clsMixedSymptom", "clsHigh"]].values
    jlim = (np.nanmin(jv) - 0.05, np.nanmax(jv) + 0.05)
    for i, (s, ttl) in enumerate((("jk", "Jackknife, 214 replicates"), ("boot", "Bootstrap, 500 replicates"))):
        for j, (k, L) in enumerate(zip(["SleepDisturbance", "MixedSymptom", "High"], LB[1:])):
            ax = axes[i, j]; lim = jlim if s == "jk" else (-BT_LIM, BT_LIM)
            bins = np.linspace(lim[0], lim[1], 61)
            notes = []
            for m, c, ls in (("M3", CL[L], "-"), ("M4", "#555555", "--")):
                v = rep[(rep.variance == s) & (rep.model == m)]["cls" + k].dropna().values
                out = int(((v < lim[0]) | (v > lim[1])).sum())
                ax.hist(np.clip(v, lim[0], lim[1]), bins=bins, density=True, histtype="step", color=c, ls=ls, lw=1)
                est = np.log(fits[(fits.variance == s) & (fits.model == m) & (fits.term == k)].HR.values[0])
                ax.axvline(est, color=c, ls=ls, lw=0.8)
                if out:
                    notes.append(f"Model {m[1]}: {out} fit{'s' if out > 1 else ''}")
            ax.axvline(0, color=GREY, lw=0.6, ls=":"); ax.set_xlim(*lim); ax.set_yticks([])
            if s == "boot":
                ax.set_xticks([-2, -1, 0, 1, 2])
            ax.set_title(f"{L}" if i == 0 else "", fontsize=7)
            if notes:
                ax.text(0.02, 0.97, "\n".join(["Beyond the axis:"] + notes), transform=ax.transAxes, ha="left", va="top",
                        fontsize=6, color="#333333")
            if j == 0:
                ax.set_ylabel(ttl, fontsize=7)
            if i == 1:
                ax.set_xlabel("Log hazard ratio")
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color="#333333", lw=1, label="Model 3 (class colour)"),
                        Line2D([], [], color="#555555", lw=1, ls="--", label="Model 4")],
               loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.04))
    fig.tight_layout(); fig.savefig(os.path.join(SUP, "FigureS2_replicate_distributions.png")); plt.close(fig)

# ------------------------------------------------------------------ Figure S4: cumulative incidence
print("Figure S4")
if have("rev08_cif_curves.csv"):
    cf = pd.read_csv(R + "rev08_cif_curves.csv"); cf["class"] = cf["class"].map(KEY)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=True, gridspec_kw={"wspace": 0.12})
    for ax, (v, ttl) in zip(axes, [("cancer", "Cancer death"), ("heart", "Heart disease death"), ("other", "Other causes")]):
        for L in LB:
            d = cf[(cf["class"] == L) & (cf.time <= 12)]; ax.step(d.time, 100 * d[v], where="post", color=CL[L], lw=1.1, label=L)
        ax.set_title(ttl); ax.set_xlim(0, 12); ax.set_xticks(range(0, 13, 3)); ax.set_xlabel("Years since examination")
    axes[0].set_ylabel("Cumulative incidence (%)"); axes[0].legend(loc="upper left", fontsize=6)
    fig.tight_layout(); fig.savefig(os.path.join(SUP, "FigureS4_cumulative_incidence.png")); plt.close(fig)

# ------------------------------------------------------------------ Figure S5: subgroups
print("Figure S5")
if have("rev08_subgroups.csv"):
    sg = pd.read_csv(R + "rev08_subgroups.csv"); sg["cls"] = sg.term.map(KEY)
    groups = list(dict.fromkeys(sg.subgroup)); fig, ax = plt.subplots(figsize=(6.4, 6.2))
    yy = 0; ticks = []; labels = []
    for gname in groups:
        d = sg[sg.subgroup == gname]
        for off, L in zip((0.25, 0, -0.25), LB[1:]):
            r = d[d.cls == L]
            if len(r):
                r = r.iloc[0]; lo, hi = max(r.lo, 0.2), min(r.hi, 10)
                ax.plot([lo, hi], [yy + off] * 2, color=CL[L], lw=0.8); ax.plot(r.HR, yy + off, "o", color=CL[L], ms=3)
                if r.hi > 10:
                    ax.plot(10, yy + off, ">", color=CL[L], ms=3, clip_on=False)
                if r.lo < 0.2:
                    ax.plot(0.2, yy + off, "<", color=CL[L], ms=3, clip_on=False)
        ticks.append(yy); labels.append(f"{gname.replace('>=', '≥')} (n = {int(d.n.iloc[0]):,}; {int(d.deaths.iloc[0])} deaths)"); yy -= 1
    ax.axvline(1, color=GREY, lw=0.7, ls=":"); ax.set_xscale("log"); ax.set_xlim(0.2, 10)
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 8]); ax.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8"]); ax.minorticks_off()
    ax.set_yticks(ticks); ax.set_yticklabels(labels); ax.set_xlabel("Hazard ratio versus low symptom burden (Model 2)")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=CL[L], marker="o", ms=3, label=L) for L in LB[1:]], loc="lower center",
              bbox_to_anchor=(0.5, 1.0), ncol=3)
    fig.savefig(os.path.join(SUP, "FigureS5_subgroups.png")); plt.close(fig)
print("done")
