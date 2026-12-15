"""Publication figures from saved tables (no model refitting except one descriptive PLS-DA fit for the score plot).
Writes only to paper_figures/ and refuses to overwrite existing files."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from sklearn.cross_decomposition import PLSRegression
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "paper_figures"
OUT.mkdir(exist_ok=True)
T = ROOT / "outputs" / "tables"
BLUE, ORANGE, GREEN, VERM, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#7f7f7f"   # Okabe-Ito
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.8, "savefig.dpi": 300, "figure.dpi": 100})
NAMES = {"AN005559": "AN005559\namino acids", "AN005560": "AN005560\nbile/fatty acids", "AN005561": "AN005561\norganic acids/sugars",
         "AN005564": "AN005564\nother lipids (excluded)", "M4 baseline": "ST000816 DKD\nplasma lipidomics"}


def save(fig, name):
    p = OUT / name
    if p.exists():
        sys.exit(f"{p} exists; not overwriting")
    fig.savefig(p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", p.relative_to(ROOT))


def fig1_flow():
    steps = [("Public mwTab data\nST003390, ST000816,\nST003274/75", BLUE), ("Cleaning & QC\nflag, never delete", BLUE),
             ("In-fold pipeline\nimpute, variance filter,\nlog10, scale", ORANGE), ("Six models\nnested / LOO CV", ORANGE),
             ("Permutation tests,\nBH-FDR, PLS-DA", GREEN), ("SHAP & KEGG\nenrichment", GREEN),
             ("Research outputs\nscoring tool, dashboard", GREY)]
    fig, ax = plt.subplots(figsize=(12, 2.6)); ax.axis("off"); ax.set_xlim(0, len(steps) * 1.9); ax.set_ylim(0, 1.6)
    for i, (t, c) in enumerate(steps):
        x = i * 1.9 + 0.05
        ax.add_patch(FancyBboxPatch((x, 0.45), 1.6, 0.85, boxstyle="round,pad=0.02", fc="white", ec=c, lw=1.6))
        ax.text(x + 0.8, 0.875, t, ha="center", va="center", fontsize=7)
        if i < len(steps) - 1:
            ax.annotate("", xy=(x + 1.88, 0.875), xytext=(x + 1.64, 0.875), arrowprops=dict(arrowstyle="->", color="black"))
    ax.text(len(steps) * 0.95, 0.1, "Research use only. Internal validation only; no external or clinical validation.",
            ha="center", fontsize=8, style="italic")
    save(fig, "Fig1_pipeline_flow.png")


def fig2_auc():
    d = pd.read_csv(T / "MODEL_COMPARISON.csv"); d = d[d.preprocessing == "log10"]
    order = ["AN005559", "AN005560", "AN005561", "AN005564", "M4 baseline"]
    models = ["LogisticRegression", "LASSO", "SVM", "RandomForest", "XGBoost", "LightGBM"]
    cols = [BLUE, ORANGE, GREEN, VERM, "#CC79A7", "#56B4E9"]
    fig, ax = plt.subplots(figsize=(8, 4))
    for i, a in enumerate(order):
        s = d[d.analysis_id == a].set_index("model")
        for j, m in enumerate(models):
            if m not in s.index:
                continue
            r = s.loc[m]; x = i + (j - 2.5) * 0.12
            ax.errorbar(x, r.roc_auc, yerr=[[r.roc_auc - r.auc_ci_low], [r.auc_ci_high - r.roc_auc]], fmt="o", ms=4,
                        color=cols[j], alpha=0.45 if a == "AN005564" else 1, capsize=2, lw=1, label=m if i == 0 else None)
    ax.axhline(0.5, color="k", ls=":", lw=0.8); ax.text(-0.45, 0.51, "chance (0.5)", fontsize=7, ha="left")
    ax.axvspan(2.5, 3.5, color="#eeeeee", zorder=0)
    ax.set_xticks(range(len(order))); ax.set_xticklabels([NAMES[a] for a in order], fontsize=7.5)
    ax.set_ylabel("ROC AUC (95% bootstrap CI)"); ax.set_ylim(0, 1.05)
    ax.legend(ncol=3, fontsize=7, frameon=False, loc="lower left")
    ax.set_title("Cross-validated AUC by panel and model (internal validation only)", fontsize=9)
    fig.text(0.01, -0.03, "ST003390: 100 T2DM vs 200 healthy, 5x5 nested CV. ST000816: n=20, leave-one-out. Grey: excluded from "
             "interpretation (unresolved technical confound).\nCIs resample out-of-fold scores and ignore refitting variability. AUC below 0.5 in n=20 reflects noise (leave-one-out, log10 preprocessing).", fontsize=6.5)
    save(fig, "Fig2_auc_by_panel_and_model.png")


def fig3_volcano():
    b = pd.read_csv(T / "BIOMARKER_RESULTS.csv")
    panels = ["AN005559", "AN005560", "AN005561"]
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.4), sharey=False)
    for ax, a in zip(axs, panels):
        s = b[b.analysis_id == a].copy(); s["nl"] = -np.log10(s.q_bh_within_analysis.clip(lower=1e-300))
        sig = (s.q_bh_within_analysis < 0.05) & (s.log2_fc_median.abs() >= 1)
        ax.scatter(s.log2_fc_median[~sig], s.nl[~sig], s=10, c=GREY, alpha=0.6, lw=0)
        ax.scatter(s.log2_fc_median[sig], s.nl[sig], s=12, c=VERM, lw=0)
        lo, hi = s.log2_fc_median.min(), s.log2_fc_median.max(); pad = 0.25 * (hi - lo); ax.set_xlim(lo - pad, hi + pad)
        top = s.nsmallest(4, "q_bh_within_analysis")
        for k, (_, r) in enumerate(top.iterrows(), 1):
            ax.annotate(str(k), (r.log2_fc_median, r.nl), fontsize=7, weight="bold", xytext=(4, 3), textcoords="offset points")
        key = "\n".join(f"{k}  {n}" for k, n in enumerate(top.feature, 1))
        right = a == "AN005560"
        ax.text(0.97 if right else 0.03, 0.97, key, transform=ax.transAxes, fontsize=6.5, va="top", ha="right" if right else "left",
                bbox=dict(fc="white", ec="#cccccc", lw=0.5, pad=2))
        ax.axhline(-np.log10(0.05), color="k", ls=":", lw=0.7); ax.axvline(0, color="k", lw=0.5)
        ax.set_title(NAMES[a].replace("\n", " "), fontsize=8); ax.set_xlabel("log2 median ratio (T2DM / healthy)")
    axs[0].set_ylabel("-log10 BH q (within panel)")
    fig.text(0.01, -0.04, "Numbers: four smallest q. Orange: q<0.05 and |log2 ratio|>=1 (exploratory; one study, no external validation). Mann-Whitney U, "
             "BH-FDR within panel. AN005564 omitted (excluded).", fontsize=6.5)
    fig.tight_layout(); save(fig, "Fig3_volcano_by_panel.png")


def prep(path):
    d = pd.read_csv(path); y = (d.phenotype == "T2DM").astype(int).values
    X = d.drop(columns=["sample_id", "phenotype"]).apply(pd.to_numeric, errors="coerce")
    X = X.loc[:, X.var(skipna=True) > 0]
    X = SimpleImputer(strategy="median").fit_transform(X)
    return StandardScaler().fit_transform(np.log10(np.clip(X, 0, None) + 1e-6)), y


def fig4_plsda():
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.4))
    for ax, a in zip(axs, ["AN005559", "AN005560", "AN005561"]):
        X, y = prep(ROOT / "data" / "processed" / a / "clean_matrix.csv")
        sc = PLSRegression(n_components=2, scale=False).fit(X, y).x_scores_
        for lab, c, n in [(0, BLUE, "Healthy"), (1, VERM, "T2DM")]:
            ax.scatter(sc[y == lab, 0], sc[y == lab, 1], s=9, c=c, alpha=0.7, lw=0, label=f"{n} (n={int((y == lab).sum())})")
        ax.set_title(NAMES[a].replace("\n", " "), fontsize=8); ax.set_xlabel("PLS component 1"); ax.set_ylabel("PLS component 2")
        ax.legend(fontsize=6.5, frameon=False)
    fig.text(0.01, -0.04, "Descriptive 2-component PLS-DA fitted on all samples (log10, standardised). It illustrates structure; "
             "it is not a performance estimate (see nested-CV AUC, Fig. 2).", fontsize=6.5)
    fig.tight_layout(); save(fig, "Fig4_plsda_scores.png")


def fig5_heart():
    d = pd.read_csv(T / "dcd" / "DCD_MODELS.csv")
    fig, ax = plt.subplots(figsize=(6.5, 4.2)); y = 0
    ticks = []
    for ds, c, lab in [("ST003274", BLUE, "Metabolites (ST003274)"), ("ST003275", ORANGE, "Lipids (ST003275)")]:
        for _, r in d[d.dataset == ds].iterrows():
            ax.errorbar(r.roc_auc, y, xerr=[[r.roc_auc - r.auc_ci_low], [r.auc_ci_high - r.roc_auc]], fmt="o", color=c, capsize=2, ms=5)
            ax.text(1.03, y, f"p={r.permutation_p:.2f}", fontsize=6.5, va="center"); ticks.append((y, f"{r.model}"))
            y += 1
        y += 0.8
    ax.axvline(0.5, color="k", ls=":", lw=0.8)
    ax.set_yticks([t[0] for t in ticks]); ax.set_yticklabels([t[1] for t in ticks], fontsize=7); 
    ax.set_xlim(0, 1.15); ax.set_xlabel("Leave-one-out ROC AUC (95% bootstrap CI)")
    ax.set_ylim(12.8, -1.3); ax.text(0.02, -0.85, "Metabolites (ST003274)", color=BLUE, fontsize=7, weight="bold"); ax.text(0.02, 5.95, "Lipids (ST003275)", color=ORANGE, fontsize=7, weight="bold")
    ax.set_title("Heart tissue: diabetes within ischaemic cardiomyopathy (n=30)", fontsize=9)
    fig.text(0.01, -0.07, "End-stage myocardial TISSUE, not blood. Exploratory; permutation p uncorrected; smallest p (0.047) gives "
             "BH q=0.21 over 12 models.\nSex imbalanced (13M/1F vs 9M/7F). Not a blood-based diabetic cardiovascular biomarker result.", fontsize=6.3)
    save(fig, "Fig5_heart_tissue_models.png")


if __name__ == "__main__":
    for f in (fig1_flow, fig2_auc, fig3_volcano, fig4_plsda, fig5_heart):
        f()
