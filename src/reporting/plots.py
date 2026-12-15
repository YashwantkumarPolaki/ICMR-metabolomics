import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.metrics import roc_curve
from sklearn.preprocessing import StandardScaler

from ..models.zoo import safe_log

# Okabe-Ito, colour-blind safe
COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00"]


def _grid(n, size=(5.2, 4.6), cols=2):
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(size[0] * cols, size[1] * rows), squeeze=False)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    return fig, axes.ravel()[:n]


def roc_figure(results, names, path):
    """results: {analysis: (y, {model: result})}. Curves use rank-averaged out-of-fold scores."""
    fig, axes = _grid(len(results))
    for ax, (aid, (y, models)) in zip(axes, results.items()):
        for c, (m, r) in zip(COLORS, models.items()):
            fpr, tpr, _ = roc_curve(y, r["score"])
            ax.plot(fpr, tpr, color=c, lw=1.6, label=f"{m} ({r['metrics']['roc_auc']:.3f})")
        ax.plot([0, 1], [0, 1], "--", color="#888888", lw=1)
        ax.set_title(f"{aid}: {names[aid]}\nn={len(y)}", fontsize=10)
        ax.set_xlabel("False positive rate")
        ax.set_ylabel("True positive rate")
        ax.legend(fontsize=7.5, frameon=False, loc="lower right", title="mean AUC", title_fontsize=7.5)
    fig.suptitle("T2DM vs healthy control, nested CV (internal validation only, serum, ST003390)", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def pca_figure(data, names, path, positive, negative="Healthy Control"):
    fig, axes = _grid(len(data))
    for ax, (aid, df) in zip(axes, data.items()):
        X = df.drop(columns="phenotype")
        Z = StandardScaler().fit_transform(safe_log(SimpleImputer(strategy="median").fit_transform(X)))
        pca = PCA(2, random_state=0).fit(Z)
        T = pca.transform(Z)
        for c, label, mask in ((COLORS[0], negative, df.phenotype != positive),
                               (COLORS[1], positive, df.phenotype == positive)):
            if mask.any():
                ax.scatter(*T[mask.values].T, s=10, alpha=0.7, color=c, label=f"{label} (n={mask.sum()})")
        v = pca.explained_variance_ratio_ * 100
        ax.set(xlabel=f"PC1 ({v[0]:.1f}%)", ylabel=f"PC2 ({v[1]:.1f}%)")
        ax.set_title(f"{aid}: {names[aid]}", fontsize=10)
        ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def shap_figure(items, names, path, top=12):
    """items: {analysis: (values, X_log_frame)}"""
    fig = plt.figure(figsize=(16, 6 * int(np.ceil(len(items) / 2))))
    for i, (aid, (values, X)) in enumerate(items.items(), 1):
        plt.subplot(int(np.ceil(len(items) / 2)), 2, i)
        shap.summary_plot(values, X, max_display=top, show=False, plot_size=None,
                          rng=np.random.default_rng(0))
        plt.title(f"{aid}: {names[aid]}", fontsize=11)
        plt.xlabel("SHAP value (log-odds, towards T2DM)")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def individual_figure(cases, path, top=8):
    """cases: list of (title, shap_row, feature_names)"""
    fig, axes = _grid(len(cases), size=(6.5, 3.6))
    for ax, (title, row, feats) in zip(axes, cases):
        s = pd.Series(row, index=feats)
        s = s[s.abs().nlargest(top).index][::-1]
        ax.barh(s.index, s.values, color=[COLORS[1] if v > 0 else COLORS[0] for v in s.values])
        ax.axvline(0, color="#444444", lw=0.8)
        ax.set_title(title, fontsize=9)
        ax.tick_params(labelsize=8)
    fig.suptitle("Individual out-of-fold explanations (positive pushes towards T2DM)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=140)
    plt.close(fig)


def scree_figure(data, names, path, n=10):
    fig, axes = _grid(len(data), size=(5.2, 3.6))
    rows = []
    for ax, (aid, df) in zip(axes, data.items()):
        X = df.drop(columns="phenotype")
        Z = StandardScaler().fit_transform(safe_log(SimpleImputer(strategy="median").fit_transform(X)))
        v = PCA(min(n, *Z.shape), random_state=0).fit(Z).explained_variance_ratio_ * 100
        rows += [{"analysis_id": aid, "component": i + 1, "explained_variance_percent": x} for i, x in enumerate(v)]
        x = np.arange(1, len(v) + 1)
        ax.bar(x, v, color=COLORS[0])
        ax.plot(x, np.cumsum(v), color=COLORS[1], marker="o", ms=3)
        ax.set(xlabel="Principal component", ylabel="Explained variance (%)", xticks=x)
        ax.set_title(f"{aid}: {names[aid]} (line: cumulative)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
    return pd.DataFrame(rows)


def heatmap_figure(matrices, names, path):
    fig, axes = _grid(len(matrices), size=(6, 5.4))
    for ax, (aid, m) in zip(axes, matrices.items()):
        im = ax.imshow(m.values, cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
        ax.set_title(f"{aid}: {names[aid]} ({len(m)} features)", fontsize=10)
        if len(m) <= 40:
            ax.set_xticks(range(len(m)), m.columns, rotation=90, fontsize=6)
            ax.set_yticks(range(len(m)), m.index, fontsize=6)
        else:
            ax.set_xticks([])
            ax.set_yticks([])
        fig.colorbar(im, ax=ax, shrink=0.8, label="Spearman rho")
    fig.suptitle("Within-group feature correlation, hierarchically ordered (association, not causation)")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=140)
    plt.close(fig)


def confusion_figure(comparison, path):
    """Rows: analyses. Columns: models. Counts from out-of-fold majority vote."""
    aids, models = list(comparison.analysis_id.unique()), list(comparison.model.unique())
    fig, axes = plt.subplots(len(aids), len(models), figsize=(2.1 * len(models), 2.1 * len(aids)), squeeze=False)
    for i, aid in enumerate(aids):
        for j, model in enumerate(models):
            r = comparison[(comparison.analysis_id == aid) & (comparison.model == model)].iloc[0]
            cm = np.array([[r.tn, r.fp], [r.fn, r.tp]], dtype=float)
            ax = axes[i, j]
            ax.imshow(cm / cm.sum(axis=1, keepdims=True), cmap="Blues", vmin=0, vmax=1)
            for a in range(2):
                for b in range(2):
                    ax.text(b, a, int(cm[a, b]), ha="center", va="center", fontsize=10,
                            color="white" if cm[a, b] / cm[a].sum() > 0.5 else "black")
            ax.set_xticks([0, 1], ["ctrl", "case"], fontsize=7)
            ax.set_yticks([0, 1], ["ctrl", "case"], fontsize=7)
            ax.set_title(f"{aid}\n{model}", fontsize=8)
    fig.suptitle("Confusion matrices (rows actual, columns predicted)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=130)
    plt.close(fig)


def calibration_figure(curves, path):
    """curves: {analysis: {model: calibration dict}}"""
    fig, axes = _grid(len(curves), size=(5, 4.4))
    for ax, (aid, models) in zip(axes, curves.items()):
        for c, (m, r) in zip(COLORS + ["#56B4E9"], models.items()):
            ax.plot(r["mean_predicted"], r["observed_fraction"], marker="o", ms=3, color=c,
                    label=f"{m} (Brier {r['brier']:.3f})")
        ax.plot([0, 1], [0, 1], "--", color="#888888", lw=1)
        ax.set(xlabel="Mean predicted probability", ylabel="Observed T2DM fraction", title=aid)
        ax.legend(fontsize=7, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
