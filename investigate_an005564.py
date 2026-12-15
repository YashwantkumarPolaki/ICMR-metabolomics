"""Technical-confounding investigation of the AN005564 lipid panel. Diagnostic only.

No feature is removed from any completed model and no completed output is changed; new files go to
outputs/investigations/AN005564/. Panels are compared side by side and their values are never pooled."""
import re

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.evaluation.metrics import bootstrap_auc_ci
from src.ingestion.download import ensure_analysis
from src.ingestion.mwtab import read_mwtab
from src.models.zoo import make_model
from src.utils import OUT, PROCESSED, ROOT, load_config, require_memory

DEST = OUT / "investigations" / "AN005564"
TARGET = "AN005564"
# group: (label, colour, marker) - marker shape duplicates the colour encoding
GROUPS = {0: ("control", "#2a78d6", "o"), 1: ("T2DM", "#eb6834", "^")}


def load(aid, cfg):
    df = pd.read_csv(PROCESSED / aid / "clean_matrix.csv", index_col=0)
    return df.drop(columns="phenotype"), (df.phenotype == cfg["positive_label"]).astype(int)


def walk(node, prefix=""):
    """(key, text) for every text field outside the abundance tables."""
    if isinstance(node, dict):
        for k, v in node.items():
            if k not in ("Data", "Metabolites", "SUBJECT_SAMPLE_FACTORS"):
                yield from walk(v, f"{prefix}{k}.")
    elif isinstance(node, str):
        yield prefix.rstrip("."), node


def metadata(cfg):
    rows = []
    for aid in cfg["analyses"]:
        path, _ = ensure_analysis(aid, cfg, ROOT / "data" / "raw")
        doc = read_mwtab(path)
        text = dict(walk(doc))
        blob = " ".join(text.values()).lower()
        ms, chrom = doc.get("MS", {}), doc.get("CHROMATOGRAPHY", {})
        rows.append({"analysis_id": aid, "units": doc["MS_METABOLITE_DATA"].get("Units", ""),
                     "instrument": ms.get("INSTRUMENT_NAME", ""), "column": chrom.get("COLUMN_NAME", ""),
                     "solvent_a": chrom.get("SOLVENT_A", ""), "solvent_b": chrom.get("SOLVENT_B", ""),
                     "analysis_comment": ms.get("MS_COMMENTS", ""),
                     "comment_mentions_calibration": "calibrat" in ms.get("MS_COMMENTS", "").lower(),
                     "comment_mentions_internal_standard": "internal standard" in ms.get("MS_COMMENTS", "").lower(),
                     "record_mentions_run_order_or_batch_design": bool(
                         re.search(r"run order|injection order|randomi[sz]|batch correction", blob)),
                     "record_mentions_qc_samples": bool(re.search(r"\bqc\b|quality control", blob))})
    return pd.DataFrame(rows)


def panel_shift(aid, X, y):
    ratio = np.log2(X[y == 1].median() / X[y == 0].median()).replace([np.inf, -np.inf], np.nan).dropna()
    med, total = X.median(axis=1), X.sum(axis=1)
    order = X.index.to_series().str.extract(r"(\d+)")[0].astype(int)
    row = {"analysis_id": aid, "n_features": X.shape[1], "median_log2_ratio": ratio.median(),
           "fraction_lower_in_t2dm": (ratio < 0).mean(), "fraction_over_4fold": (ratio.abs() > 2).mean(),
           "sample_median_auc": roc_auc_score(y, med), "sample_total_auc": roc_auc_score(y, total)}
    for label, g in (("control", 0), ("t2dm", 1)):  # sample number is only a possible proxy for run order
        row[f"spearman_sample_number_vs_median_{label}"] = spearmanr(order[y == g], med[y == g]).statistic
    return row


def class_table(X, y):
    classes = pd.Series([re.split(r"[ (]", f)[0] for f in X.columns], index=X.columns)
    rows = []
    for cls, cols in classes.groupby(classes).groups.items():
        sub = X[cols]
        ratio = np.log2(sub[y == 1].median() / sub[y == 0].median()).replace([np.inf, -np.inf], np.nan)
        floor = sub.min()  # smallest value reported for each species
        near = sub <= floor * 3
        rows.append({"lipid_class": cls, "n_species": len(cols), "median_log2_ratio": ratio.median(),
                     "fraction_lower_in_t2dm": (ratio < 0).mean(),
                     "class_total_log2_ratio": np.log2(sub[y == 1].sum(axis=1).median()
                                                       / sub[y == 0].sum(axis=1).median()),
                     "class_total_auc": roc_auc_score(y, sub.sum(axis=1)),
                     "control_fraction_near_floor": near[y == 0].values.mean(),
                     "t2dm_fraction_near_floor": near[y == 1].values.mean()})
    return pd.DataFrame(rows).sort_values("n_species", ascending=False), classes


def ffa_key(name):
    """'FFA (18:1)' and 'FFA(18:1n9)' -> '18:1'; hydroxy and dicarboxylic forms are not matched."""
    m = re.fullmatch(r"FFA\s*\((\d+:\d+)(?:n[\d_ n]+)?\)(?:-isomer(?:-\d+)?)?", name.strip())
    return m.group(1) if m else None


def ffa_cross_method(lipid, other, y):
    """Same fatty acids, same serum samples, two methods. Isomers are summed within each panel."""
    def summed(X):
        keys = {c: ffa_key(c) for c in X.columns}
        return {k: X[[c for c, v in keys.items() if v == k]].sum(axis=1) for k in sorted({v for v in keys.values() if v})}

    a, b = summed(lipid), summed(other)
    rows = []
    for k in sorted(set(a) & set(b)):
        u, v = a[k], b[k].loc[a[k].index]
        row = {"fatty_acid": f"FFA {k}", "log2_ratio_AN005564": np.log2(u[y == 1].median() / u[y == 0].median()),
               "log2_ratio_AN005560": np.log2(v[y == 1].median() / v[y == 0].median()),
               "auc_AN005564": roc_auc_score(y, u), "auc_AN005560": roc_auc_score(y, v),
               "sample_spearman_control": spearmanr(u[y == 0], v[y == 0]).statistic,
               "sample_spearman_t2dm": spearmanr(u[y == 1], v[y == 1]).statistic}
        row["same_direction"] = np.sign(row["log2_ratio_AN005564"]) == np.sign(row["log2_ratio_AN005560"])
        rows.append(row)
    return pd.DataFrame(rows)


def cv_auc(X, y, cfg, model="LogisticRegression", log=True):
    require_memory(f"{model} {X.shape[1]} features")
    splitter = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=cfg["seed"])
    oof, total = np.zeros(len(y)), np.zeros(len(y))
    for i, (tr, te) in enumerate(splitter.split(X, y)):
        pipe, _ = make_model(model, cfg["seed"], log)
        pipe.fit(X.iloc[tr], y.iloc[tr])
        oof[te] = pipe.predict_proba(X.iloc[te])[:, 1]
        if i % 5 == 4:
            total += oof / 5
    return total  # out-of-fold probability, averaged over the 5 repeats


def auc_table(variants, y, cfg):
    """AUC of each diagnostic variant with a subject bootstrap CI and the paired difference from the first one."""
    scores = [cv_auc(Z, y, cfg, log=log) for _, Z, log in variants]
    yv = y.values
    rng = np.random.default_rng(cfg["seed"])
    boots = []
    while len(boots) < cfg["n_bootstrap"]:
        i = rng.integers(0, len(yv), len(yv))
        if yv[i].min() != yv[i].max():
            boots.append(i)
    reference = np.array([roc_auc_score(yv[i], scores[0][i]) for i in boots])
    rows = []
    for (name, Z, _), score in zip(variants, scores):
        sample = np.array([roc_auc_score(yv[i], score[i]) for i in boots])
        lo, hi = bootstrap_auc_ci(yv, score, cfg["n_bootstrap"], cfg["seed"])
        d_lo, d_hi = np.quantile(sample - reference, [0.025, 0.975])
        rows.append({"variant": name, "n_features": Z.shape[1], "model": "LogisticRegression (fixed C=1)",
                     "auc": roc_auc_score(yv, score), "auc_ci_low": lo, "auc_ci_high": hi,
                     "difference_from_reference": roc_auc_score(yv, score) - roc_auc_score(yv, scores[0]),
                     "difference_ci_low": d_lo, "difference_ci_high": d_hi,
                     "purpose": "diagnostic only; not a primary result"})
    return pd.DataFrame(rows)


def median_ratio_ci(A, B, n_boot, seed, batch=50):
    """log2(median B / median A) per column with a percentile bootstrap CI (groups resampled separately)."""
    a, b = np.asarray(A, float), np.asarray(B, float)
    rng = np.random.default_rng(seed)
    draws = []
    for start in range(0, n_boot, batch):
        k = min(batch, n_boot - start)
        ma = np.median(a[rng.integers(0, len(a), (k, len(a)))], axis=1)
        mb = np.median(b[rng.integers(0, len(b), (k, len(b)))], axis=1)
        draws.append(np.log2(mb / ma))
    lo, hi = np.quantile(np.vstack(draws), [0.025, 0.975], axis=0)
    return np.log2(np.median(b, axis=0) / np.median(a, axis=0)), lo, hi


def effect_sizes(X, y, classes, cfg):
    """Per species and per class total: median ratio and rank-biserial correlation, each with a 95% CI."""
    totals = pd.DataFrame({c: X[cols].sum(axis=1) for c, cols in classes.groupby(classes).groups.items()})
    out = []
    for frame in (X, totals):
        require_memory("effect sizes")
        ratio, lo, hi = median_ratio_ci(frame[y == 0], frame[y == 1], cfg["n_bootstrap"], cfg["seed"])
        rows = []
        for j, col in enumerate(frame.columns):
            auc = roc_auc_score(y, frame[col])
            a_lo, a_hi = bootstrap_auc_ci(y.values, frame[col].values, 500, cfg["seed"])
            rows.append({"name": col, "log2_median_ratio": ratio[j], "ratio_ci_low": lo[j], "ratio_ci_high": hi[j],
                         "rank_biserial": 2 * auc - 1, "rank_biserial_ci_low": 2 * a_lo - 1,
                         "rank_biserial_ci_high": 2 * a_hi - 1})
        out.append(pd.DataFrame(rows))
    return out


def finish(fig, name):
    for ax in fig.axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#e6e6e6", linewidth=0.6)
        ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(DEST / f"{name}.png", dpi=150)
    plt.close(fig)


def scatter_groups(ax, x, value, y):
    for g, (label, colour, marker) in GROUPS.items():
        ax.scatter(x[y == g], value[y == g], s=14, c=colour, marker=marker, label=label, linewidths=0)


def figures(case_control, X, y, classes, class_effects, ffa):
    fig, axes = plt.subplots(len(case_control), 1, figsize=(10, 2.6 * len(case_control)), squeeze=False)
    for ax, (aid, (Z, yz)) in zip(axes[:, 0], case_control.items()):
        number = Z.index.to_series().str.extract(r"(\d+)")[0].astype(int)
        scatter_groups(ax, number, Z.median(axis=1), yz)
        ax.set(yscale="log", title=f"{aid}: median abundance of each sample", ylabel="median (panel units)")
    axes[0, 0].legend(frameon=False)
    axes[-1, 0].set_xlabel("sample number within its group (run order is not deposited)")
    finish(fig, "SAMPLE_MEDIANS_BY_PANEL")

    tag = classes == "TAG"
    fig, ax = plt.subplots(figsize=(7, 6))
    scatter_groups(ax, X.loc[:, ~tag].sum(axis=1), X.loc[:, tag].sum(axis=1), y)
    ax.set(xscale="log", yscale="log", title="AN005564: one point per sample",
           xlabel="total of all non-TAG species (uM)", ylabel="total of TAG species (uM)")
    ax.legend(frameon=False)
    finish(fig, "SAMPLE_TAG_VS_OTHER_LIPIDS")

    t = class_effects.sort_values("log2_median_ratio")
    fig, ax = plt.subplots(figsize=(7, 0.34 * len(t) + 1.2))
    ax.errorbar(t.log2_median_ratio, t.name, fmt="o", color="#2a78d6", markersize=5, linewidth=1.5,
                xerr=[t.log2_median_ratio - t.ratio_ci_low, t.ratio_ci_high - t.log2_median_ratio])
    ax.axvline(0, color="#777777", linewidth=1)
    ax.set(title="AN005564 lipid-class totals, T2DM vs control", xlabel="log2 ratio of medians (95% bootstrap CI)")
    finish(fig, "LIPID_CLASS_RATIOS")

    fig, ax = plt.subplots(figsize=(6.5, 6))
    ax.scatter(ffa.log2_ratio_AN005560, ffa.log2_ratio_AN005564, s=28, c="#2a78d6")
    lim = 1.1 * np.abs(ffa[["log2_ratio_AN005560", "log2_ratio_AN005564"]].values).max()
    ax.plot([-lim, lim], [-lim, lim], color="#777777", linewidth=1, linestyle="--")
    ax.axhline(0, color="#bbbbbb", linewidth=0.8)
    ax.axvline(0, color="#bbbbbb", linewidth=0.8)
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), title="Same fatty acids, same samples, two methods",
           xlabel="log2 T2DM/control, fatty-acid panel (AN005560)",
           ylabel="log2 T2DM/control, lipid panel (AN005564)")
    finish(fig, "FFA_CROSS_METHOD")


def main():
    cfg = load_config()
    DEST.mkdir(parents=True, exist_ok=True)
    if any(DEST.iterdir()):
        raise SystemExit(f"{DEST} already has results; move them aside before rerunning")
    data = {a: load(a, cfg) for a in cfg["analyses"]}
    case_control = {a: d for a, d in data.items() if d[1].nunique() == 2}
    X, y = data[TARGET]

    def save(name, frame):
        frame.to_csv(DEST / f"{name}.csv", index=False)
        print(f"\n== {name}\n{frame.to_string(index=False)}")

    save("METADATA_BY_PANEL", metadata(cfg))
    save("SHIFT_BY_PANEL", pd.DataFrame([panel_shift(a, *d) for a, d in case_control.items()]))
    classes_table, classes = class_table(X, y)
    save("SHIFT_BY_LIPID_CLASS", classes_table)
    other, y_other = data["AN005560"]
    assert (y_other.loc[y.index] == y).all()
    ffa = ffa_cross_method(X, other, y)
    save("FFA_CROSS_METHOD", ffa)
    species_effects, class_effects = effect_sizes(X, y, classes, cfg)
    species_effects.to_csv(DEST / "EFFECT_SIZES_SPECIES.csv", index=False)
    save("EFFECT_SIZES_CLASS_TOTALS", class_effects)
    figures(case_control, X, y, classes, class_effects, ffa)
    pd.DataFrame({"sample_id": X.index, "group": y.map({0: "control", 1: "T2DM"}).values,
                  "median_abundance": X.median(axis=1).values, "total_abundance": X.sum(axis=1).values,
                  "tag_total": X.loc[:, classes == "TAG"].sum(axis=1).values}).to_csv(
        DEST / "SAMPLE_LEVEL.csv", index=False)

    tag = X.columns[classes == "TAG"]
    ffa_a = X[[c for c in X.columns if ffa_key(c)]]
    ffa_b = other[[c for c in other.columns if ffa_key(c)]].loc[X.index]
    variants = [
        ("all 829 features (reference)", X, True),
        ("one number per sample: median abundance", X.median(axis=1).to_frame("median"), True),
        ("one number per sample: total abundance", X.sum(axis=1).to_frame("total"), True),
        ("within-sample ranks (removes any per-sample scaling)", X.rank(axis=1, pct=True), False),
        ("TAG only", X[tag], True),
        ("all classes except TAG", X.drop(columns=tag), True),
        ("FFA only, lipid method (AN005564)", ffa_a, True),
        ("FFA only, fatty-acid method (AN005560)", ffa_b, True),
    ] + [(f"class {c} only", X[X.columns[classes == c]], True)
         for c in classes_table.lipid_class[classes_table.n_species >= 5] if c != "TAG"]
    save("AUC_DECOMPOSITION", auc_table(variants, y, cfg))


if __name__ == "__main__":
    main()
