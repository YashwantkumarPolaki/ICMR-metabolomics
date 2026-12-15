"""EXPLORATORY heart-tissue analysis of diabetic ischaemic cardiomyopathy: ST003274 (metabolites) and
ST003275 (lipids). A small tissue study of end-stage disease; it is NOT an early-detection or blood cohort."""
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from src.evaluation.nested_cv import loocv_fixed
from src.feature_selection.univariate import screen
from src.ingestion.mwtab import abundance_matrix, feature_metadata, read_mwtab, sample_metadata
from src.models.zoo import MODEL_NAMES
from src.preprocessing.clean import clean_matrix
from src.reporting import plots
from src.utils import FIGURES, PROCESSED, ROOT, TABLES, backup_existing, cached, get_logger, load_config, sha256

LABEL = "exploratory heart-tissue analysis"
SOURCE = ROOT / ".." / "External_Datasets" / "DCD" / "ST00327x"
ANALYSES = {"AN005360": "ST003274 metabolites", "AN005361": "ST003274 metabolites",
            "AN005362": "ST003275 lipids", "AN005363": "ST003275 lipids"}
# (case, control, what the comparison can and cannot show)
CONTRASTS = {
    "diabetes_within_ICM": ("ICM-DM", "ICM-No DM", "primary: diabetes among ischaemic cardiomyopathy hearts"),
    "diabetic_ICM_vs_donor": ("ICM-DM", "Donor", "secondary: confounds diabetes, heart failure and tissue source"),
}


def main():
    cfg, log = load_config(), get_logger()
    out, figs = TABLES / "dcd", FIGURES / "dcd"
    backup_existing(out, figs)
    data, groups, validation = {}, {}, []
    for aid, study in ANALYSES.items():
        path = SOURCE / f"{aid}.json"
        doc = read_mwtab(path)
        X = clean_matrix(abundance_matrix(doc))
        meta = sample_metadata(doc).set_index("sample_id").reindex(X.index)
        if meta.condition.isna().any():
            raise ValueError(f"{aid}: samples without a Condition label")
        d = PROCESSED / "DCD" / aid
        d.mkdir(parents=True, exist_ok=True)
        X.assign(condition=meta.condition, sex=meta.sex).to_csv(d / "clean_matrix.csv")
        feature_metadata(doc).to_csv(d / "feature_metadata.csv", index=False)
        data[aid], groups[aid] = X, meta
        validation.append({"analysis_id": aid, "study": study, "units": doc["MS_METABOLITE_DATA"].get("Units"),
                           "n_samples": len(X), "n_features": X.shape[1], "missing_cells": int(X.isna().sum().sum()),
                           "zero_cells": int((X == 0).sum().sum()), "sha256": sha256(path),
                           **{f"n_{k}": int(v) for k, v in meta.condition.value_counts().items()}})
    pd.DataFrame(validation).assign(analysis_label=LABEL).to_csv(out / "DCD_VALIDATION.csv", index=False)

    screens, sexes, models = [], [], []
    for contrast, (case, control, meaning) in CONTRASTS.items():
        for aid, X in data.items():
            meta = groups[aid]
            keep = meta.condition.isin([case, control])
            Xc, y = X[keep], (meta.condition[keep] == case).astype(int).values
            screens.append(screen(Xc, y).assign(analysis_id=aid, contrast=contrast, sex_subset="all"))
            male = (meta.sex[keep] == "M").values
            screens.append(screen(Xc[male], y[male]).assign(analysis_id=aid, contrast=contrast, sex_subset="male only"))
            for label, v in (("case", 1), ("control", 0)):
                s = meta.sex[keep][y == v]
                sexes.append({"analysis_id": aid, "contrast": contrast, "group": label, "male": int((s == "M").sum()),
                              "female": int((s == "F").sum())})
        # Models on the primary contrast only, per study, with features of its two analyses side by side
        if contrast != "diabetes_within_ICM":
            continue
        for study in sorted(set(ANALYSES.values())):
            aids = [a for a, s in ANALYSES.items() if s == study]
            common = data[aids[0]].index.intersection(data[aids[1]].index)
            X = pd.concat([data[a].loc[common].add_prefix(f"{a}__") for a in aids], axis=1)
            meta = groups[aids[0]].loc[common]
            keep = meta.condition.isin([case, control])
            X, y = X[keep], (meta.condition[keep] == case).astype(int).values
            for m in MODEL_NAMES:
                kind = "linear" if m in ("LogisticRegression", "LASSO", "SVM") else "ensemble"
                n_perm = cfg["m4_permutations"][kind]
                r = cached(f"dcd-{m}", (X, y, cfg["seed"], cfg["n_bootstrap"], n_perm),
                           lambda: loocv_fixed(m, X, y, cfg, n_permutations=n_perm))["metrics"]
                models.append({"dataset": study.split()[0], "contrast": contrast, "preprocessing": "log10", **r})
                log.info("DCD %s %s AUC %.3f p=%.3f", study, m, r["roc_auc"], r["permutation_p"])
        plots.pca_figure(
            {a: data[a][groups[a].condition.isin([case, control])].assign(
                phenotype=groups[a].condition[groups[a].condition.isin([case, control])]) for a in data},
            ANALYSES, figs / "DCD_PCA_diabetes_within_ICM.png", case, control)

    res = pd.concat(screens, ignore_index=True)
    res["q_bh"] = np.nan
    for _, idx in res.groupby(["contrast", "sex_subset"]).groups.items():
        res.loc[idx, "q_bh"] = multipletests(res.loc[idx, "p_value"], method="fdr_bh")[1]
    res.assign(analysis_label=LABEL).to_csv(out / "DCD_DIFFERENTIAL.csv", index=False)
    pd.DataFrame(sexes).assign(analysis_label=LABEL).to_csv(out / "DCD_SEX_BALANCE.csv", index=False)
    pd.DataFrame(models).assign(analysis_label=LABEL).to_csv(out / "DCD_MODELS.csv", index=False)
    for (contrast, subset), g in res.groupby(["contrast", "sex_subset"]):
        log.info("DCD %s (%s): %d of %d features q<0.05", contrast, subset, (g.q_bh < 0.05).sum(), len(g))


if __name__ == "__main__":
    main()
