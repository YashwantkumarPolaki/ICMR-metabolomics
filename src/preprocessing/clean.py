"""Validation, cleaning and quality checks. Nothing is removed here; problems are flagged."""
import re

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from ..ingestion.mwtab import abundance_matrix, feature_metadata, sample_metadata

IS_PATTERN = re.compile(r"(^|[^A-Za-z])IS([^A-Za-z]|$)|internal standard|istd|[- ]d\d{1,2}\b|13C\d|15N\d")


def clean_matrix(raw):
    """Numeric coercion. Non-numeric, non-finite and negative cells become NaN and are counted."""
    num = raw.apply(pd.to_numeric, errors="coerce").astype(float)
    num = num.replace([np.inf, -np.inf], np.nan)
    num = num.mask(num < 0)
    return num


def robust_z(log_x):
    med = log_x.median()
    mad = (log_x - med).abs().median() * 1.4826
    return (log_x - med) / mad.replace(0, np.nan)


def log_transform(x):
    """log of positive values; zeros are offset by half the smallest positive value of the row's feature."""
    floor = x.where(x > 0).min() / 2
    return np.log10(x.where(x != 0, floor, axis=1))


def process(doc, positive, negative):
    """Return dict with raw, clean, sample/feature metadata, missingness and a validation summary."""
    raw, samples, feats = abundance_matrix(doc), sample_metadata(doc), feature_metadata(doc)
    clean = clean_matrix(raw)
    meta_ids = set(samples.sample_id)
    unmatched = [s for s in raw.index if s not in meta_ids]
    samples["has_data"] = samples.sample_id.isin(raw.index)
    matched = samples.set_index("sample_id").reindex(raw.index)

    z = robust_z(log_transform(clean))
    extreme = z.abs() > 5
    norm = pd.Series([re.sub(r"[^a-z0-9()]", "", c.lower()) for c in clean.columns], index=clean.columns)
    feats = feats.set_index("feature").reindex(clean.columns).rename_axis("feature").reset_index()
    feats["duplicate_name"] = norm.duplicated(keep=False).values
    feats["identical_values_to_another"] = clean.T.duplicated(keep=False).values
    feats["constant"] = (clean.nunique() <= 1).values
    feats["internal_standard_suspect"] = [bool(IS_PATTERN.search(c)) for c in clean.columns]
    feats["n_missing"] = clean.isna().sum().values
    feats["n_extreme_values_robust_z_gt5"] = extreme.sum().values

    samples = samples.set_index("sample_id")
    samples["n_missing_features"] = clean.isna().sum(axis=1)
    samples["fraction_features_extreme"] = extreme.mean(axis=1)
    samples["median_log10_abundance"] = log_transform(clean).median(axis=1)
    samples = samples.reset_index()

    missing = pd.DataFrame({"feature": clean.columns, "n_missing": clean.isna().sum().values,
                            "fraction_missing": clean.isna().mean().values})
    counts = matched.phenotype.value_counts()
    confound = np.nan
    if counts.get(positive, 0) and counts.get(negative, 0):
        med = samples.set_index("sample_id").loc[clean.index, "median_log10_abundance"]
        confound = roc_auc_score(matched.phenotype.eq(positive), med)

    summary = {
        "analysis_id": doc["METABOLOMICS WORKBENCH"]["ANALYSIS_ID"],
        "chromatography": doc["CHROMATOGRAPHY"].get("CHROMATOGRAPHY_TYPE", ""),
        "column": doc["CHROMATOGRAPHY"].get("COLUMN_NAME", ""),
        "sample_type": doc.get("COLLECTION", {}).get("SAMPLE_TYPE", ""),
        "units": doc["MS_METABOLITE_DATA"].get("Units", ""),
        "n_samples_metadata": len(meta_ids), "n_samples_with_data": len(raw),
        "n_positive_with_data": int(counts.get(positive, 0)), "n_negative_with_data": int(counts.get(negative, 0)),
        "n_features": raw.shape[1], "duplicate_sample_ids": int(samples.sample_id.duplicated().sum()),
        "duplicate_feature_names": int(feats.duplicate_name.sum()),
        "unmatched_data_samples": len(unmatched),
        "non_numeric_or_negative_cells": int(clean.isna().sum().sum() - raw.isna().sum().sum()),
        "missing_cells": int(clean.isna().sum().sum()), "zero_cells": int((clean == 0).sum().sum()),
        "constant_features": int(feats.constant.sum()),
        "internal_standard_suspects": int(feats.internal_standard_suspect.sum()),
        "samples_gt10pct_extreme": int((samples.fraction_features_extreme > 0.10).sum()),
        "sample_median_abundance_auc": confound,
    }
    warnings = []
    if unmatched:
        warnings.append("data columns without metadata")
    if len(raw) < len(meta_ids):
        warnings.append(f"only {len(raw)} of {len(meta_ids)} listed samples have data")
    if not (counts.get(positive, 0) and counts.get(negative, 0)):
        warnings.append("single phenotype: classification impossible")
    summary["status"] = "valid_with_warnings" if warnings else "valid"
    summary["warnings"] = "; ".join(warnings)
    labelled = clean.copy()
    labelled.insert(0, "phenotype", matched.phenotype.values)
    return {"raw": raw, "clean": labelled, "samples": samples, "features": feats,
            "missingness": missing, "summary": summary}
