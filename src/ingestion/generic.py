"""CSV ingestion and sample-level merging of modality tables (clinical, metabolomics, lipidomics, imaging
features). Architectural support only: no multimodal result exists because no dataset here has it."""
import pandas as pd


def load_table(path, id_column="sample_id", label_column=None):
    """Read a wide CSV (one row per sample). Returns (numeric features, labels or None)."""
    df = pd.read_csv(path)
    if id_column not in df.columns:
        raise ValueError(f"missing id column '{id_column}'")
    if df[id_column].isna().any() or df[id_column].duplicated().any():
        raise ValueError("sample ids must be present and unique")
    df = df.set_index(df[id_column].astype(str)).drop(columns=id_column)
    labels = None
    if label_column:
        if label_column not in df.columns:
            raise ValueError(f"missing label column '{label_column}'")
        labels = df.pop(label_column)
    bad = [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])]
    if bad:
        raise ValueError(f"non-numeric feature columns: {bad[:5]}")
    return df, labels


def merge_modalities(tables):
    """tables: {modality: features}. Keeps only samples present in every modality and reports the rest."""
    if not tables:
        raise ValueError("no modality tables")
    ids = None
    for t in tables.values():
        ids = t.index if ids is None else ids.intersection(t.index)
    if len(ids) == 0:
        raise ValueError("no sample is present in every modality")
    merged = pd.concat([t.loc[ids].add_prefix(f"{m}__") for m, t in tables.items()], axis=1)
    dropped = {m: sorted(set(t.index) - set(ids)) for m, t in tables.items()}
    return merged, dropped
