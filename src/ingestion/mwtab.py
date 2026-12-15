"""Parse Metabolomics Workbench mwTab JSON into matrices and metadata."""
import json

import pandas as pd

REQUIRED_BLOCKS = ["METABOLOMICS WORKBENCH", "STUDY", "SUBJECT_SAMPLE_FACTORS", "MS_METABOLITE_DATA",
                   "CHROMATOGRAPHY", "MS"]


class MwTabError(ValueError):
    pass


def parse_mwtab(text):
    """Return the study dict. Rejects HTML pages, empty or truncated content."""
    if not text or not text.strip():
        raise MwTabError("empty file")
    if text.lstrip().startswith("<"):
        raise MwTabError("HTML page, not mwTab JSON")
    try:
        doc = json.loads(text)
    except json.JSONDecodeError as exc:
        raise MwTabError(f"invalid or truncated JSON: {exc}") from exc
    if isinstance(doc, list):  # the REST endpoint wraps the document in a one-element list
        if len(doc) != 1:
            raise MwTabError(f"expected one analysis, got {len(doc)}")
        doc = doc[0]
    missing = [b for b in REQUIRED_BLOCKS if b not in doc]
    if missing:
        raise MwTabError(f"missing mwTab blocks: {missing}")
    if not doc["MS_METABOLITE_DATA"].get("Data"):
        raise MwTabError("no metabolite data rows")
    return doc


def read_mwtab(path):
    with open(path, encoding="utf-8") as f:
        return parse_mwtab(f.read())


def sample_metadata(doc):
    rows = []
    for s in doc["SUBJECT_SAMPLE_FACTORS"]:
        row = {"sample_id": s["Sample ID"], "subject_id": s.get("Subject ID", "-")}
        row.update({k.lower().replace(" ", "_"): v for k, v in s.get("Factors", {}).items()})
        row.update({k: v for k, v in s.get("Additional sample data", {}).items()})
        rows.append(row)
    return pd.DataFrame(rows)


def abundance_matrix(doc):
    """Samples x features, values exactly as deposited (strings), plus non-numeric cells left untouched."""
    data = doc["MS_METABOLITE_DATA"]["Data"]
    names = [r["Metabolite"] for r in data]
    samples = []
    for r in data:
        samples += [k for k in r if k != "Metabolite" and k not in samples]
    return pd.DataFrame([[r.get(s) for r in data] for s in samples],
                        index=pd.Index(samples, name="sample_id"), columns=names)


def feature_metadata(doc):
    md = doc["MS_METABOLITE_DATA"]
    ann = pd.DataFrame(md.get("Metabolites", []))
    if ann.empty:
        ann = pd.DataFrame({"Metabolite": [r["Metabolite"] for r in md["Data"]]})
    ann = ann.rename(columns={"Metabolite": "feature", "metabolite_name": "feature"})
    ann = ann.loc[:, [c for c in ann.columns if c and ann[c].astype(str).str.strip().ne("").any()]]
    ann["units"] = md.get("Units", "")
    return ann
