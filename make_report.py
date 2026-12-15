"""Rebuild FINAL_TECHNICAL_REPORT.md from the saved tables without refitting any model."""
import pandas as pd

from src.reporting import report
from src.utils import REPORTS, ROOT, TABLES, load_config, snapshot_reports


def read(name):
    f = TABLES / name
    try:
        return pd.read_csv(f)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def main():
    cfg = load_config()
    snapshot_reports()
    bio = read("BIOMARKER_RESULTS.csv")
    for col in ("previously_reported", "direction_agrees_with_literature"):
        bio[col] = bio[col].fillna("")
    report.final_report(REPORTS / "FINAL_TECHNICAL_REPORT.md", {
        "tables": {"comparison": read("MODEL_COMPARISON.csv"), "biomarkers": bio,
                   "sensitivity": read("SENSITIVITY_ANALYSES.csv"), "plsda": read("PLSDA_RESULTS.csv"),
                   "pathways": read("PATHWAY_ANALYSIS.csv"), "shap_stability": read("SHAP_STABILITY.csv"),
                   "lipid_classes": read("LIPID_CLASS_ENRICHMENT.csv")},
        "validation": pd.read_csv(REPORTS / "DATASET_VALIDATION_REPORT.csv"),
        "clean_dir": ROOT / "data" / "processed",
        "prior_candidates": (ROOT / "../MetaBol/ST003390_Biomarker_Analysis/ST003390_strong_candidates.csv").resolve(),
        "positive": cfg["positive_label"], "tables_dir": TABLES,
        "excluded": cfg.get("excluded_from_interpretation", {}), "checks": REPORTS / "RESULT_VALIDATION.csv",
        "investigations": TABLES.parent / "investigations"})


if __name__ == "__main__":
    main()
