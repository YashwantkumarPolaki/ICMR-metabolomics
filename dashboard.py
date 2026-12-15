"""Research dashboard over the saved outputs. It recomputes nothing.

streamlit run dashboard.py
"""
import io

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st
from matplotlib.backends.backend_pdf import PdfPages

from src.utils import FIGURES, PROCESSED, REPORTS, TABLES, load_config

EXCLUDED = load_config().get("excluded_from_interpretation", {})

SECTIONS = ["Overview", "Data quality", "Metabolite analysis", "Machine learning", "Explainable AI",
            "Exploratory heart tissue", "Research reports"]


@st.cache_data(show_spinner=False)
def read(path):
    try:
        return pd.read_csv(path)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def table(df, name, **kw):
    if df.empty:
        st.info(f"{name}: not generated yet.")
        return
    st.dataframe(df, width="stretch", hide_index=True, **kw)
    st.download_button(f"Download {name} (CSV)", df.to_csv(index=False), f"{name}.csv", "text/csv", key=name)


def exclusion_warning():
    for aid, why in EXCLUDED.items():
        st.warning(f"{aid} is excluded from biological interpretation: {why} Its numbers are shown only as a "
                   "technical record.")


def figure(name, caption=""):
    f = FIGURES / name
    if f.is_file():
        st.image(str(f), caption=caption or name, width="stretch")
    else:
        st.info(f"{name}: not generated.")


def pdf_summary():
    """One PDF with the headline tables."""
    pages = [("Dataset validation (ST003390)", read(REPORTS / "DATASET_VALIDATION_REPORT.csv"),
              ["analysis_id", "n_samples_with_data", "n_features", "status"]),
             ("Model comparison", read(TABLES / "MODEL_COMPARISON.csv"),
              ["dataset", "analysis_id", "model", "roc_auc", "auc_ci_low", "auc_ci_high"]),
             ("Exploratory heart-tissue models (diabetic cardiomyopathy)", read(TABLES / "dcd" / "DCD_MODELS.csv"),
              ["dataset", "model", "roc_auc", "auc_ci_low", "auc_ci_high", "permutation_p"])]
    buf = io.BytesIO()
    with PdfPages(buf) as pdf:
        for title, df, cols in pages:
            if df.empty:
                continue
            df = df[cols].round(3)
            for start in range(0, len(df), 34):
                fig, ax = plt.subplots(figsize=(11.7, 8.3))
                ax.axis("off")
                ax.set_title(f"{title}\nResearch use only: internal validation, not for diagnosis", fontsize=11)
                chunk = df.iloc[start:start + 34]
                t = ax.table(cellText=chunk.astype(str).values, colLabels=cols, loc="upper center")
                t.auto_set_font_size(False)
                t.set_fontsize(7)
                pdf.savefig(fig)
                plt.close(fig)
    return buf.getvalue()


def overview():
    v, dcd = read(REPORTS / "DATASET_VALIDATION_REPORT.csv"), read(TABLES / "dcd" / "DCD_VALIDATION.csv")
    st.subheader("Datasets")
    rows = [{"dataset": "ST003390", "matrix": "serum", "disease": "T2DM vs healthy", "samples": "300 (100 / 200)",
             "status": "analysed; internal validation only"},
            {"dataset": "ST000816", "matrix": "plasma", "disease": "DKD progression", "samples": "20 (10 / 10)",
             "status": "analysed; no signal above chance"},
            {"dataset": "ST003274 / ST003275", "matrix": "myocardium",
             "disease": "diabetic ischaemic cardiomyopathy", "samples": "14 vs 16 (primary)",
             "status": "analysed; small tissue study"},
            {"dataset": "MTBLS14087", "matrix": "serum", "disease": "T2DM with vs without ACS",
             "samples": "38 / 38", "status": "blocked: no per-sample abundance table deposited"}]
    table(pd.DataFrame(rows), "datasets")
    st.subheader("ST003390 analyses")
    table(v[["analysis_id", "n_samples_with_data", "n_features", "units", "status"]] if len(v) else v, "analyses")
    if len(dcd):
        st.subheader("Cardiomyopathy analyses")
        table(dcd, "dcd_analyses")


def quality():
    st.subheader("Validation and sample matching")
    table(read(REPORTS / "DATASET_VALIDATION_REPORT.csv"), "validation")
    table(read(REPORTS / "DATASET_DOWNLOAD_REPORT.csv"), "download")
    st.subheader("Batch assessment")
    st.warning("No batch, run-order or QC-sample field is deposited. Batch effects cannot be ruled out.")
    table(read(TABLES / "BATCH_ASSESSMENT.csv"), "batch")
    aids = sorted(p.name for p in PROCESSED.glob("AN*"))
    if aids:
        aid = st.selectbox("Analysis", aids, key="qc_aid")
        table(read(PROCESSED / aid / "missingness.csv"), f"missingness_{aid}")
        table(read(PROCESSED / aid / "feature_metadata.csv"), f"features_{aid}")


def metabolites():
    bio = read(TABLES / "BIOMARKER_RESULTS.csv")
    st.subheader("Differential metabolites (T2DM vs healthy)")
    st.caption("Association only. Significance is not causation, and nothing here is independently validated.")
    exclusion_warning()
    if len(bio):
        bio = bio.assign(interpretation=["excluded: technical confound" if a in EXCLUDED else "exploratory"
                                         for a in bio.analysis_id])
        c1, c2, c3 = st.columns(3)
        aid = c1.selectbox("Analysis", ["all"] + sorted(bio.analysis_id.unique()), key="bio_aid")
        q = c2.number_input("Maximum q (BH)", 0.0, 1.0, 0.05, format="%.4f")
        effect = c3.slider("Minimum |rank-biserial|", 0.0, 1.0, 0.3)
        sel = bio[(bio.q_bh_all <= q) & (bio.rank_biserial.abs() >= effect)]
        if aid != "all":
            sel = sel[sel.analysis_id == aid]
        st.write(f"{len(sel)} of {len(bio)} features")
        table(sel.sort_values("q_bh_all"), "differential")
    else:
        table(bio, "differential")
    st.subheader("Pathway and lipid class enrichment")
    table(read(TABLES / "PATHWAY_ANALYSIS.csv"), "pathways")
    table(read(TABLES / "LIPID_CLASS_ENRICHMENT.csv"), "lipid_classes")
    st.subheader("PCA and correlation")
    figure("PCA_OVERVIEW.png")
    figure("PCA_EXPLAINED_VARIANCE.png")
    figure("CORRELATION_HEATMAPS.png")
    pairs = sorted(TABLES.glob("CORRELATED_PAIRS_*.csv"))
    if pairs:
        f = st.selectbox("Highly correlated pairs", pairs, format_func=lambda p: p.stem, key="pairs")
        table(read(f), f.stem)


def models():
    st.subheader("Model comparison")
    st.warning("Cross-validated estimates from single studies. No external validation.")
    exclusion_warning()
    comp = read(TABLES / "MODEL_COMPARISON.csv")
    if len(comp):
        ds = st.selectbox("Dataset", sorted(comp.dataset.unique()), index=len(comp.dataset.unique()) - 1, key="ds")
        table(comp[comp.dataset == ds].dropna(axis=1, how="all"), f"models_{ds}")
    for name in ("ROC_CURVES.png", "CONFUSION_MATRICES.png", "CALIBRATION.png"):
        figure(name)
    for name in ("PERMUTATION_TESTS", "CALIBRATION", "SENSITIVITY_ANALYSES", "PLSDA_RESULTS"):
        st.subheader(name.replace("_", " ").title())
        table(read(TABLES / f"{name}.csv"), name.lower())


def explain():
    st.subheader("Global explanations (out-of-fold SHAP, XGBoost)")
    st.caption("Shows what the model used. Correlated features share credit; not biological causation.")
    exclusion_warning()
    figure("SHAP_SUMMARY.png")
    table(read(TABLES / "SHAP_STABILITY.csv"), "shap_stability")
    table(read(TABLES / "FEATURE_IMPORTANCE.csv"), "feature_importance")
    st.subheader("Individual prediction explanation")
    files = sorted(TABLES.glob("SHAP_VALUES_*.csv.gz"))
    if not files:
        st.info("No SHAP values saved.")
        return
    f = st.selectbox("Analysis", files, format_func=lambda p: p.name.split("_")[2].split(".")[0], key="shap_aid")
    values = read(f).set_index("sample_id")
    sample = st.selectbox("Sample", list(values.index), key="shap_sample")
    row = values.loc[sample]
    top = row[row.abs().nlargest(12).index][::-1]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.barh(top.index, top.values, color=["#D55E00" if v > 0 else "#0072B2" for v in top.values])
    ax.axvline(0, color="#444444", lw=0.8)
    ax.set_xlabel("SHAP value (positive pushes towards T2DM)")
    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)
    aid = f.name.split("_")[2].split(".")[0]
    pred = read(TABLES / "OOF_PREDICTIONS.csv")
    table(pred[(pred.sample_id == sample) & (pred.analysis_id == aid)], f"prediction_{aid}_{sample}")


def cardio():
    st.subheader("Exploratory heart-tissue analysis: diabetic ischaemic cardiomyopathy (ST003274 / ST003275)")
    st.warning("End-stage myocardial tissue, 14 vs 16 patients, strong sex imbalance. Not a blood test and not "
               "early detection. These are not blood-based diabetic cardiovascular biomarkers.")
    for name in ("DCD_SEX_BALANCE", "DCD_MODELS"):
        table(read(TABLES / "dcd" / f"{name}.csv"), name.lower())
    table(read(REPORTS / "DCD_RESULT_VALIDATION.csv"), "dcd_validation")
    res = read(TABLES / "dcd" / "DCD_DIFFERENTIAL.csv")
    if len(res):
        contrast = st.selectbox("Contrast", sorted(res.contrast.unique()), index=1, key="contrast")
        subset = st.radio("Samples", ["all", "male only"], horizontal=True, key="sex")
        table(res[(res.contrast == contrast) & (res.sex_subset == subset)].sort_values("p_value"), "dcd_differential")
    figure("dcd/DCD_PCA_diabetes_within_ICM.png",
           "Exploratory heart-tissue analysis: PCA, diabetic vs non-diabetic ischaemic cardiomyopathy")


def reports():
    st.subheader("Reports")
    for f in sorted(REPORTS.glob("*.md")) + sorted(REPORTS.glob("*.csv")):
        st.download_button(f.name, f.read_bytes(), f.name, key=f.name)
    st.subheader("PDF summary")
    st.download_button("Download summary (PDF)", pdf_summary(), "icmr_summary.pdf", "application/pdf", key="pdf")


def main():
    st.set_page_config(page_title="Diabetes metabolomics research dashboard", layout="wide")
    st.title("Diabetes metabolomics: research dashboard")
    st.error("Research prototype. Not a diagnostic or clinical decision system.")
    choice = st.sidebar.radio("Section", SECTIONS, key="section")
    dict(zip(SECTIONS, [overview, quality, metabolites, models, explain, cardio, reports]))[choice]()


main()
