# ST003390 dataset metadata

Generated 2026-12-14 from the deposited mwTab files.

**Title:** In-depth profiling of biosignatures for Type 2 diabetes mellitus cohort utilizing an integrated targeted LC-MS platform

**Source:** The First Affiliated Hospital of Dalian Medical University

**Sample type:** Blood (serum). This is serum; ST000816 (M4) is plasma.

**Platform:** targeted LC-MS (scheduled MRM, triple quadrupole).

**Licence:** CC BY-NC-ND 4.0 (Workbench study summary). Non-commercial use; check the terms before redistributing the derived matrices.

**Cohort description (deposited):** We totally recruited 200 individuals as healthy controls, and 100 patients of newly diagnosed Type 2 diabetes mellitus (T2DM). All the subjects were enrolled at the physical examination center and Department of Endocrinology and Metabolism in The First Affiliated Hospital of Dalian Medical University from July 2022 to November 2022. The primary T2DM patients were pathologically diagnosed by standards of medical care in diabetes revised by The American Diabetes Association (2021 edition). The protocol has received approval from the institutional research ethics committee of The First Affiliated Hospital of Dalian Medical University (approval no. PJ-KS-KY-2022-325), and written informed consents were obtained from all the participants. For each subject, the general medical and biochemical examination parameter were recorded.

## Study-level subject information

- SUBJECT_TYPE: Human
- SUBJECT_SPECIES: Homo sapiens
- TAXONOMY_ID: 9606
- AGE_OR_AGE_RANGE: 20-74
- WEIGHT_OR_WEIGHT_RANGE: 41.1-128.9kg
- HEIGHT_OR_HEIGHT_RANGE: 145-196.5cm
- GENDER: Male and female
- HUMAN_ETHNICITY: Yellow race
- HUMAN_TRIAL_TYPE: No-intervention
- HUMAN_LIFESTYLE_FACTORS: N/A
- HUMAN_MEDICATIONS: No-medication
- HUMAN_PRESCRIPTION_OTC: No-prescription
- HUMAN_SMOKING_STATUS: N/A
- HUMAN_ALCOHOL_DRUG_USE: N/A
- HUMAN_NUTRITION: Gneral nutrition
- HUMAN_INCLUSION_CRITERIA: Inclusion criteria for T2DM patients: (1) they were initially diagnosed with diabetes without known history of this disease, (2) they perform with no prior history of diabetes medication for more than three months. The criteria for the healthy control group were: (1) age between 20 and 70 years, (2) they have not been diagnosed with acute or chronic cardiovascular and cerebrovascular diseases; (3) they have not been diagnosed with tumors, (4) they agree to participate in the study.
- HUMAN_EXCLUSION_CRITERIA: Exclusion criteria: (1) they have been previously diagnosed with metabolic syndrome and hyperlipidemia; (2) prior or combined with tumor; (3) they could not tolerate blood collection for severe hemorrhagic disease; (4) onset of other diseases such as cardiovascular or cerebrovascular diseases; (5) they refuse to participate in the study or request the withdrawal of informed consent.

## Per-sample information
Only sample source and phenotype are deposited per sample. Age, sex, BMI, HbA1c, fasting glucose, lipids, blood pressure, medication and run order are **not** available per sample, although the study says biochemical parameters were recorded.

## Analyses

| analysis_id | column | units | n_features | n_samples_with_data | n_positive_with_data | n_negative_with_data |
|---|---|---|---|---|---|---|
| AN005559 | Waters ACQUITY UPLC BEH Amide (100 x 2.1mm,1.7um) | ng/ml | 103 | 300 | 100 | 200 |
| AN005560 | Thermo Hypersil GOLD aQ (100 x 2.1mm,1.9um) | ng/mL | 98 | 300 | 100 | 200 |
| AN005561 | Waters ACQUITY UPLC HSS C18 (100 x 2.1mm,1.8um) | ng/mL | 71 | 300 | 100 | 200 |
| AN005562 | ACE Excel 2 C18-PFP (100 x 2.1mm,2um) | ng/mL | 76 | 100 | 100 | 0 |
| AN005563 | ACE Excel 2 C18-PFP (100 x 2.1mm,2um) | ng/mL | 166 | 100 | 100 | 0 |
| AN005564 | Waters ACQUITY UPLC HSS C18 (100 x 2.1mm,1.8um) | uM | 829 | 300 | 100 | 200 |

## Discrepancies found
- AN005562 and AN005563 list 300 samples but contain data for the 100 T2DM samples only. The Workbench text export is the same, so the controls were not deposited.
- AN005564: the JSON gives the column as HSS C18, the mwTab text export as HSS T3.
- The units listed by the REST study/analysis summary for AN005563 and AN005564 disagree with the units inside the files (file units are used here).
- The deposited inclusion criteria give controls as aged 20-70; the study-level age range is 20-74.
