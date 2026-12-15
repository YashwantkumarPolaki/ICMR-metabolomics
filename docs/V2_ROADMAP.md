# Version 2 roadmap: the six blocked requirements (2026-12-14)

A plan, not a result. **No dataset, biobank or collaborator named here has been approached, and availability,
access terms and suitability are unverified.** Sample sizes are planning floors to be replaced by a formal
calculation. No budget or duration is estimated: both depend on collaborations that do not yet exist.

## 0. Needed by all six (start here)

**Approvals and agreements**
- Institutional ethics committee approval and informed consent covering metabolomics, data linkage and future use
  (ICMR National Ethical Guidelines).
- Data use and material transfer agreements; Health Ministry's Screening Committee clearance where samples or
  support cross national borders; compliance with the Digital Personal Data Protection Act. Confirm current
  requirements with the ethics committee.

**People**
- Principal investigator; diabetologist, nephrologist, cardiologist; analytical chemist (mass spectrometry);
  biostatistician independent of model building; data manager; bioinformatician.

**Laboratory and compute**
- LC-MS/MS (triple quadrupole) for targeted work; high-resolution MS (Orbitrap or Q-TOF) for untargeted work,
  in-house or through a core facility.
- Isotope-labelled internal standards, calibration series, pooled QC samples, blanks, a reference material such as
  NIST SRM 1950 plasma; -80 °C storage with freeze-thaw logging.
- A workstation or server with 32 to 64 GB RAM (planning estimate; the current 15 GB machine repeatedly ran out).

**Minimum metadata for every sample** (its absence limited Version 1)
- Pseudonymous subject ID, visit and collection date; serum or plasma, anticoagulant, fasting state.
- Time to freezing, freeze-thaw count, storage duration; extraction batch, analytical batch, injection order,
  instrument, column; QC and blank injections; internal-standard responses; limits of quantification.
- Age, sex, BMI, diabetes type and duration, HbA1c, glucose, blood pressure, lipids, creatinine/eGFR, urine
  albumin-to-creatinine ratio, medications (including SGLT2 inhibitors, metformin, statins, RAS blockers),
  smoking, comorbidities.

**Design rules**
- Randomise injection order with cases and controls balanced across batches.
- Write the analysis plan, primary endpoint and success threshold before seeing outcomes; lock the model before
  external testing.
- Report to TRIPOD+AI; assess risk of bias with PROBAST+AI; diagnostic accuracy to STARD.

## Suggested order

| Phase | Items | Why first |
|---|---|---|
| A | 1 External validation; 6 Raw LC-MS processing | 1 tests whether anything in V1 is real; 6 may be achievable with public raw spectra and a larger computer |
| B | 3 Kidney cohort; 4 Clinical variables | one recruited cohort can serve both |
| C | 2 Early heart-disease detection; 5 Multimodal | need long follow-up and linked data |

---

## 1. External validation (V5)

| | |
|---|---|
| **Datasets** | An independent T2DM vs control serum cohort from a different site, with the same metabolites measured quantitatively. Candidates to search: Metabolomics Workbench, MetaboLights, a partner hospital biobank. An Indian cohort would test local applicability |
| **Metadata** | Shared minimum set; units and calibration per metabolite; diagnostic criteria; treatment status (newly diagnosed, untreated, to match ST003390) |
| **Laboratory** | Targeted LC-MS/MS matching the ST003390 panels, or a smaller locked subset; cross-calibration on shared reference samples |
| **Collaborations** | A second clinical site; a metabolomics core facility; the ST003390 authors (method details, run order) |
| **Validation work** | Lock model, features and threshold; apply once, no refitting; report AUC, calibration and confusion matrix with intervals; repeat without glucose and sugars; plan at least 100 cases and 100 controls (commonly cited floor) |
| **Start when** | Cohort access agreed and metabolite overlap confirmed |

## 2. Early detection of diabetic heart disease from blood (C4)

| | |
|---|---|
| **Datasets** | Prospective cohort: diabetic participants **without** cardiovascular disease at blood draw, followed for incident events or echocardiographic dysfunction. Candidates to check: large biobanks with stored samples or existing metabolomics, such as UK Biobank (NMR metabolomics, a different platform from LC-MS). MTBLS14087 (38 vs 38, raw spectra only) is cross-sectional and could at most support a pilot |
| **Metadata** | Shared minimum set; baseline ECG, echocardiography, NT-proBNP, troponin; prior cardiovascular history; adjudicated events with dates; a stated case definition (cardiomyopathy differs from coronary disease) |
| **Laboratory** | Baseline serum or plasma, targeted plus untargeted LC-MS; lipidomics |
| **Collaborations** | Cardiology department with imaging; cohort or biobank custodian; endpoint adjudication committee |
| **Validation work** | Time-to-event models; added value over established risk factors and biomarkers, not AUC alone; calibration; external replication; check whether the myocardial signals from V1 appear in blood at all (V1 found none that survived correction) |
| **Start when** | Follow-up outcomes are accessible; size the study from the expected event count |

## 3. Adequately powered diabetic kidney disease cohort (C5)

| | |
|---|---|
| **Datasets** | Longitudinal diabetic cohort with baseline samples and kidney outcomes; ideally at least 100 progression events, plus a second cohort. Candidates to check: an existing chronic kidney disease cohort study, or new multi-centre recruitment |
| **Metadata** | Shared minimum set; serial eGFR and UACR with dates; a fixed progression definition (for example a sustained eGFR decline of 40% or kidney failure); competing events |
| **Laboratory** | Plasma (to match M4) or serum, not mixed; urine where possible; lipidomics and targeted metabolites |
| **Collaborations** | Nephrology units; multi-centre network; biobank |
| **Validation work** | Compare against a clinical model (eGFR, UACR, age, diabetes duration, HbA1c); net benefit; external cohort; treat M4 (n=20, at chance) as providing no prior signal |
| **Start when** | Event count supports the planned number of predictors |

## 4. Clinical-variable machine learning (A4)

| | |
|---|---|
| **Datasets** | Per-subject clinical data linked to the metabolomics samples; asking the ST003390 authors is the shortest route, since biochemical results were recorded but not deposited |
| **Metadata** | Shared clinical set with units, measurement dates relative to sampling and missingness reasons |
| **Laboratory** | None new if linkage to existing samples succeeds; accredited clinical chemistry for new recruitment |
| **Collaborations** | Original study authors; hospital records team; data protection officer |
| **Validation work** | Clinical-only, metabolomics-only and combined models on identical folds; report the increment with intervals; exclude variables that define the diagnosis (glucose, HbA1c) from diagnostic comparisons |
| **Start when** | Linked, pseudonymised data with permission is in hand |

## 5. Multimodal fusion (A5)

| | |
|---|---|
| **Datasets** | The same subjects with two or more of: metabolomics, clinical variables, imaging-derived measures (echocardiography, kidney ultrasound, retinal images), genetics. Unrelated subjects from different datasets must never be combined |
| **Metadata** | Common subject ID and visit; time gaps between modalities; acquisition protocols |
| **Laboratory** | Imaging with standard protocols; MS facility; secure storage |
| **Collaborations** | Radiology/cardiology imaging; the cohort from items 2 or 3 |
| **Validation work** | Each modality alone versus fused, same subjects and folds; pre-state how missing modalities are handled; fusion is kept only if it adds value in external data. The V1 merge interface (`src/ingestion/generic.py`) is a starting point, tested only on artificial tables |
| **Start when** | Items 3 and 4 have produced a linked cohort |

## 6. Untargeted raw LC-MS processing (A6)

| | |
|---|---|
| **Datasets** | Public studies depositing raw spectra (MTBLS14087 is one candidate) or new in-house acquisitions, with QC and blank injections |
| **Metadata** | Instrument method, polarity, gradient, injection order, batch, QC and blank identity, vendor format |
| **Laboratory** | High-resolution LC-MS/MS; authentic standards to confirm identities; ProteoWizard conversion and XCMS, MZmine or MS-DIAL; more memory and disk |
| **Collaborations** | Mass spectrometry core facility; analytical chemist experienced in annotation |
| **Validation work** | Peak picking and alignment checked against spiked standards; blank and QC-variation filtering; drift correction; state identification confidence by Metabolomics Standards Initiative level; compare with any published processed values |
| **Start when** | Raw files are obtainable and a suitable computer is available |

---

## Gates: software, then science, then clinic

**S. Software complete** (per item)
- [ ] Code runs from documented commands on a clean environment
- [ ] Unit, integration and reproducibility tests pass
- [ ] Inputs, exclusions and versions recorded; earlier outputs preserved
- [ ] Limitations written down

**R. Scientifically validated** (per claim)
- [ ] Analysis plan registered before outcomes were seen
- [ ] Batch and run order recorded; QC criteria met; confounding checked
- [ ] Locked model tested once on an independent cohort, with calibration
- [ ] Key metabolites identity-confirmed and re-measured by a targeted assay
- [ ] Independent statistical review; peer review

**C. Clinically validated** (only after R)
- [ ] Intended use, population and decision threshold defined
- [ ] Prospective study in the intended setting; added benefit over current practice shown
- [ ] Analytical validation of the assay in an accredited laboratory
- [ ] Safety, equity and subgroup performance assessed
- [ ] Regulatory route confirmed (software as a medical device under India's Medical Device Rules, via CDSCO) and
      approval obtained

## Version 2 acceptance checklist

To **start**:
- [ ] Version 1 closed (`V1_CLOSURE.md`)
- [ ] Named investigator and analytical partner for each item pursued
- [ ] Ethics approval and data or sample agreements signed
- [ ] Sample size calculation and analysis plan approved
- [ ] Storage, compute and budget confirmed

To **accept** an item:
- [ ] Gate S passed
- [ ] Gate R passed, or the item reported as "implemented, not validated"
- [ ] Negative and null results reported alongside positive ones
- [ ] No clinical claim without gate C
