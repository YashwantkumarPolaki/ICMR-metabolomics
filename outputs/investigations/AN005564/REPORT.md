# AN005564 (lipid panel): technical-confounding investigation

2026-12-14. Diagnostic analyses only; no primary result, feature set or measurement was changed.
Scripts: `investigate_an005564.py`, `investigate_an005564_blocks.py`.

## Verdict
**Unresolved. AN005564 is excluded from biological interpretation.** Its classification results remain in the model
tables as computed, but must be read with this qualification. No confirmed cause was established, and no batch effect
is claimed.

## Observed (in the deposited data and metadata)

### 1. The triglyceride difference
- Median per-species log2 ratio (T2DM/control) over 407 TAG species: -5.01 (about 32-fold lower).
- Ratio of the per-sample TAG **totals** is smaller: log2 -1.55 (95% CI -2.02 to -1.10), about 3-fold.
  "30-fold" describes the typical species, not the total triglyceride signal.
- 65% of TAG values in T2DM lie within 3-fold of the smallest value reported for that species, against 4% in controls.
- Not every class moves the same way: PA, FFA and SM totals are higher in T2DM; CE, PC, ceramide classes and TAG are
  lower. A single dilution factor therefore does not describe the difference.

### 2. Two T2DM populations (noticed in the plots, post hoc)
- 87 of 100 T2DM samples have a panel median far below controls (subset median 0.057 vs 0.342 uM).
- 13 are at control level (0.323 uM). Their sample numbers are all between 97 and 126; the low group spans 1-111.
- In AN005559, AN005560 and AN005561 the same two subsets have broadly similar median abundance.

### 3. Disagreement between two methods on the same molecules and samples
- 24 free fatty acids were measured by both AN005564 and AN005560.
- The direction of the group difference agrees for 10 and disagrees for 14.
- Examples (log2 T2DM/control, AN005564 vs AN005560): FFA 24:0 9.00 vs -0.63; FFA 15:0 4.36 vs -0.07;
  FFA 12:0 4.01 vs -1.14.
- Per-sample correlation between the methods, within a group, is weak or negative (Spearman -0.43 to 0.55).

### 4. Gaps and inconsistencies in the record
| Item | AN005559-61 | AN005564 |
|---|---|---|
| Units | ng/mL | uM |
| Ten-level calibration described | yes | not described (comment field is "-") |
| Isotope-labelled internal-standard correction | described | not described in the analysis record (project summary says it applies to all methods) |
| Run order, batch design, QC samples | not deposited | not deposited |

Within the AN005564 record: the solvent fields say ammonium formate but the chromatography summary says ammonium
acetate; the instrument name is "new"; the column is HSS C18 in the JSON and HSS T3 in the text export.

### 5. Contribution to classification performance
Logistic regression, fixed C=1, 5x5 cross-validation, subject-bootstrap intervals. Full table: `AUC_DECOMPOSITION.csv`.

| Variant | AUC (95% CI) | Change from all features (95% CI) |
|---|---|---|
| All 829 features | 1.000 (0.999 to 1.000) | reference |
| One number per sample (median abundance) | 0.942 (0.908 to 0.972) | -0.058 (-0.092 to -0.028) |
| Within-sample ranks | 1.000 (0.999 to 1.000) | 0.000 (-0.000 to 0.000) |
| Triglycerides excluded | 1.000 (0.998 to 1.000) | -0.000 (-0.001 to 0.000) |
| Triglycerides only | 0.999 (0.996 to 1.000) | -0.001 (-0.003 to 0.000) |

- **Neither the rank transform nor excluding triglycerides changes performance.** The separation does not depend on
  per-sample scaling or on triglycerides; many lipid classes carry it on their own (for example 5 LCER species: 0.991).
- A single number with no lipid identity already reaches 0.94.
- AN005564 does not feed the other analyses' models, which were fitted separately (best AUC 0.985 to 0.999).

## Possible explanations (not testable with what is deposited)
- Cases and controls, or part of the cases, processed or acquired under different conditions.
- A quantification or calibration problem in the lipid method, with many low signals in most T2DM samples.
- A real difference between earlier and later enrolled patients, such as treatment before sampling. No per-sample
  clinical data exist to check this.

## Confirmed causes
None.

## What this does not establish about the other panels
AN005559-61 show no comparable global shift (AN005561 has a moderate one: sample-median AUC 0.75). That does not
clear them: without run order or batch records, confounding of group with processing cannot be excluded for any
panel. The fatty-acid panel alone separates the groups at AUC 0.99, which is itself unusually high.

## To resolve it, ask the study authors for
Injection order and batch of every sample; QC and blank injections; calibration curves and internal-standard responses
for the lipid method; limits of quantification and how values below them were filled; sampling and storage dates;
per-sample treatment status.

The published data descriptor (doi:10.1038/s41597-025-04652-2) could not be read by automated tools, so what it says
about any of these points is not covered here.

## Limits of these diagnostics
The bootstrap intervals reflect which subjects were sampled, not technical error. The two-population split and the
cut used to describe it were chosen after looking at the data.
