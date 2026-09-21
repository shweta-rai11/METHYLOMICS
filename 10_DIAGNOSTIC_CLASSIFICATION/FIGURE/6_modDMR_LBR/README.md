# Design 2: module x DMR pool, LASSO + Boruta + RFE feature selection

Second design for the module x DMR pool (`07_MODULE_DMR_CONVERGENCE`: 864 female, 733 male CpGs, 1,527 unique for
the combined model). It differs from design 1 (`../1_LASSO_SVM_RF_selection`, `../2_modDMR_venn_ROC`,
LASSO + random forest + SVM-RFE) in the selectors only: LASSO + Boruta + RFE (`caret::rfe`, random-forest wrapper).
Everything downstream (six algorithms, nested CV, 30% hold-out, GSE111942, E-MTAB-6988) is the same runner
(`52_panel_eval.R`), so the two designs are comparable. Nothing of design 1 was changed or overwritten.

## Figures (this folder)

| Folder | Files | Made by |
|---|---|---|
| `1_selection/` | `Figure1_LBR_{FEMALE,MALE,COMBINED}_selection.png` | `58_lbr_selection_composites.R` |
| `2_venn_ROC/` | `Figure1_LBR_{FEMALE,MALE,COMBINED}.png`: CpGs picked by all three selectors (male: majority panel, none is picked by all three) | `53_diagnostic_composites.R 12` |
| `2_venn_ROC/` | `Figure1_LBR_majority_{FEMALE,MALE,COMBINED}.png`: majority-vote panel (>= 2 of 3) | `53_diagnostic_composites.R 11` |

Same canvas, grid and box sizes as design 1 (3000 x 2850 px, gap page edge to outermost box 204 px left and right).

## Tables

`10_DIAGNOSTIC_CLASSIFICATION/TABLE/6_modDMR_LBR/` (script `59_lbr_design_tables.R`): T1 selection summary,
T2 panel CpGs per stratum, T3 / T3w AUCs (long / thesis layout), T4 single-CpG AUCs, T5 comparison with design 1.
The raw runner outputs are `TABLE/diag_auc_p11_*`, `diag_auc_p12_*` (p11 = majority, p12 = all three) and
`09b_FEATURE_SELECTION_LASSO_BORUTA_RFE/TABLE/*_lbr_moduledmr.csv`.

## Run order (repository root, `export METH_ROOT="$PWD"`)

| Step | Script | Note |
|---|---|---|
| 1 | `09b_FEATURE_SELECTION_LASSO_BORUTA_RFE/SCRIPT/10_feature_selection_lbr_moduledmr.R` | female, male selection (about 45 min); already run |
| 2 | `09b_FEATURE_SELECTION_LASSO_BORUTA_RFE/SCRIPT/13_lbr_moduledmr_selector_diagnostics.R` | Boruta importance and RFE importance for the figures; refit is checked against step 1 |
| 3 | `09b_FEATURE_SELECTION_LASSO_BORUTA_RFE/SCRIPT/14_feature_selection_lbr_moduledmr_pooled.R` | combined selection (about 95 min, RFE dominates) |
| 4 | `bash 10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/models/52_run_all.sh p11:female p11:male p11:pooled p12:female p12:pooled` | diagnostic models (about 15-40 min each) |
| 5 | `58_lbr_selection_composites.R`, `53_diagnostic_composites.R 11 12`, `59_lbr_design_tables.R` | figures and tables |

Panels are defined in `UTILITIES/SCRIPT/panel_eval_helpers.R` (`p11`, `p12`).

## What to know before using these results

- **Selected CpGs.** Female 16 LASSO / 29 Boruta / 18 RFE, 17 by majority, 4 by all three. Male 0 / 13 / 733, 13 by majority,
  0 by all three. Combined 14 / 38 / 188, 40 by majority, 4 by all three.
- **Male RFE keeps all 733 CpGs.** Cross-validated accuracy rises with subset size, so the accuracy-optimal subset is the full
  pool; RFE therefore votes for every CpG and the male majority panel (13 CpGs) is simply the Boruta set. The male "majority vote" is
  not an independent agreement of two selectors.
- **RFE is scored on accuracy, not ROC.** `sel_rfe()` passes `metric = "ROC"`, but the `caretFuncs` summary returns only accuracy and
  kappa, and the optimum in the saved profiles is the accuracy maximum. The comment in `fs_functions.R` says ROC; the figures label the
  axis "CV accuracy". `fs_functions.R` was not changed, to keep this design identical to the LASSO/Boruta/RFE results already
  reported in the chapter.
- **LASSO is identical in both designs** (same matrix, folds, seeds; checked in scripts 13 and 14), so the LASSO panels reuse the
  `_moduledmr` curves.
- **Nested-CV AUCs are optimistic**: the panel was chosen on the training fold that sits inside the nested-CV set. The internal test and
  the two external cohorts are the unbiased numbers.
- **Result against design 1** (median AUC over six algorithms, T5): no consistent gain. Majority panels: nested CV female 0.784 vs 0.799,
  male 0.772 vs 0.798; internal test female 0.709 vs 0.736, male 0.611 vs 0.632. All three: female 4 CpGs, internal test 0.756 vs 0.674
  (11 CpGs), but GSE111942 0.42 (below 0.5). Combined all-three panel (4 CpGs): internal test 0.593, E-MTAB-6988 0.521.
- The single-CpG panel (b) shows every panel CpG except the combined majority panel (40 CpGs), where the top 20 by training AUC are drawn.

## FEMALE folder (added 2026-09-20): five panels compared

`FEMALE/` holds the female results for five panels of the module x DMR pool: LASSO only (p13, 16 CpGs), Boruta only (p14, 29),
RFE only (p15, 18), at least 2 of 3 (p11, 17) and all three (p12, 4). Files: `FEMALE_1_LASSO_only.png` ... `FEMALE_5_all3.png`
(Venn with the panel's regions dark, single-CpG AUC, external AUC, ROC in train, nested CV, test, GSE111942, E-MTAB-6988, AUC table),
`FEMALE_combined_5panels.png` (train / test / GSE / E-MTAB ROC of all five, 5 x 4 boxes) and `FEMALE_LBR_five_panels_AUC.xlsx`
(Summary, AUC_all, one sheet per panel, CpGs, Single_CpG_AUC, Notes). Scripts: `53_diagnostic_composites.R` (figures),
`60_lbr_female_five_panels_xlsx.R` (workbook), runs `52_run_all.sh p13:female p14:female p15:female`. Training AUC is apparent
(fitted and scored on the same 345 samples); test = 30% hold-out (n = 146); external = GSE111942 (n = 43) and E-MTAB-6988 (n = 130).

## MALE folder (added 2026-09-20): the same five panels for males

`MALE/` mirrors `FEMALE/`: `MALE_1_LASSO_only.png` ... `MALE_5_all3.png`, `MALE_combined_5panels.png` (train / test / GSE / E-MTAB ROC of all five panels,
5 x 4 boxes) and `MALE_LBR_five_panels_AUC.xlsx` (Summary, Selection, AUC_all, one sheet per panel, CpGs, Single_CpG_AUC, Notes). Scripts: `53_diagnostic_composites.R`
(figures), `61_lbr_male_five_panels_xlsx.R` (workbook), runs `52_run_all.sh p14:male p15:male` (p11 male already existed). Sample sizes: train 138, hold-out 58, nested CV 196,
external E-MTAB-6988 n = 24 (12 RA). GSE111942 has no male samples, so its box is empty in every figure.

| Panel | CpGs | Model |
|---|---|---|
| 1 LASSO only (p13) | 0 | none: highest LASSO frequency 0.20, threshold 0.5. Figure shows the empty panel and the reason |
| 2 Boruta only (p14) | 13 | fitted; identical CpGs and AUCs to panel 4 |
| 3 RFE only (p15) | 733 (the whole pool) | fitted; SVM degenerate (constant hold-out / external predictions, inverted Platt training probabilities), ANN tuned over 1 hidden unit only (nnet 1,000-weight limit); both flagged, SVM left out of the workbook medians |
| 4 at least 2 of 3 (p11) | 13 | fitted (the Boruta set) |
| 5 all three (p12) | 0 | none. "All" read as the all-three intersection, as in FEMALE; the union of the selectors equals panel 3 |
