#!/usr/bin/env Rscript
# =============================================================================
# 49_compare_svmrfe_vs_lbr_feature_selection.R -- head-to-head diagnostic-AUC
# comparison of the chapter's two feature-selection ensembles, for both
# Pipeline 1 (module x DMR pool) and Pipeline 2 (MR-filtered pool), both
# sexes:
#   * "SVM-RFE trio"  = LASSO + Random Forest + SVM-RFE  (01_feature_
#     selection.R / 06_feature_selection_moduledmr.R; diagnostic AUC from
#     23/25_nested_cv_diagnostic_{sex}.R and 37/38_..._moduledmr.R)
#   * "LBR trio"      = LASSO + Boruta + RFE, RFE = caret::rfe with a
#     Random-Forest wrapper, NOT SVM-RFE (09_feature_selection_lbr.R /
#     10_feature_selection_lbr_moduledmr.R; diagnostic AUC from 45/46_
#     nested_cv_diagnostic_{sex}_lbr.R and 47/48_..._lbr_moduledmr.R)
# Both trios are evaluated by the SAME six-algorithm nested-CV diagnostic
# procedure (diagnostic_eval_helpers.R), so any AUC difference reflects the
# feature-selection ensemble, not the classifier.
#
# ONE ASYMMETRY, inherited from the underlying scripts rather than
# introduced here: 25_nested_cv_diagnostic_female.R (Pipeline 2, SVM-RFE
# trio) tests only GSE111942, while every other female script here tests
# BOTH GSE111942 and E-MTAB-6988 (the "_with_external.csv" shape differs
# accordingly -- see read_ext_auc() below). The Pipeline 2 SVM-RFE-trio row
# for the E-MTAB-6988 cohort is therefore genuinely missing (NA), not
# computed and hidden; re-running 25 against E-MTAB-6988 as well is a
# separate, out-of-scope change to a pre-existing script.
#
# PURELY ADDITIVE / READ-ONLY relative to every script it reads from -- run
# after 23, 25, 37, 38, 45, 46, 47, 48.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FS_TAB <- file.path(ROOT, "09_FEATURE_SELECTION", "TABLE")

conditions <- data.table(
  sex      = c("male", "female", "male", "female", "male", "female", "male", "female"),
  pipeline = c("MR_filtered", "MR_filtered", "moduledmr", "moduledmr", "MR_filtered", "MR_filtered", "moduledmr", "moduledmr"),
  ensemble = c("SVMRFE_trio", "SVMRFE_trio", "SVMRFE_trio", "SVMRFE_trio", "LBR_trio", "LBR_trio", "LBR_trio", "LBR_trio"),
  summary_file = c("nested_cv_diagnostic_male_summary.csv", "nested_cv_diagnostic_female_summary.csv",
                    "nested_cv_diagnostic_male_moduledmr_summary.csv", "nested_cv_diagnostic_female_moduledmr_summary.csv",
                    "nested_cv_diagnostic_male_lbr_summary.csv", "nested_cv_diagnostic_female_lbr_summary.csv",
                    "nested_cv_diagnostic_male_lbr_moduledmr_summary.csv", "nested_cv_diagnostic_female_lbr_moduledmr_summary.csv"),
  ext_file = c("nested_cv_diagnostic_male_with_external.csv", "nested_cv_diagnostic_female_with_external.csv",
               "nested_cv_diagnostic_male_moduledmr_with_external.csv", "nested_cv_diagnostic_female_moduledmr_with_external.csv",
               "nested_cv_diagnostic_male_lbr_with_external.csv", "nested_cv_diagnostic_female_lbr_with_external.csv",
               "nested_cv_diagnostic_male_lbr_moduledmr_with_external.csv", "nested_cv_diagnostic_female_lbr_moduledmr_with_external.csv"),
  fs_summary_file = c("feature_selection_summary_male.csv", "feature_selection_summary_female.csv",
                       "feature_selection_summary_male_moduledmr.csv", "feature_selection_summary_female_moduledmr.csv",
                       "feature_selection_summary_male_lbr.csv", "feature_selection_summary_female_lbr.csv",
                       "feature_selection_summary_male_lbr_moduledmr.csv", "feature_selection_summary_female_lbr_moduledmr.csv"),
  default_ext_cohort = c("E-MTAB-6988", "GSE111942", "E-MTAB-6988", NA, "E-MTAB-6988", NA, "E-MTAB-6988", NA)
)

## ---- 1. internal nested-CV AUC, all 8 conditions x 6 algorithms -------------
internal <- rbindlist(lapply(seq_len(nrow(conditions)), function(i) {
  co <- conditions[i]
  f <- file.path(DIR$tab, co$summary_file)
  if (!file.exists(f)) { log(sprintf("MISSING (run the upstream script first): %s", f)); return(NULL) }
  dt <- fread(f)[, .(algorithm, nested_auc, nested_lo, nested_hi, apparent_auc, optimism)]
  dt[, `:=`(sex = co$sex, pipeline = co$pipeline, ensemble = co$ensemble)]
  dt
}))
setcolorder(internal, c("sex", "pipeline", "ensemble", "algorithm"))
fwrite(internal, file.path(DIR$tab, "feature_selection_ensemble_comparison_internal_auc.csv"))
log(sprintf("internal nested-CV AUC comparison: %d rows (%d conditions found / 8 expected)", nrow(internal), uniqueN(internal[, .(sex, pipeline, ensemble)])))

## ---- 2. external AUC, all 8 conditions -- cohort column normalised ----------
read_ext_auc <- function(path, default_cohort) {
  dt <- fread(path)
  if (!"cohort" %in% names(dt)) dt[, cohort := default_cohort]
  dt[, .(algorithm, cohort, external_auc)]
}
external <- rbindlist(lapply(seq_len(nrow(conditions)), function(i) {
  co <- conditions[i]
  f <- file.path(DIR$tab, co$ext_file)
  if (!file.exists(f)) { log(sprintf("MISSING (run the upstream script first): %s", f)); return(NULL) }
  dt <- read_ext_auc(f, co$default_ext_cohort)
  dt[, `:=`(sex = co$sex, pipeline = co$pipeline, ensemble = co$ensemble)]
  dt
}))
setcolorder(external, c("sex", "pipeline", "ensemble", "cohort", "algorithm"))
fwrite(external, file.path(DIR$tab, "feature_selection_ensemble_comparison_external_auc.csv"))
log(sprintf("external AUC comparison: %d rows", nrow(external)))

## ---- 3. panel composition: size per selector, majority panel size -----------
## fill=TRUE: 06_feature_selection_moduledmr.R's summary (SVM-RFE trio, both
## moduledmr conditions) has no "tuned" column, unlike every other summary
## file here (01_feature_selection.R and both new LBR scripts) -- a genuine
## pre-existing schema difference between the two ensembles' original
## scripts, not something to paper over by adding a column upstream.
panels <- rbindlist(lapply(seq_len(nrow(conditions)), function(i) {
  co <- conditions[i]
  f <- file.path(FS_TAB, co$fs_summary_file)
  if (!file.exists(f)) { log(sprintf("MISSING (run the upstream script first): %s", f)); return(NULL) }
  dt <- fread(f)
  dt[, `:=`(sex = co$sex, pipeline = co$pipeline, ensemble = co$ensemble)]
  dt
}), fill = TRUE)
setcolorder(panels, c("sex", "pipeline", "ensemble", "method", "n_selected"))
fwrite(panels, file.path(DIR$tab, "feature_selection_ensemble_comparison_panels.csv"))
log(sprintf("panel composition comparison: %d rows", nrow(panels)))

## ---- 4. wide side-by-side table: SVM-RFE trio vs LBR trio, internal AUC -----
wide <- dcast(internal, sex + pipeline + algorithm ~ ensemble, value.var = "nested_auc")
if (all(c("SVMRFE_trio", "LBR_trio") %in% names(wide))) wide[, delta_LBR_minus_SVMRFE := LBR_trio - SVMRFE_trio]
setorder(wide, sex, pipeline, algorithm)
fwrite(wide, file.path(DIR$tab, "feature_selection_ensemble_comparison_internal_auc_wide.csv"))
print(wide)

## ---- 5. figure: internal nested AUC by algorithm, faceted by sex x pipeline,-
## coloured by ensemble ---------------------------------------------------------
if (nrow(internal) > 0) {
  internal[, ensemble_label := factor(ensemble, levels = c("SVMRFE_trio", "LBR_trio"),
                                       labels = c("LASSO + RF + SVM-RFE", "LASSO + Boruta + RFE"))]
  internal[, pipeline_label := factor(pipeline, levels = c("MR_filtered", "moduledmr"),
                                       labels = c("Pipeline 2 (MR-filtered)", "Pipeline 1 (module x DMR)"))]
  p <- ggplot(internal, aes(x = algorithm, y = nested_auc, fill = ensemble_label)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_errorbar(aes(ymin = nested_lo, ymax = nested_hi), position = position_dodge(width = 0.75), width = 0.2) +
    facet_grid(sex ~ pipeline_label) +
    scale_fill_manual(values = c("LASSO + RF + SVM-RFE" = "#0072B2", "LASSO + Boruta + RFE" = "#D55E00")) +
    labs(x = NULL, y = "Nested-CV internal AUC (95% CI)", fill = "Feature-selection ensemble") +
    coord_cartesian(ylim = c(0, 1)) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(file.path(DIR$fig, "feature_selection_ensemble_comparison_internal_auc.png"), p,
         width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  log("saved comparison figure: feature_selection_ensemble_comparison_internal_auc.png")
}
log("DONE")
