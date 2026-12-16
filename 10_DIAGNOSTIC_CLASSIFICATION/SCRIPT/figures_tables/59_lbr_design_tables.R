#!/usr/bin/env Rscript
# =============================================================================
# 59_lbr_design_tables.R -- the tables of the SECOND module x DMR design (LASSO + Boruta + RFE
# selectors), gathered in one folder, TABLE/6_modDMR_LBR/, apart from the tables of the
# default LASSO / random forest / SVM-RFE design. Nothing is refitted: every number is read from the
# selection tables of 09_FEATURE_SELECTION (scripts 10, 13, 14) and the runner outputs of
# 52_panel_eval.R (pipelines p11 = majority-vote panel, p12 = CpGs picked by all three selectors).
#
#   T1_selection_summary.csv          CpGs kept by each selector, per stratum (Boruta tentative shown)
#   T2_panel_cpgs_<stratum>.csv       every CpG picked by at least 2 selectors: gene, selector flags,
#                                     LASSO frequency, Boruta decision and importance, RFE importance
#   T3_auc_majority.csv / _consensus.csv   AUC (DeLong 95% CI; family-clustered bootstrap CI for E-MTAB-6988)
#                                     of the six algorithms in every evaluation set (long format)
#   T3w_auc_<panel>_<stratum>.csv     the same, one row per algorithm, one column per set (thesis layout)
#   T4_single_cpg_auc_<panel>.csv     fixed-direction single-CpG AUC in the training fold, hold-out fold, external cohorts
#   T5_comparison_with_default_design.csv   median (range) AUC over the six algorithms: LASSO/Boruta/RFE panel against the
#                                     LASSO/RF/SVM-RFE panel of the same kind (p11 vs p1 majority, p12 vs p10 consensus)
# Male has no consensus panel (male LASSO keeps no CpG), so there is no p12 male table.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
TB <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE")
OUT <- file.path(TB, "6_modDMR_LBR"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
STRATA <- c("female", "male", "pooled"); SXL <- c(female = "female", male = "male", pooled = "combined")
EVS <- c("Training (apparent)", "Nested CV", "Internal test", "GSE111942", "E-MTAB-6988")
ALG <- c(rf = "Random forest", svm = "SVM", xgboost = "XGBoost", ann = "ANN", knn = "k-NN", logreg = "Logistic regression")
rd <- function(f) if (file.exists(f)) fread(f) else NULL

## ---- T1: selection summary ------------------------------------------------------------------------------------------------
t1 <- rbindlist(lapply(STRATA, function(s) {
  x <- rd(fs_tab(sprintf("feature_selection_summary_%s_lbr_moduledmr.csv", s))); if (is.null(x)) return(NULL)
  b <- rd(fs_tab(sprintf("boruta_decision_%s_lbr_moduledmr.csv", s)))
  x[, stratum := SXL[[s]]]
  x[method == "Boruta", n_tentative := sum(b$decision == "Tentative")]
  x[, .(stratum, method, n_selected, n_tentative, n_input, n_train)]
}))
fwrite(t1, file.path(OUT, "T1_selection_summary.csv")); log(sprintf("T1: %d rows", nrow(t1)))

## ---- T2: panel CpGs -------------------------------------------------------------------------------------------------------------
for (s in STRATA) {
  v <- rd(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", s))); if (is.null(v)) next
  la <- rd(fs_tab(sprintf("lasso_selection_frequency_%s_lbr_moduledmr.csv", s)))[, .(cpg, lasso_frequency = freq)]
  bi <- rd(fs_tab(sprintf("boruta_importance_%s_lbr_moduledmr.csv", s)))[, .(cpg, boruta_decision = decision, boruta_median_importance = medianImp)]
  ri <- rd(fs_tab(sprintf("rfe_importance_%s_lbr_moduledmr.csv", s)))[, .(cpg, rfe_importance = importance)]
  x <- Reduce(function(a, b) merge(a, b, by = "cpg", all.x = TRUE), list(v[n_votes >= 2], la, bi, ri))
  setorder(x, -n_votes, -boruta_median_importance)
  x[, panel := ifelse(n_votes == 3, "all three (consensus)", "two of three (majority only)")]
  fwrite(x[, .(cpg, gene, panel, in_LASSO, in_Boruta, in_RFE, n_votes, lasso_frequency, boruta_decision, boruta_median_importance, rfe_importance)],
         file.path(OUT, sprintf("T2_panel_cpgs_%s.csv", SXL[[s]]))); log(sprintf("T2 %s: %d CpGs", s, nrow(x)))
}

## ---- T3 / T3w / T4: diagnostic AUCs -----------------------------------------------------------------------------------------------
PANELS <- c(majority = "p11", consensus = "p12")
for (pn in names(PANELS)) {
  pp <- PANELS[[pn]]
  auc <- rbindlist(lapply(STRATA, function(s) { x <- rd(file.path(TB, sprintf("diag_auc_%s_%s.csv", pp, s))); if (!is.null(x)) x[, stratum := SXL[[s]]]; x }), fill = TRUE)
  cpg <- rbindlist(lapply(STRATA, function(s) { x <- rd(file.path(TB, sprintf("diag_cpg_auc_%s_%s.csv", pp, s))); if (!is.null(x)) x[, stratum := SXL[[s]]]; x }), fill = TRUE)
  if (!nrow(auc)) { log(sprintf("no %s results yet", pp)); next }
  fwrite(auc[, .(stratum, algorithm, evaluation, n, n_RA, auc, lo, hi, boot_lo, boot_hi, apparent_full)], file.path(OUT, sprintf("T3_auc_%s.csv", pn)))
  for (s in unique(auc$stratum)) {
    a <- auc[stratum == s]
    w <- rbindlist(lapply(names(ALG), function(al) {
      r <- data.table(Algorithm = ALG[[al]])
      for (e in intersect(EVS, a$evaluation)) { z <- a[algorithm == al & evaluation == e]
        lo <- if (e == "E-MTAB-6988" && !is.na(z$boot_lo)) z$boot_lo else z$lo; hi <- if (e == "E-MTAB-6988" && !is.na(z$boot_hi)) z$boot_hi else z$hi
        r[[e]] <- sprintf("%.3f (%.3f-%.3f)", z$auc, lo, hi) }
      r }))
    fwrite(w, file.path(OUT, sprintf("T3w_auc_%s_%s.csv", pn, s)))
  }
  if (nrow(cpg)) fwrite(cpg[, .(stratum, cpg, direction, Training, `Internal test`, GSE111942, `E-MTAB-6988`)], file.path(OUT, sprintf("T4_single_cpg_auc_%s.csv", pn)))
  log(sprintf("T3/T4 %s: %d AUC rows, %d single-CpG rows", pn, nrow(auc), nrow(cpg)))
}

## ---- T5: comparison with the default (LASSO / RF / SVM-RFE) design -----------------------------------------------------------------
PAIRS <- list(list(kind = "majority (>= 2 of 3)", lbr = "p11", def = "p1"), list(kind = "all three", lbr = "p12", def = "p10"))
t5 <- rbindlist(lapply(PAIRS, function(pr) rbindlist(lapply(STRATA, function(s) {
  a <- rd(file.path(TB, sprintf("diag_auc_%s_%s.csv", pr$lbr, s))); b <- rd(file.path(TB, sprintf("diag_auc_%s_%s.csv", pr$def, s))); if (is.null(a) || is.null(b)) return(NULL)
  ev <- function(x) x[evaluation %in% EVS, .(median_auc = median(auc), min_auc = min(auc), max_auc = max(auc)), by = evaluation]
  m <- merge(ev(a), ev(b), by = "evaluation", suffixes = c("_LBR", "_default"))
  m[, `:=`(panel = pr$kind, stratum = SXL[[s]], n_cpgs_LBR = uniqueN(readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_%s.rds", pr$lbr, s)))$panel),
           n_cpgs_default = uniqueN(readRDS(file.path(ROOT, "data", "processed", sprintf("diag_pred_%s_%s.rds", pr$def, s)))$panel))]
  m[, delta_median := median_auc_LBR - median_auc_default]
  m }))), fill = TRUE)
if (nrow(t5)) { t5[, evaluation := factor(evaluation, levels = EVS)]; setorder(t5, panel, stratum, evaluation)
  fwrite(t5[, .(panel, stratum, evaluation, n_cpgs_LBR, median_auc_LBR, min_auc_LBR, max_auc_LBR, n_cpgs_default, median_auc_default, min_auc_default, max_auc_default, delta_median)],
         file.path(OUT, "T5_comparison_with_default_design.csv")) }
log(sprintf("T5: %d rows. DONE", nrow(t5)))
