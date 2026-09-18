#!/usr/bin/env Rscript
# =============================================================================
# 39_moduledmr_roc_figures.R -- ROC figures for the module x DMR
# convergence-fed nested-CV diagnostic results (37 male, 38 female), plus a
# THREE-WAY comparison (original MR-fed vs DMP-fed vs module x DMR-fed
# panel, best algorithm each, overlaid) per external cohort -- the
# strongest evidence yet found in this chapter (female SVM on GSE111942,
# AUC 0.831, the highest of any panel/cohort combination tried). No
# refitting -- every already-saved *_nestedcv_fullfit.rds model set is
# reused unchanged.
#
# Produces, all new filenames (nothing existing overwritten):
#  - diagnostic_panel_roc_male_MODULEDMR_NESTEDCV.png
#  - diagnostic_panel_roc_female_MODULEDMR_NESTEDCV.png
#  - diagnostic_panel_roc_male_THREEWAY_COMPARISON.png
#  - diagnostic_panel_roc_female_THREEWAY_COMPARISON.png
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
eps <- 1e-6

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")
alg_colors  <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#e6ab02", "#17becf"), names(alg_display))
mvals <- function(beta) { b <- pmin(pmax(beta, eps), 1 - eps); log2(b / (1 - b)) }
save_fig <- function(p, fname) {
  ggsave(file.path(DIR$fig, fname), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  log(sprintf("saved %s", fname))
}
build_X <- function(betamat, panel) {
  present <- intersect(panel, rownames(betamat))
  m <- mvals(betamat[present, , drop = FALSE])
  X <- as.data.frame(t(m)); colnames(X) <- present
  for (mc in setdiff(panel, present)) X[[mc]] <- 0
  X[, panel, drop = FALSE]
}

make_roc_panel <- function(fits, Xs, ys, panel_title) {
  curve_dt <- rbindlist(lapply(names(fits), function(nm) {
    p <- predict_prob_panel(fits[[nm]], Xs)
    r <- tryCatch(roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    a <- as.numeric(auc(r))
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, curve = sprintf("%s (area = %.2f)", alg_display[nm], a), nm = nm)
  }))
  setorder(curve_dt, nm, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = nm][match(names(fits), nm), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(alg_colors[names(fits)], curve_levels); col_map[diag_label] <- "#7f4f24"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label), aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"), panel.grid.minor = element_blank())
}

make_threeway_panel <- function(fit1, X1, nm1, lab1, fit2, X2, nm2, lab2, fit3, X3, nm3, lab3, ys, panel_title) {
  mk <- function(fit, X, nm, lab) {
    p <- predict_prob_panel(fit[[nm]], X); r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE); a <- as.numeric(auc(r))
    list(dt = data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, curve = sprintf("%s, %s (area = %.2f)", lab, alg_display[nm], a)), lab_full = sprintf("%s, %s (area = %.2f)", lab, alg_display[nm], a))
  }
  c1 <- mk(fit1, X1, nm1, lab1); c2 <- mk(fit2, X2, nm2, lab2); c3 <- mk(fit3, X3, nm3, lab3)
  curve_dt <- rbind(c1$dt, c2$dt, c3$dt)
  levels_ord <- c(c1$lab_full, c2$lab_full, c3$lab_full)
  curve_dt[, curve := factor(curve, levels = levels_ord)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(c("#7f7f7f", "#1f77b4", "#d62728"), levels_ord); col_map[diag_label] <- "#333333"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 1.1) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label), aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(levels_ord, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7.5), legend.key.height = unit(0.4, "cm"), panel.grid.minor = element_blank())
}
best_alg <- function(tab_path, cohort_filter = NULL) {
  d <- fread(tab_path)
  if (!is.null(cohort_filter)) d <- d[cohort == cohort_filter]
  d[which.max(external_auc), algorithm]
}

## ============================================================================
## (1) MALE module x DMR panel (54 CpGs) x E-MTAB-6988 -- full 6-algorithm panel
## ============================================================================
fits_m_md <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male_moduledmr_nestedcv_fullfit.rds"))
panel_m_md <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male_moduledmr.csv"))[n_votes >= 2, cpg]
extfb_m <- readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
X_ext_m_md <- build_X(extfb_m$beta, panel_m_md)
y_ext_m <- extfb_m$pheno$group
p_male_md <- make_roc_panel(fits_m_md, X_ext_m_md, y_ext_m,
  sprintf("Male module x DMR-fed panel (%d CpGs) ROC, nested-CV-refit, external test (E-MTAB-6988, n=%d)", length(panel_m_md), nrow(X_ext_m_md)))
save_fig(p_male_md + plot_layout(ncol = 1), "diagnostic_panel_roc_male_MODULEDMR_NESTEDCV.png")

## ============================================================================
## (2) FEMALE module x DMR panel (84 CpGs) x GSE111942 + E-MTAB-6988
## ============================================================================
fits_f_md <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female_moduledmr_nestedcv_fullfit.rds"))
panel_f_md <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female_moduledmr.csv"))[n_votes >= 2, cpg]
gse <- readRDS(file.path(DIR$proc, "gse111942_external_fullbeta.rds"))
emtab <- readRDS(file.path(DIR$proc, "emtab6988_external_female_fullbeta.rds"))
X_gse_md <- build_X(gse$beta, panel_f_md); y_gse <- factor(gse$pheno$group, levels = c("Control", "RA"))
X_emtab_md <- build_X(emtab$beta, panel_f_md); y_emtab <- emtab$pheno$group
p_gse_md <- make_roc_panel(fits_f_md, X_gse_md, y_gse,
  sprintf("Female module x DMR-fed panel (%d CpGs) ROC, nested-CV-refit, external test (GSE111942, n=%d)", length(panel_f_md), nrow(X_gse_md)))
p_emtab_md <- make_roc_panel(fits_f_md, X_emtab_md, y_emtab,
  sprintf("Female module x DMR-fed panel (%d CpGs) ROC, nested-CV-refit, external test (E-MTAB-6988, n=%d)", length(panel_f_md), nrow(X_emtab_md)))
save_fig(p_gse_md + p_emtab_md + plot_layout(ncol = 2, nrow = 1), "diagnostic_panel_roc_female_MODULEDMR_NESTEDCV.png")

## ============================================================================
## (3) THREE-WAY COMPARISON: original vs DMP-fed vs module x DMR-fed, best
## algorithm each, overlaid -- the headline comparison figure
## ============================================================================
fits_m_orig <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male_nestedcv_fullfit.rds"))
panel_m_orig <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))[n_votes >= 2, cpg]
fits_m_dmp <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male_dmp_nestedcv_fullfit.rds"))
panel_m_dmp <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male_dmp.csv"))[n_votes >= 2, cpg]
X_ext_m_orig <- build_X(extfb_m$beta, panel_m_orig)
X_ext_m_dmp  <- build_X(extfb_m$beta, panel_m_dmp)
best_m_orig <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_male_with_external.csv"))
best_m_dmp  <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_male_dmp_with_external.csv"))
best_m_md   <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_male_moduledmr_with_external.csv"))
p_cmp_male <- make_threeway_panel(
  fits_m_orig, X_ext_m_orig, best_m_orig, sprintf("Original (%d CpGs)", length(panel_m_orig)),
  fits_m_dmp,  X_ext_m_dmp,  best_m_dmp,  sprintf("DMP-fed (%d CpGs)", length(panel_m_dmp)),
  fits_m_md,   X_ext_m_md,   best_m_md,   sprintf("Module x DMR-fed (%d CpGs)", length(panel_m_md)),
  y_ext_m, sprintf("Male: three panel constructions, external test (E-MTAB-6988, n=%d)", nrow(X_ext_m_md)))
save_fig(p_cmp_male + plot_layout(ncol = 1), "diagnostic_panel_roc_male_THREEWAY_COMPARISON.png")

fits_f_orig <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female_nestedcv_fullfit.rds"))
panel_f_orig <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female.csv"))[n_votes >= 2, cpg]
fits_f_dmp <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female_dmp_nestedcv_fullfit.rds"))
panel_f_dmp <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female_dmp.csv"))[n_votes >= 2, cpg]
X_gse_orig <- build_X(gse$beta, panel_f_orig); X_gse_dmp <- build_X(gse$beta, panel_f_dmp)
X_emtab_orig <- build_X(emtab$beta, panel_f_orig); X_emtab_dmp <- build_X(emtab$beta, panel_f_dmp)
best_f_gse_orig <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_with_external.csv"))
best_f_gse_dmp  <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_dmp_with_external.csv"), "GSE111942")
best_f_gse_md   <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_moduledmr_with_external.csv"), "GSE111942")
best_f_emtab_orig <- fread(file.path(DIR$tab, "nestedcv_female_on_emtab6988_auc.csv"))[which.max(auc), algorithm]
best_f_emtab_dmp  <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_dmp_with_external.csv"), "E-MTAB-6988")
best_f_emtab_md   <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_moduledmr_with_external.csv"), "E-MTAB-6988")

p_cmp_female_gse <- make_threeway_panel(
  fits_f_orig, X_gse_orig, best_f_gse_orig, sprintf("Original (%d CpGs)", length(panel_f_orig)),
  fits_f_dmp,  X_gse_dmp,  best_f_gse_dmp,  sprintf("DMP-fed (%d CpGs)", length(panel_f_dmp)),
  fits_f_md,   X_gse_md,   best_f_gse_md,   sprintf("Module x DMR-fed (%d CpGs)", length(panel_f_md)),
  y_gse, sprintf("Female: three panel constructions, external test (GSE111942, n=%d)", nrow(X_gse_md)))
p_cmp_female_emtab <- make_threeway_panel(
  fits_f_orig, X_emtab_orig, best_f_emtab_orig, sprintf("Original (%d CpGs)", length(panel_f_orig)),
  fits_f_dmp,  X_emtab_dmp,  best_f_emtab_dmp,  sprintf("DMP-fed (%d CpGs)", length(panel_f_dmp)),
  fits_f_md,   X_emtab_md,   best_f_emtab_md,   sprintf("Module x DMR-fed (%d CpGs)", length(panel_f_md)),
  y_emtab, sprintf("Female: three panel constructions, external test (E-MTAB-6988, n=%d)", nrow(X_emtab_md)))
save_fig(p_cmp_female_gse + p_cmp_female_emtab + plot_layout(ncol = 2, nrow = 1), "diagnostic_panel_roc_female_THREEWAY_COMPARISON.png")

log("DONE.")
