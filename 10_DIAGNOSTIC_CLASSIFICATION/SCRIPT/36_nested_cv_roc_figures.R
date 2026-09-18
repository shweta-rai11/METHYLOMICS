#!/usr/bin/env Rscript
# =============================================================================
# 36_nested_cv_roc_figures.R -- ROC figures for the nested-CV diagnostic
# results (23, 25, 34, 35), which saved only numeric AUC/CI tables and
# never produced the ROC-curve figures every earlier diagnostic script in
# this stage does (04/05, 16, 20, 21, 22: empirical step function, per-
# curve AUC in the legend, labelled random diagonal, fixed FIG canvas,
# no in-plot title). No refitting anywhere in this script -- every already
# -saved *_nestedcv_fullfit.rds model set is reused unchanged; this only
# re-derives ROC curves (not AUC values, which are already in the tables)
# from those existing predictions.
#
# Produces, all new filenames (nothing existing is overwritten):
#  - diagnostic_panel_roc_male_NESTEDCV.png            (original 5-CpG panel, E-MTAB-6988)
#  - diagnostic_panel_roc_female_NESTEDCV.png           (original 7-CpG panel, GSE111942 + E-MTAB-6988)
#  - diagnostic_panel_roc_male_DMP_NESTEDCV.png         (DMP-fed 88-CpG panel, E-MTAB-6988)
#  - diagnostic_panel_roc_female_DMP_NESTEDCV.png       (DMP-fed 95-CpG panel, GSE111942 + E-MTAB-6988)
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
mvals <- function(beta) { b <- pmin(pmax(beta, eps), 1 - eps); log2(b / (1 - b)) }
save_fig <- function(p, fname) {
  ggsave(file.path(DIR$fig, fname), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  log(sprintf("saved %s", fname))
}

## ============================================================================
## (1) DMP-fed MALE panel (88 CpGs) x E-MTAB-6988 -- headline external result
## ============================================================================
fits_m_dmp <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male_dmp_nestedcv_fullfit.rds"))
ev_m_dmp <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male_dmp.csv"))
panel_m_dmp <- ev_m_dmp[n_votes >= 2, cpg]
extfb_m <- readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
present_m <- intersect(panel_m_dmp, rownames(extfb_m$beta))
m_ext_m <- mvals(extfb_m$beta[present_m, , drop = FALSE])
X_ext_m <- as.data.frame(t(m_ext_m)); colnames(X_ext_m) <- present_m
for (mc in setdiff(panel_m_dmp, present_m)) X_ext_m[[mc]] <- 0
X_ext_m <- X_ext_m[, panel_m_dmp, drop = FALSE]
y_ext_m <- extfb_m$pheno$group
p_male_dmp <- make_roc_panel(fits_m_dmp, X_ext_m, y_ext_m,
  sprintf("Male DMP-fed panel (%d CpGs) ROC, nested-CV-refit, external test (E-MTAB-6988, n=%d)", length(panel_m_dmp), nrow(X_ext_m)))
save_fig(p_male_dmp + plot_layout(ncol = 1), "diagnostic_panel_roc_male_DMP_NESTEDCV.png")

## ============================================================================
## (2) DMP-fed FEMALE panel (95 CpGs) x GSE111942 + E-MTAB-6988 -- the 0.800-AUC result
## ============================================================================
fits_f_dmp <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female_dmp_nestedcv_fullfit.rds"))
ev_f_dmp <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female_dmp.csv"))
panel_f_dmp <- ev_f_dmp[n_votes >= 2, cpg]

gse <- readRDS(file.path(DIR$proc, "gse111942_external_fullbeta.rds"))
present_gse <- intersect(panel_f_dmp, rownames(gse$beta))
m_gse <- mvals(gse$beta[present_gse, , drop = FALSE])
X_gse <- as.data.frame(t(m_gse)); colnames(X_gse) <- present_gse
for (mc in setdiff(panel_f_dmp, present_gse)) X_gse[[mc]] <- 0
X_gse <- X_gse[, panel_f_dmp, drop = FALSE]
y_gse <- factor(gse$pheno$group, levels = c("Control", "RA"))
p_gse <- make_roc_panel(fits_f_dmp, X_gse, y_gse,
  sprintf("Female DMP-fed panel (%d CpGs) ROC, nested-CV-refit, external test (GSE111942, n=%d)", length(panel_f_dmp), nrow(X_gse)))

emtab <- readRDS(file.path(DIR$proc, "emtab6988_external_female_fullbeta.rds"))
present_emtab <- intersect(panel_f_dmp, rownames(emtab$beta))
m_emtab <- mvals(emtab$beta[present_emtab, , drop = FALSE])
X_emtab <- as.data.frame(t(m_emtab)); colnames(X_emtab) <- present_emtab
for (mc in setdiff(panel_f_dmp, present_emtab)) X_emtab[[mc]] <- 0
X_emtab <- X_emtab[, panel_f_dmp, drop = FALSE]
y_emtab <- emtab$pheno$group
p_emtab <- make_roc_panel(fits_f_dmp, X_emtab, y_emtab,
  sprintf("Female DMP-fed panel (%d CpGs) ROC, nested-CV-refit, external test (E-MTAB-6988, n=%d)", length(panel_f_dmp), nrow(X_emtab)))

save_fig(p_gse + p_emtab + plot_layout(ncol = 2, nrow = 1), "diagnostic_panel_roc_female_DMP_NESTEDCV.png")

## ============================================================================
## (3) ORIGINAL MR-fed panels, nested-CV-refit -- these also never got a figure
## ============================================================================
fits_m_orig <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male_nestedcv_fullfit.rds"))
ev_m_orig <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel_m_orig <- ev_m_orig[n_votes >= 2, cpg]
present_m_o <- intersect(panel_m_orig, rownames(extfb_m$beta))
m_ext_mo <- mvals(extfb_m$beta[present_m_o, , drop = FALSE])
X_ext_mo <- as.data.frame(t(m_ext_mo)); colnames(X_ext_mo) <- present_m_o
for (mc in setdiff(panel_m_orig, present_m_o)) X_ext_mo[[mc]] <- 0
X_ext_mo <- X_ext_mo[, panel_m_orig, drop = FALSE]
p_male_orig <- make_roc_panel(fits_m_orig, X_ext_mo, y_ext_m,
  sprintf("Male original panel (%d CpGs) ROC, nested-CV-refit, external test (E-MTAB-6988, n=%d)", length(panel_m_orig), nrow(X_ext_mo)))
save_fig(p_male_orig + plot_layout(ncol = 1), "diagnostic_panel_roc_male_NESTEDCV.png")

fits_f_orig <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female_nestedcv_fullfit.rds"))
ev_f_orig <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female.csv"))
panel_f_orig <- ev_f_orig[n_votes >= 2, cpg]
present_gse_o <- intersect(panel_f_orig, rownames(gse$beta))
m_gse_o <- mvals(gse$beta[present_gse_o, , drop = FALSE])
X_gse_o <- as.data.frame(t(m_gse_o)); colnames(X_gse_o) <- present_gse_o
for (mc in setdiff(panel_f_orig, present_gse_o)) X_gse_o[[mc]] <- 0
X_gse_o <- X_gse_o[, panel_f_orig, drop = FALSE]
p_gse_o <- make_roc_panel(fits_f_orig, X_gse_o, y_gse,
  sprintf("Female original panel (%d CpGs) ROC, nested-CV-refit, external test (GSE111942, n=%d)", length(panel_f_orig), nrow(X_gse_o)))

present_emtab_o <- intersect(panel_f_orig, rownames(emtab$beta))
m_emtab_o <- mvals(emtab$beta[present_emtab_o, , drop = FALSE])
X_emtab_o <- as.data.frame(t(m_emtab_o)); colnames(X_emtab_o) <- present_emtab_o
for (mc in setdiff(panel_f_orig, present_emtab_o)) X_emtab_o[[mc]] <- 0
X_emtab_o <- X_emtab_o[, panel_f_orig, drop = FALSE]
p_emtab_o <- make_roc_panel(fits_f_orig, X_emtab_o, y_emtab,
  sprintf("Female original panel (%d CpGs) ROC, nested-CV-refit, external test (E-MTAB-6988, n=%d)", length(panel_f_orig), nrow(X_emtab_o)))
save_fig(p_gse_o + p_emtab_o + plot_layout(ncol = 2, nrow = 1), "diagnostic_panel_roc_female_NESTEDCV.png")

## ============================================================================
## (4) DIRECT COMPARISON: original panel vs DMP-fed panel, best algorithm each,
## overlaid on one set of axes per cohort -- for comparison purposes, kept as
## its own new figure, nothing above is replaced.
## ============================================================================
make_comparison_panel <- function(fit_orig, X_orig, nm_orig, fit_dmp, X_dmp, nm_dmp, ys, n_orig_cpg, n_dmp_cpg, panel_title) {
  p_o <- predict_prob_panel(fit_orig, X_orig); r_o <- roc(ys, p_o, levels = c("Control", "RA"), direction = "<", quiet = TRUE); a_o <- as.numeric(auc(r_o))
  p_d <- predict_prob_panel(fit_dmp, X_dmp); r_d <- roc(ys, p_d, levels = c("Control", "RA"), direction = "<", quiet = TRUE); a_d <- as.numeric(auc(r_d))
  lab_o <- sprintf("Original panel, %d CpGs, %s (area = %.2f)", n_orig_cpg, alg_display[nm_orig], a_o)
  lab_d <- sprintf("DMP-fed panel, %d CpGs, %s (area = %.2f)", n_dmp_cpg, alg_display[nm_dmp], a_d)
  diag_label <- "Random (area = 0.50)"
  curve_dt <- rbind(
    data.table(fpr = 1 - r_o$specificities, tpr = r_o$sensitivities, curve = lab_o),
    data.table(fpr = 1 - r_d$specificities, tpr = r_d$sensitivities, curve = lab_d))
  curve_dt[, curve := factor(curve, levels = c(lab_o, lab_d))]
  col_map <- setNames(c("#7f4f24", "#1f77b4", "#d62728"), c(diag_label, lab_o, lab_d))
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 1.1) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label), aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(lab_o, lab_d, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7.5), legend.key.height = unit(0.4, "cm"), panel.grid.minor = element_blank())
}

# best algorithm per panel/cohort, read from the already-saved nested-CV
# external tables (external_auc, nested-CV-refit) -- not re-derived by eye
best_alg <- function(tab_path, cohort_filter = NULL) {
  d <- fread(tab_path)
  if (!is.null(cohort_filter)) d <- d[cohort == cohort_filter]
  d[which.max(external_auc), algorithm]
}
best_m_orig  <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_male_with_external.csv"))
best_m_dmp   <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_male_dmp_with_external.csv"))
best_f_gse_orig   <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_with_external.csv"))
best_f_emtab_orig <- fread(file.path(DIR$tab, "nestedcv_female_on_emtab6988_auc.csv"))[which.max(auc), algorithm]
best_f_gse_dmp    <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_dmp_with_external.csv"), "GSE111942")
best_f_emtab_dmp  <- best_alg(file.path(DIR$tab, "nested_cv_diagnostic_female_dmp_with_external.csv"), "E-MTAB-6988")

fits_f_orig_emtab <- fits_f_orig  # same fit object, just scored on E-MTAB-6988 data below
p_cmp_male <- make_comparison_panel(fits_m_orig[[best_m_orig]], X_ext_mo, best_m_orig, fits_m_dmp[[best_m_dmp]], X_ext_m, best_m_dmp,
  y_ext_m, length(panel_m_orig), length(panel_m_dmp), sprintf("Male: original vs DMP-fed panel, external test (E-MTAB-6988, n=%d)", nrow(X_ext_m)))
p_cmp_female_gse <- make_comparison_panel(fits_f_orig[[best_f_gse_orig]], X_gse_o, best_f_gse_orig, fits_f_dmp[[best_f_gse_dmp]], X_gse, best_f_gse_dmp,
  y_gse, length(panel_f_orig), length(panel_f_dmp), sprintf("Female: original vs DMP-fed panel, external test (GSE111942, n=%d)", nrow(X_gse)))
p_cmp_female_emtab <- make_comparison_panel(fits_f_orig_emtab[[best_f_emtab_orig]], X_emtab_o, best_f_emtab_orig, fits_f_dmp[[best_f_emtab_dmp]], X_emtab, best_f_emtab_dmp,
  y_emtab, length(panel_f_orig), length(panel_f_dmp), sprintf("Female: original vs DMP-fed panel, external test (E-MTAB-6988, n=%d)", nrow(X_emtab)))

save_fig(p_cmp_male + plot_layout(ncol = 1), "diagnostic_panel_roc_male_ORIGINAL_vs_DMP_COMPARISON.png")
save_fig(p_cmp_female_gse + p_cmp_female_emtab + plot_layout(ncol = 2, nrow = 1), "diagnostic_panel_roc_female_ORIGINAL_vs_DMP_COMPARISON.png")

log("DONE.")
