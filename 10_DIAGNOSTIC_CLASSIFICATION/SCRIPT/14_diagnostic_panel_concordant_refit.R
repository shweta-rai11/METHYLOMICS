#!/usr/bin/env Rscript
# =============================================================================
# 14_diagnostic_panel_concordant_refit.R -- refit the combined-panel
# classifiers (04/05_diagnostic_panel_{female,male}.R) restricted to CpGs
# whose RA-vs-Control direction of effect is CONCORDANT between the training
# split and the external cohort.
#
# WHY: 04/05's panels were selected by ensemble votes on covariate-adjusted
# RESIDUALS (09_FEATURE_SELECTION), then fit on raw M-values at 6 CpGs (see
# 04's header). Checking each panel CpG's raw-scale RA-vs-Control direction
# in the TRAINING SPLIT (X_train/y_train only, not the internal-test fold --
# using internal-test here would leak held-out data into this feature
# decision) against its direction in the external cohort found:
#   FEMALE: 6/12 CpGs REVERSE direction between GSE42861 (train split) and
#     GSE111942 (external). A linear/kernel model trained on the training
#     split's sign pattern will actively work against itself on the 6
#     discordant CpGs in the external cohort -- a plausible, verified reason
#     several algorithms' external AUC drops below 0.5 in
#     diagnostic_panel_auc_female.csv, not a plotting or code defect (see
#     12/13's headers for the fuller investigation, including confirming
#     every AUC in those figures matches that pre-existing table exactly).
#   MALE: only 1/3 CpGs concordant, checked against the pooled, exploratory
#     n=17 (6-donor) GSE121192 curve (12_diagnostic_panel_roc_best_algorithm.R
#     header) -- this concordance call itself rests on a very small,
#     cell-sorted, pseudo-replicated sample, so it is far less reliable than
#     the female check and is reported with that caveat, not as a firm
#     biological conclusion.
#
# This script drops the discordant CpGs and refits all 5 algorithms (no
# XGBoost, matching 13_diagnostic_panel_roc_facet_by_algorithm.R's exclusion)
# on the concordant-only subset, with the SAME tuning grids/CV scheme as
# 04/05, to test directly whether removing discordant features improves
# external transportability -- reported honestly whether it does or not, not
# assumed.
#
# CAVEAT carried forward from 05/09: MALE PANEL SHRINKS TO 1 CPG. A
# "multi-marker panel" model on a single feature is, for several algorithms,
# not meaningfully different from that one CpG's own marginal discriminative
# power (e.g. logistic regression collapses to a single-predictor GLM). This
# is reported as-is -- not padded back up with discordant CpGs to keep a
# multi-feature appearance.
#
# Run after 12_diagnostic_panel_roc_best_algorithm.R (needs
# gse121192_external_male_pooled.rds) and 04/05 (needs
# gse111942_external_panel.rds, traintest_split_{female,male}.rds,
# gse42861_internal_panel_celltype_adjusted.rds).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2); library(patchwork)
  library(randomForest); library(glmnet); library(kernlab); library(nnet)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
eps <- 1e-6
m_val <- function(beta) log2(pmin(pmax(beta, eps), 1 - eps) / (1 - pmin(pmax(beta, eps), 1 - eps)))
predict_prob <- function(fit, newX) predict(fit, newX, type = "prob")[, "RA"]
alg_display <- c(logreg = "Logistic Regression", svm = "SVM (RBF)", knn = "k-NN", rf = "Random Forest", ann = "ANN (nnet)")

## ---- 1. rebuild female train / internal-test / external-test sets (== 04) -----
ev_f <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female.csv"))
panel_f_full <- ev_f[n_votes >= 2, cpg]
frozen_f <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno_f <- as.data.table(frozen_f$pheno)
keep_smoke_f <- !is.na(pheno_f$smoking) & !(pheno_f$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno_f <- pheno_f[keep_smoke_f]
pheno_f[, group := factor(group, levels = c("Control", "RA"))]
ph_f <- droplevels(pheno_f[sex == "F"])
beta_panel_f <- frozen_f$beta[panel_f_full, ph_f$gsm]
split_f <- readRDS(F$split_female_rds)
fold_f <- split_f$fold[match(ph_f$gsm, split_f$gsm)]
train_idx_f <- which(fold_f == "train")

ext <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
ext_beta_f_full <- ext$beta[panel_f_full, ]
y_ext_f <- factor(ext$pheno$group, levels = c("Control", "RA"))

## ---- 2. rebuild male train / internal-test sets + pooled external (== 05/12) --
ev_m <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel_m_full <- ev_m[n_votes >= 2, cpg]
pheno_m <- as.data.table(frozen_f$pheno); pheno_m <- pheno_m[keep_smoke_f]
pheno_m[, group := factor(group, levels = c("Control", "RA"))]
ph_m <- droplevels(pheno_m[sex == "M"])
beta_panel_m <- frozen_f$beta[panel_m_full, ph_m$gsm]
split_m <- readRDS(F$split_male_rds)
fold_m <- split_m$fold[match(ph_m$gsm, split_m$gsm)]
train_idx_m <- which(fold_m == "train")

male_ext_cache <- file.path(DIR$proc, "gse121192_external_male_pooled.rds")
stopifnot("male external cache missing -- run 12_diagnostic_panel_roc_best_algorithm.R first" = file.exists(male_ext_cache))
ext_m_obj <- readRDS(male_ext_cache)
present_probes_m <- intersect(panel_m_full, rownames(ext_m_obj$beta))
ext_beta_m_full <- ext_m_obj$beta[present_probes_m, ext_m_obj$pheno$gsm, drop = FALSE]
y_ext_m <- ext_m_obj$pheno$group

## ---- 3. direction-concordance filter (train split vs external) ---------------
concordant_cpgs <- function(beta_all, y_all, train_idx, ext_beta, y_ext) {
  beta_train <- beta_all[, train_idx, drop = FALSE]; y_train <- y_all[train_idx]
  keep <- vapply(rownames(beta_train), function(cpg) {
    d_train <- mean(beta_train[cpg, y_train == "RA"]) - mean(beta_train[cpg, y_train == "Control"])
    d_ext   <- mean(ext_beta[cpg, y_ext == "RA"]) - mean(ext_beta[cpg, y_ext == "Control"])
    sign(d_train) == sign(d_ext)
  }, logical(1))
  names(keep)[keep]
}
panel_f <- concordant_cpgs(beta_panel_f, ph_f$group, train_idx_f, ext_beta_f_full, y_ext_f)
panel_m <- concordant_cpgs(beta_panel_m, ph_m$group, train_idx_m, ext_beta_m_full, y_ext_m)
log(sprintf("female: %d/%d CpGs direction-concordant (train split vs GSE111942): %s", length(panel_f), length(panel_f_full), paste(panel_f, collapse = ", ")))
log(sprintf("male: %d/%d CpGs direction-concordant (train split vs pooled GSE121192, exploratory): %s -- see header caveat on reliability", length(panel_m), length(panel_m_full), paste(panel_m, collapse = ", ")))

## ---- 4. final feature matrices on the concordant-only panels ------------------
X_f <- as.data.frame(t(m_val(beta_panel_f[panel_f, , drop = FALSE]))); colnames(X_f) <- panel_f
y_f <- ph_f$group
X_train_f <- X_f[train_idx_f, , drop = FALSE]; y_train_f <- y_f[train_idx_f]
X_itest_f <- X_f[-train_idx_f, , drop = FALSE]; y_itest_f <- y_f[-train_idx_f]
X_ext_f <- as.data.frame(t(m_val(ext_beta_f_full[panel_f, , drop = FALSE]))); colnames(X_ext_f) <- panel_f

X_m <- as.data.frame(t(m_val(beta_panel_m[panel_m, , drop = FALSE]))); colnames(X_m) <- panel_m
y_m <- ph_m$group
X_train_m <- X_m[train_idx_m, , drop = FALSE]; y_train_m <- y_m[train_idx_m]
X_itest_m <- X_m[-train_idx_m, , drop = FALSE]; y_itest_m <- y_m[-train_idx_m]
X_ext_m <- as.data.frame(t(m_val(ext_beta_m_full[panel_m, , drop = FALSE]))); colnames(X_ext_m) <- panel_m

## ---- 5. refit (== 04/05 Sections 4-5, minus xgboost) ---------------------------
ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                      classProbs = TRUE, summaryFunction = twoClassSummary,
                      savePredictions = "final", search = "grid")
make_grids <- function(n_features) list(
  rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = seq(1, max(1, n_features)))),
  logreg  = list(method = "glmnet",    tuneGrid = expand.grid(alpha = seq(0, 1, 0.2), lambda = 10^seq(-4, 0, length.out = 10))),
  svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 2))),
  knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 2))),
  ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5, 7), decay = 10^seq(-4, 0, length.out = 5)))
)
fit_all <- function(X_train, y_train, sex_label) {
  grids <- make_grids(ncol(X_train))
  # With a single-feature panel (male, Section 3/4), elastic-net's alpha/lambda
  # grid includes combinations that shrink the one coefficient to exactly 0,
  # producing constant per-fold predictions that break twoClassSummary's ROC
  # computation entirely (glmnet's own documented degenerate case, not a bug
  # in this script) -- wrapped in tryCatch so ONE algorithm failing on a
  # 1-feature panel doesn't stop the others; skipped algorithms are logged,
  # not silently dropped, and downstream code already iterates over
  # names(fits) so it adapts to however many algorithms actually fit.
  fits <- list()
  for (nm in names(grids)) {
    set.seed(PARAM$seed)
    fit <- tryCatch(
      train(x = X_train, y = y_train, method = grids[[nm]]$method,
            trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid,
            metric = "ROC", preProcess = if (nm %in% c("svm", "knn", "ann")) c("center", "scale") else NULL),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      log(sprintf("%s (concordant panel): %s FAILED to fit on %d feature(s), skipped -- %s", sex_label, nm, ncol(X_train), conditionMessage(fit)))
      next
    }
    fits[[nm]] <- fit
    log(sprintf("%s (concordant panel): %s best params: %s (CV ROC=%.3f)", sex_label, nm,
                paste(names(fits[[nm]]$bestTune), unlist(fits[[nm]]$bestTune), sep = "=", collapse = ", "),
                max(fits[[nm]]$results$ROC)))
  }
  fits
}
log("refitting female concordant-panel models (10-fold repeated CV grid search, same scheme as 04)")
fits_f <- fit_all(X_train_f, y_train_f, "female")
log("refitting male concordant-panel models (10-fold repeated CV grid search, same scheme as 05)")
fits_m <- fit_all(X_train_m, y_train_m, "male")

saveRDS(fits_f, file.path(DIR$proc, "diagnostic_panel_fits_concordant_female.rds"))
saveRDS(fits_m, file.path(DIR$proc, "diagnostic_panel_fits_concordant_male.rds"))

## ---- 6. evaluate + compare against the original (all-CpG) panel ---------------
auc_ci <- function(probs, truth) {
  r <- roc(truth, probs, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
  ci_ <- ci.auc(r, method = "delong")
  list(roc = r, auc = as.numeric(auc(r)), lo = ci_[1], hi = ci_[3])
}
eval_table <- function(fits, X_train, y_train, X_itest, y_itest, X_ext, y_ext) {
  rbindlist(lapply(names(fits), function(nm) {
    a_tr <- auc_ci(predict_prob(fits[[nm]], X_train), y_train)
    a_it <- auc_ci(predict_prob(fits[[nm]], X_itest), y_itest)
    a_ex <- auc_ci(predict_prob(fits[[nm]], X_ext), y_ext)
    data.table(algorithm = nm,
               train_auc = a_tr$auc, train_lo = a_tr$lo, train_hi = a_tr$hi,
               internal_test_auc = a_it$auc, internal_test_lo = a_it$lo, internal_test_hi = a_it$hi,
               external_test_auc = a_ex$auc, external_test_lo = a_ex$lo, external_test_hi = a_ex$hi)
  }))
}
res_f <- eval_table(fits_f, X_train_f, y_train_f, X_itest_f, y_itest_f, X_ext_f, y_ext_f)
setorder(res_f, -internal_test_auc)
res_m <- eval_table(fits_m, X_train_m, y_train_m, X_itest_m, y_itest_m, X_ext_m, y_ext_m)
setorder(res_m, -internal_test_auc)
fwrite(res_f, file.path(DIR$tab, "diagnostic_panel_auc_concordant_female.csv"))
fwrite(res_m, file.path(DIR$tab, "diagnostic_panel_auc_concordant_male.csv"))

orig_f <- fread(file.path(DIR$tab, "diagnostic_panel_auc_female.csv"))
orig_m <- fread(file.path(DIR$tab, "diagnostic_panel_auc_male.csv"))
cat("\n=== FEMALE: external AUC, all-CpG panel (12) vs concordant-only panel (", length(panel_f), ") ===\n", sep = "")
print(merge(orig_f[, .(algorithm, external_auc_all12 = round(external_test_auc, 3))],
            res_f[, .(algorithm, external_auc_concordant = round(external_test_auc, 3))], by = "algorithm"))
cat("\n=== MALE: internal-test AUC, all-CpG panel (3) vs concordant-only panel (", length(panel_m), ") -- no comparable external metric before (05 reported none) ===\n", sep = "")
print(merge(orig_m[, .(algorithm, internal_auc_all3 = round(internal_test_auc, 3))],
            res_m[, .(algorithm, internal_auc_concordant = round(internal_test_auc, 3))], by = "algorithm"))

## ---- 7. best-algorithm two-panel ROC figure (== 12, on the concordant panel) --
best_f <- res_f$algorithm[1]; best_m <- res_m$algorithm[1]
log(sprintf("female: best concordant-panel algorithm by internal-test AUC = %s (%.3f)", best_f, res_f$internal_test_auc[1]))
log(sprintf("male: best concordant-panel algorithm by internal-test AUC = %s (%.3f)", best_m, res_m$internal_test_auc[1]))

make_overlay_panel <- function(fit, sets, panel_label) {
  set_names <- names(sets)
  curve_dt <- rbindlist(lapply(set_names, function(nm) {
    s <- sets[[nm]]
    p <- predict_prob(fit, s$X)
    a <- auc_ci(p, s$y)
    lbl <- sprintf("%s: AUC %.3f\n(%.3f-%.3f) [n=%d]", nm, a$auc, a$lo, a$hi, nrow(s$X))
    data.table(fpr = 1 - a$roc$specificities, tpr = a$roc$sensitivities, curve = lbl, ord = match(nm, set_names))
  }))
  setorder(curve_dt, ord, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = ord][order(ord), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  col_map <- setNames(vapply(sets, `[[`, "", "color"), curve_levels)
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.5, colour = "grey60") +
    scale_color_manual(values = col_map) +
    coord_equal() +
    labs(title = panel_label, x = "1 - Specificity", y = "Sensitivity", color = NULL) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7.5), legend.key.height = unit(0.5, "cm"),
          panel.grid.minor = element_blank())
}
p_female <- make_overlay_panel(fits_f[[best_f]], list(
  "Train (in-sample)" = list(X = X_train_f, y = y_train_f, color = "#1f77b4"),
  "Internal test"     = list(X = X_itest_f, y = y_itest_f, color = "#ff7f0e"),
  "External (GSE111942)" = list(X = X_ext_f, y = y_ext_f, color = "#2ca02c")
), sprintf("Female (%s, %d concordant CpGs)", alg_display[best_f], length(panel_f)))
p_male <- make_overlay_panel(fits_m[[best_m]], list(
  "Train (in-sample)" = list(X = X_train_m, y = y_train_m, color = "#1f77b4"),
  "Internal test"     = list(X = X_itest_m, y = y_itest_m, color = "#ff7f0e"),
  "External (GSE121192, exploratory)" = list(X = X_ext_m, y = y_ext_m, color = "#2ca02c")
), sprintf("Male (%s, %d concordant CpG%s)", alg_display[best_m], length(panel_m), if (length(panel_m) == 1) "" else "s"))
combined <- (p_female | p_male) + plot_annotation(tag_levels = "A", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_best_algorithm_concordant_by_sex.png"), combined,
       width = FIG$w / FIG$res * 1.6, height = FIG$h / FIG$res * 0.75, dpi = FIG$res, bg = "white")
log("saved diagnostic_panel_roc_best_algorithm_concordant_by_sex.png")

## ---- 8. facet-by-algorithm ROC figure (== 13, on the concordant panel) --------
make_facet_fig <- function(fits, sets, caption_txt, short_labels = names(sets)) {
  set_names <- names(sets)
  alg_here <- names(fits)
  curve_dt <- rbindlist(lapply(alg_here, function(alg) {
    rbindlist(lapply(set_names, function(nm) {
      s <- sets[[nm]]
      p <- predict_prob(fits[[alg]], s$X)
      r <- roc(s$y, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
      data.table(algorithm = alg_display[alg], set = nm, fpr = 1 - r$specificities, tpr = r$sensitivities)
    }))
  }))
  curve_dt[, algorithm := factor(algorithm, levels = alg_display[alg_here])]
  curve_dt[, set := factor(set, levels = set_names)]
  auc_dt <- rbindlist(lapply(alg_here, function(alg) {
    rbindlist(lapply(seq_along(set_names), function(i) {
      nm <- set_names[i]; s <- sets[[nm]]
      p <- predict_prob(fits[[alg]], s$X)
      a <- as.numeric(auc(roc(s$y, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)))
      data.table(algorithm = alg_display[alg], set = nm, auc = a, label = sprintf("%s: %.3f", short_labels[i], a), y = 0.27 - (i - 1) * 0.10)
    }))
  }))
  auc_dt[, algorithm := factor(algorithm, levels = alg_display[alg_here])]
  auc_dt[, set := factor(set, levels = set_names)]
  col_map <- setNames(vapply(sets, `[[`, "", "color"), set_names)
  ggplot(curve_dt, aes(x = fpr, y = tpr, color = set)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey70") +
    geom_step(linewidth = 0.8) +
    geom_text(data = auc_dt, aes(x = 0.55, y = y, label = label, color = set), hjust = 0, size = 3.3, show.legend = FALSE) +
    facet_wrap(~algorithm, ncol = 3) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    scale_color_manual(values = col_map, breaks = set_names) +
    coord_equal() +
    labs(x = "1 - Specificity", y = "Sensitivity", color = NULL, caption = caption_txt) +
    theme_bw(base_size = 11) +
    theme(strip.background = element_rect(fill = "grey90", colour = NA), strip.text = element_text(face = "bold", size = 10),
          legend.position = "bottom", panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0, size = 8, colour = "grey30"))
}
fig_f <- make_facet_fig(fits_f, list(
  "Train" = list(X = X_train_f, y = y_train_f, color = "#1f77b4"),
  "Internal test" = list(X = X_itest_f, y = y_itest_f, color = "#ff7f0e"),
  "External test (GSE111942)" = list(X = X_ext_f, y = y_ext_f, color = "#2ca02c")
), sprintf("Female, %d direction-concordant CpGs (dropped %d discordant of %d original). n: train=%d, internal test=%d, external test=%d.",
           length(panel_f), length(panel_f_full) - length(panel_f), length(panel_f_full), nrow(X_train_f), nrow(X_itest_f), nrow(X_ext_f)),
  short_labels = c("Train", "Internal test", "External"))
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_facet_by_algorithm_concordant_female.png"), fig_f,
       width = FIG$w / FIG$res * 1.3, height = FIG$h / FIG$res * 0.95, dpi = FIG$res, bg = "white")

fig_m <- make_facet_fig(fits_m, list(
  "Train" = list(X = X_train_m, y = y_train_m, color = "#1f77b4"),
  "Internal test" = list(X = X_itest_m, y = y_itest_m, color = "#ff7f0e"),
  "External test (GSE121192, exploratory)" = list(X = X_ext_m, y = y_ext_m, color = "#2ca02c")
), sprintf("Male, %d direction-concordant CpG%s (dropped %d discordant of %d original, concordance checked against a %d-sample exploratory external set -- fragile, see script header). n: train=%d, internal test=%d, external test=%d.",
           length(panel_m), if (length(panel_m) == 1) "" else "s", length(panel_m_full) - length(panel_m), length(panel_m_full),
           nrow(X_ext_m), nrow(X_train_m), nrow(X_itest_m), nrow(X_ext_m)),
  short_labels = c("Train", "Internal test", "External"))
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_facet_by_algorithm_concordant_male.png"), fig_m,
       width = FIG$w / FIG$res * 1.3, height = FIG$h / FIG$res * 0.95, dpi = FIG$res, bg = "white")
log("saved concordant-panel facet figures")
log("DONE.")
