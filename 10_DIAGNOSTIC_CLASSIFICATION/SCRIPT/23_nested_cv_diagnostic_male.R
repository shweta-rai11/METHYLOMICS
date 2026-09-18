#!/usr/bin/env Rscript
# =============================================================================
# 23_nested_cv_diagnostic_male.R -- nested cross-validation of the male
# combined-panel diagnostic classifier, addressing a real limitation of
# 05_diagnostic_panel_male.R and every downstream variant (16, 18, 20, 21,
# 22): internal performance there is reported from a SINGLE fixed 70/30
# train/internal-test split (n=138/58), which for a stratum this small
# gives a noisy, single-draw AUC estimate with wide CIs that could easily
# look better or worse under a different split by chance alone. Nested CV
# replaces that single split with an outer K-fold loop (an honest,
# resampled internal performance estimate) while keeping an INNER CV loop
# for hyperparameter tuning inside each outer fold -- exactly the same
# tuning already used everywhere else in this stage
# (diagnostic_eval_helpers.R::fit_panel_algorithms(), unchanged here), just
# repeated across many outer folds instead of once.
#
# Same design as 09_FEATURE_SELECTION/SCRIPT/03_nested_cv.R (10-fold x 5
# repeats, apparent AUC and optimism reported alongside the nested
# estimate) -- that script nests the FEATURE SELECTION procedure itself;
# this one takes the feature panel as FIXED (it was already selected using
# train-fold-only data, 09_FEATURE_SELECTION) and nests only the
# CLASSIFIER + hyperparameter-tuning procedure, which 05/16/18/20/21/22
# have only ever evaluated on one split.
#
# WHAT THIS CHANGES ABOUT THE EXTERNAL TEST: the single train/internal-test
# split is retired for this script's own external-facing model -- nested CV
# already gives an honest internal estimate using ALL 196 male GSE42861
# samples, so the final model tested against E-MTAB-6988 here is refit on
# the FULL internal male stratum (not just the 138-sample training split),
# using the same per-algorithm tuning procedure. E-MTAB-6988 itself is
# untouched by any of this -- it enters only at the final external-scoring
# step, exactly as in every other script in this stage.
#
# Run after 05_diagnostic_panel_male.R (panel convention) and
# 15_process_external_emtab6988_male.R (external cohort data).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
KFOLD <- 10; REPEATS <- 5
SEX_LABEL <- "male"

## ---- 1. panel (live) + full internal male stratum (celltype-adjusted, -------
## train+internal-test POOLED -- nested CV subsumes the need for a held-out
## split for performance estimation) ------------------------------------------
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel <- ev[n_votes >= 2, cpg]
frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]; pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "M"])
stopifnot(all(panel %in% rownames(frozen$beta)))
eps <- 1e-6
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group
log(sprintf("%s: %d-CpG panel, nested CV on the FULL internal male stratum, n=%d (%s)",
            SEX_LABEL, length(panel), nrow(X), paste(names(table(y)), table(y), sep = "=", collapse = ", ")))

## ---- 2. outer K-fold x REPEATS, inner tuning via fit_panel_algorithms() -----
suppressMessages(library(caret))
alg_names <- c("rf", "logreg", "svm", "knn", "ann", "xgboost")
oof <- vector("list", length(alg_names)); names(oof) <- alg_names
for (nm in alg_names) oof[[nm]] <- data.table(rep = integer(0), gsm = character(0), prob = numeric(0), obs = character(0))

for (rp in seq_len(REPEATS)) {
  set.seed(1000 + rp)
  folds <- createFolds(y, k = KFOLD, returnTrain = FALSE)
  for (fi in seq_along(folds)) {
    te <- folds[[fi]]; tr <- setdiff(seq_along(y), te)
    fits_fold <- fit_panel_algorithms(X[tr, , drop = FALSE], y[tr], seed = 1000 * rp + fi)
    for (nm in alg_names) {
      p <- predict_prob_panel(fits_fold[[nm]], X[te, , drop = FALSE])
      oof[[nm]] <- rbind(oof[[nm]], data.table(rep = rp, gsm = ph$gsm[te], prob = p, obs = as.character(y[te])))
    }
    log(sprintf("%s: repeat %d/%d, outer fold %d/%d done", SEX_LABEL, rp, REPEATS, fi, KFOLD))
  }
}

## ---- 3. pooled nested-CV AUC (average prob across repeats per sample) -------
nested_results <- rbindlist(lapply(alg_names, function(nm) {
  agg <- oof[[nm]][, .(prob = mean(prob), obs = obs[1]), by = gsm]
  obs_f <- factor(agg$obs, levels = c("Control", "RA"))
  a <- auc_ci_delong(agg$prob, obs_f)
  rep_auc <- sapply(seq_len(REPEATS), function(rp) {
    d <- oof[[nm]][rep == rp]
    auc_ci_delong(d$prob, factor(d$obs, levels = c("Control", "RA")))$auc
  })
  data.table(algorithm = nm, nested_auc = a$auc, nested_lo = a$lo, nested_hi = a$hi,
             per_repeat_mean = mean(rep_auc), per_repeat_sd = sd(rep_auc))
}))

## ---- 4. apparent AUC (fit on all, score on all) + optimism ------------------
fits_all <- fit_panel_algorithms(X, y)
apparent <- rbindlist(lapply(alg_names, function(nm) {
  a <- auc_ci_delong(predict_prob_panel(fits_all[[nm]], X), y)
  data.table(algorithm = nm, apparent_auc = a$auc)
}))
nested_results <- merge(nested_results, apparent, by = "algorithm")
nested_results[, optimism := apparent_auc - nested_auc]
setorder(nested_results, -nested_auc)
fwrite(nested_results, file.path(DIR$tab, "nested_cv_diagnostic_male_summary.csv"))
print(nested_results)
log(sprintf("SUMMARY: nested-CV internal AUC range=[%.3f, %.3f] (KFOLD=%d, REPEATS=%d, n=%d); compare to the single-split internal-test AUC range previously reported [0.504, 0.607] (diagnostic_panel_auc_male.csv) -- nested CV pools predictions across %d outer folds instead of one 58-sample split",
            min(nested_results$nested_auc), max(nested_results$nested_auc), KFOLD, REPEATS, nrow(X), KFOLD * REPEATS))

## ---- 5. external test (E-MTAB-6988), model refit on the FULL internal -------
## stratum (not just the 138-sample training split -- see header) -------------
ext <- readRDS(file.path(DIR$proc, "emtab6988_external_male_panel.rds"))
present_probes <- intersect(panel, rownames(ext$beta))
m_ext <- log2(pmin(pmax(ext$beta, eps), 1 - eps) / (1 - pmin(pmax(ext$beta, eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext[present_probes, , drop = FALSE])); colnames(X_ext) <- present_probes
for (mc in setdiff(panel, present_probes)) X_ext[[mc]] <- 0
X_ext <- X_ext[, panel, drop = FALSE]
y_ext <- ext$pheno$group
fam_ext <- ext$pheno$family_id
family_ids <- unique(fam_ext)

saveRDS(fits_all, file.path(DIR$proc, "diagnostic_panel_fits_male_nestedcv_fullfit.rds"))
ext_results <- rbindlist(lapply(alg_names, function(nm) {
  p_ext <- predict_prob_panel(fits_all[[nm]], X_ext)
  a_ext <- auc_ci_delong(p_ext, y_ext)
  bc <- cluster_boot_ci(p_ext, y_ext, fam_ext, family_ids)
  data.table(algorithm = nm, external_auc = a_ext$auc, external_delong_lo = a_ext$lo, external_delong_hi = a_ext$hi,
             external_boot_lo = bc["lo"], external_boot_hi = bc["hi"])
}))
final_cmp <- merge(nested_results, ext_results, by = "algorithm")
setorder(final_cmp, -external_auc)
fwrite(final_cmp, file.path(DIR$tab, "nested_cv_diagnostic_male_with_external.csv"))
print(final_cmp)

## ---- 6. before/after vs the original single-split fits ----------------------
orig <- fread(file.path(DIR$tab, "external_male_emtab6988_auc.csv"))[, .(algorithm, external_auc_original_split = auc)]
cmp <- merge(orig, final_cmp[, .(algorithm, nested_auc, external_auc_nestedcv_fullfit = external_auc)], by = "algorithm")
setorder(cmp, -external_auc_nestedcv_fullfit)
fwrite(cmp, file.path(DIR$tab, "nested_cv_diagnostic_male_before_after.csv"))
log("BEFORE (single 138/58 split, 16_external_male_emtab6988_validation.R) vs AFTER (nested-CV-tuned, full-196-sample refit) external AUC:")
print(cmp)
log(sprintf("DONE. External AUC: single-split range=[%.3f,%.3f] -> nested-CV-refit range=[%.3f,%.3f]",
            min(cmp$external_auc_original_split), max(cmp$external_auc_original_split),
            min(cmp$external_auc_nestedcv_fullfit), max(cmp$external_auc_nestedcv_fullfit)))
