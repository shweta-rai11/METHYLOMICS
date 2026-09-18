#!/usr/bin/env Rscript
# =============================================================================
# 25_nested_cv_diagnostic_female.R -- female counterpart of
# 23_nested_cv_diagnostic_male.R, for consistency between the two sexes'
# reported internal-performance methodology (raised directly: the male
# panel got a nested-CV re-evaluation, 23_...R, but the female panel had
# not, leaving the two sexes evaluated on genuinely different, not just
# differently-labelled, internal-validation designs). Same design as
# 23_...R: outer 10-fold x 5-repeat CV (an honest, resampled internal
# estimate) with the SAME inner-tuned six-algorithm procedure
# (diagnostic_eval_helpers.R::fit_panel_algorithms(), unchanged) repeated
# per outer fold, instead of the single 04_diagnostic_panel_female.R
# 70/30 split. The female panel itself (7 CpGs) is taken as FIXED, exactly
# as 23_...R takes the male panel as fixed -- both were already selected
# using train-fold-only data in 09_FEATURE_SELECTION, so nesting the
# selection procedure itself is a separate, already-existing analysis
# (09_FEATURE_SELECTION/SCRIPT/03_nested_cv.R), not repeated here.
#
# EXTERNAL CI, one genuine asymmetry kept deliberately (not an
# inconsistency, see 24_external_female_gse111942_bootstrap_ci.R header):
# GSE111942's 43 samples are unrelated individuals, not matched pairs, so
# the external bootstrap here is the ordinary (unclustered) case-resampling
# bootstrap, not the family-clustered version used for E-MTAB-6988's twins
# in 23_...R. Both a DeLong CI and this bootstrap CI are reported, for
# direct format parity with the male script's table.
#
# Run after 04_diagnostic_panel_female.R (panel convention) and
# 01_process_external_gse111942.R (external cohort data).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
KFOLD <- 10; REPEATS <- 5
SEX_LABEL <- "female"

## ---- 1. panel (live) + full internal female stratum (celltype-adjusted, -----
## train+internal-test POOLED, same rationale as 23_...R) ----------------------
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female.csv"))
panel <- ev[n_votes >= 2, cpg]
frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]; pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "F"])
stopifnot(all(panel %in% rownames(frozen$beta)))
eps <- 1e-6
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group
log(sprintf("%s: %d-CpG panel, nested CV on the FULL internal female stratum, n=%d (%s)",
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

## ---- 3. pooled nested-CV AUC -------------------------------------------------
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
fwrite(nested_results, file.path(DIR$tab, "nested_cv_diagnostic_female_summary.csv"))
print(nested_results)
log(sprintf("SUMMARY: nested-CV internal AUC range=[%.3f, %.3f] (KFOLD=%d, REPEATS=%d, n=%d); compare to the single-split internal-test AUC range previously reported [0.679, 0.720] (diagnostic_panel_auc_female.csv) -- nested CV pools predictions across %d outer folds instead of one split",
            min(nested_results$nested_auc), max(nested_results$nested_auc), KFOLD, REPEATS, nrow(X), KFOLD * REPEATS))

## ---- 5. external test (GSE111942), model refit on the FULL internal ---------
## female stratum (not just the training split -- see header) -----------------
ext <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
panel_female <- ext$panel_female
present_probes <- intersect(panel_female, rownames(ext$beta))
m_ext <- log2(pmin(pmax(ext$beta, eps), 1 - eps) / (1 - pmin(pmax(ext$beta, eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext[present_probes, , drop = FALSE])); colnames(X_ext) <- present_probes
for (mc in setdiff(panel_female, present_probes)) X_ext[[mc]] <- 0
X_ext <- X_ext[, panel_female, drop = FALSE]
y_ext <- factor(ext$pheno$group, levels = c("Control", "RA"))
stopifnot(identical(panel_female, panel))   # panel used to build X (training) must match panel_female used for X_ext

unclustered_boot_ci <- function(probs, truth, B = 2000) {
  n <- length(truth); boot_auc <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    yb <- truth[idx]; pb <- probs[idx]
    if (length(unique(yb)) < 2) next
    r <- tryCatch(roc(yb, pb, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (!is.null(r)) boot_auc[b] <- as.numeric(auc(r))
  }
  boot_auc <- boot_auc[!is.na(boot_auc)]
  c(lo = unname(quantile(boot_auc, 0.025)), hi = unname(quantile(boot_auc, 0.975)))
}

saveRDS(fits_all, file.path(DIR$proc, "diagnostic_panel_fits_female_nestedcv_fullfit.rds"))
ext_results <- rbindlist(lapply(alg_names, function(nm) {
  p_ext <- predict_prob_panel(fits_all[[nm]], X_ext)
  a_ext <- auc_ci_delong(p_ext, y_ext)
  bc <- unclustered_boot_ci(p_ext, y_ext)
  data.table(algorithm = nm, external_auc = a_ext$auc, external_delong_lo = a_ext$lo, external_delong_hi = a_ext$hi,
             external_boot_lo = bc["lo"], external_boot_hi = bc["hi"])
}))
final_cmp <- merge(nested_results, ext_results, by = "algorithm")
setorder(final_cmp, -external_auc)
fwrite(final_cmp, file.path(DIR$tab, "nested_cv_diagnostic_female_with_external.csv"))
print(final_cmp)

## ---- 6. before/after vs the original single-split fits ----------------------
orig <- fread(file.path(DIR$tab, "diagnostic_panel_auc_female.csv"))[, .(algorithm, external_auc_original_split = external_test_auc)]
cmp <- merge(orig, final_cmp[, .(algorithm, nested_auc, external_auc_nestedcv_fullfit = external_auc)], by = "algorithm")
setorder(cmp, -external_auc_nestedcv_fullfit)
fwrite(cmp, file.path(DIR$tab, "nested_cv_diagnostic_female_before_after.csv"))
log("BEFORE (single split, 04_diagnostic_panel_female.R) vs AFTER (nested-CV-tuned, full-sample refit) external AUC:")
print(cmp)
log(sprintf("DONE. External AUC: single-split range=[%.3f,%.3f] -> nested-CV-refit range=[%.3f,%.3f]",
            min(cmp$external_auc_original_split), max(cmp$external_auc_original_split),
            min(cmp$external_auc_nestedcv_fullfit), max(cmp$external_auc_nestedcv_fullfit)))
