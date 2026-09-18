#!/usr/bin/env Rscript
# =============================================================================
# 37_nested_cv_diagnostic_male_moduledmr.R -- diagnostic classifier for the
# male "module x DMR convergence"-fed panel (09_FEATURE_SELECTION/SCRIPT/
# 06_feature_selection_moduledmr.R: candidates = CpGs that are BOTH members
# of the darkgrey WGCNA disease module (merged10 network, FDR=0.0145) AND
# inside a genome-wide-significant male DMR -- see that script's header for
# the module-recency verification). Same nested-CV design as
# 23_nested_cv_diagnostic_male.R (10-fold x 5-repeat outer loop, inner-
# tuned six algorithms per fold via diagnostic_eval_helpers.R::
# fit_panel_algorithms(), final model refit on the full 196-sample internal
# male stratum, tested against E-MTAB-6988 -- GSE111942 excluded for the
# male panel throughout this stage, see 27_crosstest_panels_external.R's
# removed output and the in-chat explanation: 0/43 GSE111942 samples are
# male). This is PURELY ADDITIVE: no file any earlier panel's scripts wrote
# is read for writing or touched.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages({ library(data.table); library(caret) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
KFOLD <- 10; REPEATS <- 5
SEX_LABEL <- "male"

## ---- 1. module x DMR-fed panel + full internal male stratum (celltype-adjustment: --
## on-the-fly, same helper as WGCNA/DMR/interaction scripts, since these
## CpGs are outside the panel-only gse42861_internal_panel_celltype_
## adjusted.rds file) -----------------------------------------------------
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male_moduledmr.csv"))
panel <- ev[n_votes >= 2, cpg]
log(sprintf("%s module x DMR-fed panel: %d CpGs", SEX_LABEL, length(panel)))

li <- load_internal_male_cpgset(panel)
X <- as.data.frame(t(li$M_adj)); colnames(X) <- li$present; panel <- li$present
y <- li$ph$group; train_idx <- li$train_idx
log(sprintf("%s: nested CV on the FULL internal male stratum, n=%d (%s), %d CpGs (all present)",
            SEX_LABEL, nrow(X), paste(names(table(y)), table(y), sep = "=", collapse = ", "), length(panel)))

## ---- 2. outer K-fold x REPEATS, inner tuning via fit_panel_algorithms() -----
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
      oof[[nm]] <- rbind(oof[[nm]], data.table(rep = rp, gsm = li$ph$gsm[te], prob = p, obs = as.character(y[te])))
    }
    log(sprintf("%s: repeat %d/%d, outer fold %d/%d done", SEX_LABEL, rp, REPEATS, fi, KFOLD))
  }
}

nested_results <- rbindlist(lapply(alg_names, function(nm) {
  agg <- oof[[nm]][, .(prob = mean(prob), obs = obs[1]), by = gsm]
  a <- auc_ci_delong(agg$prob, factor(agg$obs, levels = c("Control", "RA")))
  data.table(algorithm = nm, nested_auc = a$auc, nested_lo = a$lo, nested_hi = a$hi)
}))
fits_all <- fit_panel_algorithms(X, y)
apparent <- rbindlist(lapply(alg_names, function(nm) {
  a <- auc_ci_delong(predict_prob_panel(fits_all[[nm]], X), y)
  data.table(algorithm = nm, apparent_auc = a$auc)
}))
nested_results <- merge(nested_results, apparent, by = "algorithm")
nested_results[, optimism := apparent_auc - nested_auc]
setorder(nested_results, -nested_auc)
fwrite(nested_results, file.path(DIR$tab, "nested_cv_diagnostic_male_moduledmr_summary.csv"))
print(nested_results)
log(sprintf("SUMMARY: module x DMR-fed male nested-CV internal AUC range=[%.3f, %.3f] (%d CpGs, vs original 5-CpG panel's [0.597,0.679])",
            min(nested_results$nested_auc), max(nested_results$nested_auc), length(panel)))

## ---- 3. external test (E-MTAB-6988), model refit on the FULL internal -------
## stratum -- reuse the FULL-BETA external resource (19_process_external_
## emtab6988_male_fullbeta.R), needed since these 88 CpGs are outside the
## original 5-CpG-only emtab6988_external_male_panel.rds -------------------
extfb <- readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
present_ext <- intersect(panel, rownames(extfb$beta))
missing_ext <- setdiff(panel, present_ext)
if (length(missing_ext) > 0) log(sprintf("WARNING: %d/%d panel CpG(s) absent from E-MTAB-6988: %s", length(missing_ext), length(panel), paste(missing_ext, collapse = ", ")))
eps <- 1e-6
m_ext <- log2(pmin(pmax(extfb$beta[present_ext, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(extfb$beta[present_ext, , drop = FALSE], eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext)); colnames(X_ext) <- present_ext
for (mc in missing_ext) X_ext[[mc]] <- 0
X_ext <- X_ext[, panel, drop = FALSE]
y_ext <- extfb$pheno$group
fam_ext <- extfb$pheno$family_id
family_ids <- unique(fam_ext)

saveRDS(fits_all, file.path(DIR$proc, "diagnostic_panel_fits_male_moduledmr_nestedcv_fullfit.rds"))
ext_results <- rbindlist(lapply(alg_names, function(nm) {
  p_ext <- predict_prob_panel(fits_all[[nm]], X_ext)
  a_ext <- auc_ci_delong(p_ext, y_ext)
  bc <- cluster_boot_ci(p_ext, y_ext, fam_ext, family_ids)
  data.table(algorithm = nm, external_auc = a_ext$auc, external_delong_lo = a_ext$lo, external_delong_hi = a_ext$hi,
             external_boot_lo = bc["lo"], external_boot_hi = bc["hi"])
}))
final_cmp <- merge(nested_results, ext_results, by = "algorithm")
setorder(final_cmp, -external_auc)
fwrite(final_cmp, file.path(DIR$tab, "nested_cv_diagnostic_male_moduledmr_with_external.csv"))
print(final_cmp)
log(sprintf("DONE. Module x DMR-fed male panel (%d CpGs) external AUC range=[%.3f,%.3f] (vs original 5-CpG panel's nested-CV-refit [0.479,0.590])",
            length(panel), min(final_cmp$external_auc), max(final_cmp$external_auc)))
