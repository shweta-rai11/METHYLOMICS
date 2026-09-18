#!/usr/bin/env Rscript
# =============================================================================
# 29_perprobe_external_emtab6988_female.R -- per-CpG (single-probe)
# diagnostic performance for each female majority-vote panel CpG
# individually, evaluated on train / internal test (GSE42861, identical
# construction to 06_diagnostic_perprobe_female.R) AND, newly, the
# E-MTAB-6988 female-subset external test (26_process_external_emtab6988_
# female.R) -- the per-gene counterpart of 17_perprobe_external_
# emtab6988_male.R, completing the combined-panel-vs-per-gene x GSE111942-
# vs-E-MTAB-6988 x female-vs-male grid for this stage.
#
# Same design as 17_...R: six algorithms per CpG (glm substituted for
# glmnet, single predictor), best algorithm selected by INTERNAL-TEST AUC
# only (never external), fit_panel_algorithms()/predict_prob_panel()
# reused from diagnostic_eval_helpers.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages({ library(data.table); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
SEX_LABEL <- "female"

## ---- 1. panel + gene map (live) ------------------------------------------------
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female.csv"))
panel <- ev[n_votes >= 2, cpg]
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- setNames(ifelse(is.na(pf[panel, "gene"]) | pf[panel, "gene"] == "", "", as.character(pf[panel, "gene"])), panel)
log(sprintf("%s per-probe external (E-MTAB-6988): %d-CpG live panel: %s", SEX_LABEL, length(panel), paste(panel, collapse = ", ")))

## ---- 2. internal (GSE42861) train/internal-test --------------------------------
frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]; pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "F"])
eps <- 1e-6
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group

split_dt <- readRDS(F$split_female_rds)
stopifnot(all(ph$gsm %in% split_dt$gsm), all(split_dt$gsm %in% ph$gsm))
fold <- split_dt$fold[match(ph$gsm, split_dt$gsm)]
train_idx <- which(fold == "train")
X_train <- X[train_idx, ]; y_train <- y[train_idx]
X_itest <- X[-train_idx, ]; y_itest <- y[-train_idx]
log(sprintf("%s per-probe external: train n=%d, internal test n=%d", SEX_LABEL, nrow(X_train), nrow(X_itest)))

## ---- 3. external (E-MTAB-6988 female subset) ------------------------------------
ext <- readRDS(file.path(DIR$proc, "emtab6988_external_female_panel.rds"))
present_probes <- intersect(panel, rownames(ext$beta))
stopifnot(length(present_probes) == length(panel))
m_ext <- log2(pmin(pmax(ext$beta, eps), 1 - eps) / (1 - pmin(pmax(ext$beta, eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext[panel, , drop = FALSE])); colnames(X_ext) <- panel
y_ext <- ext$pheno$group
fam_ext <- ext$pheno$family_id
log(sprintf("%s per-probe external: E-MTAB-6988 n=%d (%s), %d families",
            SEX_LABEL, nrow(X_ext), paste(names(table(y_ext)), table(y_ext), sep = "=", collapse = ", "), uniqueN(fam_ext)))

## ---- 4. per-CpG, per-algorithm tuned fits (reusing the shared 6-algorithm ----
## single-feature helper, looped per CpG) ------------------------------------
all_results <- rbindlist(lapply(panel, function(cpg_id) {
  log(sprintf("%s: fitting %s (%s)", SEX_LABEL, cpg_id, gene_map[cpg_id]))
  df_train <- data.frame(x = X_train[[cpg_id]])
  fits <- fit_panel_algorithms(df_train, y_train)
  rbindlist(lapply(names(fits), function(nm) {
    a_train <- auc_ci_delong(predict_prob_panel(fits[[nm]], data.frame(x = X_train[[cpg_id]])), y_train)
    a_itest <- auc_ci_delong(predict_prob_panel(fits[[nm]], data.frame(x = X_itest[[cpg_id]])), y_itest)
    a_ext   <- auc_ci_delong(predict_prob_panel(fits[[nm]], data.frame(x = X_ext[[cpg_id]])), y_ext)
    data.table(cpg = cpg_id, gene = gene_map[cpg_id], algorithm = nm,
               train_auc = a_train$auc, internal_test_auc = a_itest$auc, external_test_auc = a_ext$auc)
  }))
}))
fwrite(all_results, file.path(DIR$tab, sprintf("diagnostic_perprobe_all_algorithms_%s_EMTAB6988_EXTERNAL.csv", SEX_LABEL)))

## ---- 5. best algorithm per CpG (selected by INTERNAL-TEST AUC only) ------------
best_per_cpg <- all_results[all_results[, .I[which.max(internal_test_auc)], by = cpg]$V1]
setorder(best_per_cpg, -internal_test_auc)
fwrite(best_per_cpg, file.path(DIR$tab, sprintf("diagnostic_perprobe_auc_%s_EMTAB6988_EXTERNAL.csv", SEX_LABEL)))
print(best_per_cpg)
log(sprintf("SUMMARY: external (E-MTAB-6988) per-CpG AUC range=[%.3f, %.3f], median=%.3f across %d CpGs",
            min(best_per_cpg$external_test_auc), max(best_per_cpg$external_test_auc), median(best_per_cpg$external_test_auc), nrow(best_per_cpg)))
log("DONE.")
