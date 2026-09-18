#!/usr/bin/env Rscript
# =============================================================================
# 31_perprobe_crosstest_male_on_gse111942.R -- per-CpG counterpart of
# 27_crosstest_panels_external.R part (a): each male panel CpG individually,
# trained/tuned on GSE42861 males, scored against GSE111942 (all-female,
# PBMC) -- the last empty cell in the combined-panel/per-gene x GSE111942/
# E-MTAB-6988 x female/male grid. Sex- AND tissue-mismatched; exploratory,
# not a validation claim, same caveat as 27_...R part (a).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages({ library(data.table); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
SEX_LABEL <- "male"

ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel <- ev[n_votes >= 2, cpg]
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- setNames(ifelse(is.na(pf[panel, "gene"]) | pf[panel, "gene"] == "", "", as.character(pf[panel, "gene"])), panel)

frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]; pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "M"])
eps <- 1e-6
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group

split_dt <- readRDS(F$split_male_rds)
fold <- split_dt$fold[match(ph$gsm, split_dt$gsm)]
train_idx <- which(fold == "train")
X_train <- X[train_idx, ]; y_train <- y[train_idx]
X_itest <- X[-train_idx, ]; y_itest <- y[-train_idx]

ext_f <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
present_probes <- intersect(panel, rownames(ext_f$beta))
m_ext <- log2(pmin(pmax(ext_f$beta, eps), 1 - eps) / (1 - pmin(pmax(ext_f$beta, eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext[panel, , drop = FALSE])); colnames(X_ext) <- panel
y_ext <- factor(ext_f$pheno$group, levels = c("Control", "RA"))
log(sprintf("%s per-probe crosstest x GSE111942: train n=%d, internal test n=%d, external n=%d -- SEX- AND TISSUE-MISMATCHED, exploratory only",
            SEX_LABEL, nrow(X_train), nrow(X_itest), nrow(X_ext)))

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
fwrite(all_results, file.path(DIR$tab, "crosstest_perprobe_all_algorithms_male_on_gse111942.csv"))
best_per_cpg <- all_results[all_results[, .I[which.max(internal_test_auc)], by = cpg]$V1]
setorder(best_per_cpg, -internal_test_auc)
fwrite(best_per_cpg, file.path(DIR$tab, "crosstest_perprobe_male_on_gse111942_auc.csv"))
print(best_per_cpg)
log(sprintf("SUMMARY: male per-CpG on GSE111942, external AUC range=[%.3f, %.3f]", min(best_per_cpg$external_test_auc), max(best_per_cpg$external_test_auc)))
log("DONE.")
