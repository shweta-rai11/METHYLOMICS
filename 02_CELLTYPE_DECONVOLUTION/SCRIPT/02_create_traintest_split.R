#!/usr/bin/env Rscript
# =============================================================================
# 02_create_traintest_split.R -- creates the stratified 70/30 train/internal-
# test split, per sex, IMMEDIATELY after cell-type deconvolution and BEFORE
# any downstream stage (03_DIFFERENTIAL_METHYLATION onward) touches the data.
#
# WHY HERE, NOT IN 09_FEATURE_SELECTION (post-submission correction #2, this
# stage's predecessor to the training/internal-test leakage fix already
# documented in 09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/SCRIPT/01_feature_selection.R's header):
# the split was previously created for the first time in that script, i.e.
# AFTER DMP (03/04), DMR calling (05), WGCNA module construction (06), and
# the MR candidate screen (07/08) had already run on the FULL sex-stratified
# sample sets. Every one of those stages narrows the candidate CpG pool
# using case/control status of ALL samples, including the ones that later
# become the internal-test fold -- so even though 09's own LASSO/RF/SVM-RFE
# fitting was correctly restricted to the training fold, the CANDIDATE POOL
# it chose from was not leakage-free: the eventual diagnostic panel's
# internal-test AUC (10_DIAGNOSTIC_CLASSIFICATION) was therefore optimistic.
#
# Moving split creation here, and having every individual-level-data stage
# from 03 onward (03, 04, 06/SCRIPT/01, 06/SCRIPT/02, 06/SCRIPT/03) restrict
# to gsm %in% train_gsms() (UTILITIES/SCRIPT/config.R), closes that gap: no
# stage that informs the final diagnostic CpG panel ever sees a test-fold
# sample's disease status. 09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/SCRIPT/01 now loads this
# split rather than creating it.
#
# Method is unchanged from what it replaces: stratified by group (Control/
# RA), per sex, p=0.70, same seed (PARAM$seed) -- only its position in the
# pipeline moves earlier. Uses the same smoking-NA-filtered population that
# every downstream individual-level-data script also filters to first, so
# gsm coverage is identical throughout the pipeline.
#
# Run after 02_CELLTYPE_DECONVOLUTION/SCRIPT/01_celltype_deconvolution.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(caret) })
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

log("loading pheno_celltype.rds")
pheno <- readRDS(F$pheno_celltype_rds)
n0 <- nrow(pheno)
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
log(sprintf("dropped %d sample(s) with unresolved smoking status (%d -> %d)", n0 - nrow(pheno), n0, nrow(pheno)))
pheno[, group := factor(group, levels = c("Control", "RA"))]

make_split <- function(sex_lvl, split_file) {
  ph <- droplevels(pheno[sex == sex_lvl])
  set.seed(PARAM$seed)
  train_pos <- createDataPartition(ph$group, p = 0.70, list = FALSE)
  split_dt <- data.table(gsm = ph$gsm, fold = "test")
  split_dt[train_pos, fold := "train"]
  saveRDS(split_dt, split_file)
  log(sprintf("sex=%s: n=%d | train=%d (%s) | test=%d (%s) -> %s",
              sex_lvl, nrow(ph),
              sum(split_dt$fold == "train"),
              paste(names(table(ph$group[train_pos])), table(ph$group[train_pos]), sep = "=", collapse = ", "),
              sum(split_dt$fold == "test"),
              paste(names(table(ph$group[-train_pos])), table(ph$group[-train_pos]), sep = "=", collapse = ", "),
              split_file))
}
make_split("F", F$split_female_rds)
make_split("M", F$split_male_rds)
log("DONE")
