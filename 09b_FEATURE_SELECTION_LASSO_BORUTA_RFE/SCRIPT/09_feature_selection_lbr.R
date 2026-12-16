#!/usr/bin/env Rscript
# =============================================================================
# 09_feature_selection_lbr.R -- ALTERNATIVE sex-stratified selector ensemble
# on the SAME MR-prioritised CpGs as 01_feature_selection.R (08_MENDELIAN_
# RANDOMISATION/TABLE/FS_input_{sex}.csv), training fold only, but using
# LASSO + Boruta + RFE instead of LASSO + Random Forest + SVM-RFE. RFE
# (sel_rfe(), UTILITIES/SCRIPT/fs_functions.R) is caret::rfe with a
# Random-Forest wrapper tuned by ROC, NOT SVM-RFE -- this ensemble is
# designed specifically to compare against the SVM-RFE-containing trio
# without using SVM-RFE itself. Panel = majority vote (>=2 of 3); strict
# three-way consensus reported alongside, same convention as 01_feature_
# selection.R and 06_feature_selection_moduledmr.R.
#
# PURELY ADDITIVE: every output carries a "_lbr" suffix; nothing 01_feature_
# selection.R (or 03_nested_cv.R, 04_feature_selection_noMHC.R) reads or
# writes is touched. The two ensembles' consensus panels are compared
# downstream by 10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/45-48 (nested-CV
# diagnostic AUC for each panel) and 49_compare_svmrfe_vs_lbr_feature_
# selection.R (head-to-head AUC comparison table + figure).
#
# Run after 08_MENDELIAN_RANDOMISATION (FS_input_{sex}.csv) and
# 02_CELLTYPE_DECONVOLUTION/SCRIPT/02_create_traintest_split.R (train/test
# split). Independent of 01_feature_selection.R -- either can run first.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE); dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)
MR_TAB <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION", "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

run_sex <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s (LASSO/Boruta/RFE) ===", SEX_LABEL))
  ph <- droplevels(pheno[sex == SEX_LVL])
  stopifnot("train/test split not found -- run 02_CELLTYPE_DECONVOLUTION/SCRIPT/02_create_traintest_split.R first" = file.exists(split_file))
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  fs_in <- fread(file.path(MR_TAB, sprintf("FS_input_%s.csv", SEX_LABEL)))
  cpgs <- fs_in$cpg[fs_in$cpg %in% rownames(beta)]
  log(sprintf("%s: %d MR-prioritised CpGs as selector input (tiers: %s)", SEX_LABEL, length(cpgs), paste(names(table(fs_in$tier)), table(fs_in$tier), sep = "=", collapse = ", ")))
  stopifnot("fewer than 3 MR-prioritised CpGs -- selection is not meaningful" = length(cpgs) >= 3)
  X <- build_feature_matrix(beta, ph, cpgs); y <- ph$group

  ## LASSO (identical call to 01_feature_selection.R's -- same X, y, seed --
  ## kept self-contained here rather than reused, so this script runs
  ## independently of 01's output in any order)
  las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
  fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s_lbr.csv", SEX_LABEL)))
  log(sprintf("%s: LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", SEX_LABEL, length(las$selected), ncol(X)))
  ## Boruta
  bo <- sel_boruta(X, y, seed = PARAM$seed)
  fwrite(bo$decision, file.path(DIR$tab, sprintf("boruta_decision_%s_lbr.csv", SEX_LABEL)))
  log(sprintf("%s: Boruta confirmed %d/%d (%d tentative)", SEX_LABEL, length(bo$selected), ncol(X), length(bo$tentative)))
  ## RFE (Random-Forest-wrapped, ROC-tuned; NOT SVM-RFE)
  rfe_res <- sel_rfe(X, y, seed = PARAM$seed)
  fwrite(rfe_res$profile, file.path(DIR$tab, sprintf("rfe_profile_%s_lbr.csv", SEX_LABEL)))
  log(sprintf("%s: RFE selected %d/%d (caret::rfe, RF wrapper, ROC-optimal size=%d)", SEX_LABEL, length(rfe_res$selected), ncol(X), rfe_res$optsize))

  votes <- vote_table_lbr(las$selected, bo$selected, rfe_res$selected)
  votes <- merge(votes, fs_in[, .(cpg, gene, in_MHC, MR_b = b, MR_pval = pval, MR_FDR = FDR_stratum, MR_tier = tier)], by = "cpg", all.x = TRUE)[order(-n_votes, cpg)]
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s_lbr.csv", SEX_LABEL)))
  fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s_lbr.csv", SEX_LABEL)))
  summ <- data.table(method = c("LASSO", "Boruta", "RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                     n_selected = c(length(las$selected), length(bo$selected), length(rfe_res$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                     tuned = c("lambda.min, freq>=0.5/100 repeats", sprintf("maxRuns=200, ntree=500, Confirmed only"), sprintf("caret::rfe RF wrapper, ROC-optimal size=%d", rfe_res$optsize), "", ""),
                     n_input = ncol(X), n_train = nrow(X))
  fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s_lbr.csv", SEX_LABEL)))
  log(sprintf("%s: majority panel = %d CpGs: %s | consensus = %d", SEX_LABEL, sum(votes$n_votes >= 2), paste(votes[n_votes >= 2, cpg], collapse = ", "), sum(votes$n_votes == 3)))

  ## figures (fixed canvas, no in-plot titles)
  top <- head(las$freq, 30)
  png(file.path(DIR$fig, sprintf("lasso_selection_frequency_%s_lbr.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  par(mar = c(4, 8, 1, 1)); barplot(rev(top$freq), horiz = TRUE, names.arg = rev(top$cpg), las = 1, cex.names = 0.7,
                                   col = ifelse(rev(top$freq) >= 0.5, "#0072B2", "grey75"), xlab = "LASSO selection frequency (100 x 10-fold CV, lambda.min)")
  abline(v = 0.5, lty = 2); dev.off()
  png(file.path(DIR$fig, sprintf("rfe_profile_%s_lbr.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  plot(rfe_res$profile$Variables, rfe_res$profile$ROC, type = "b", pch = 16, xlab = "Number of CpGs retained (RFE)", ylab = "Cross-validated ROC (AUC)")
  abline(v = rfe_res$optsize, col = "firebrick", lty = 2); dev.off()

  saveRDS(list(lasso = las, boruta = list(selected = bo$selected, tentative = bo$tentative), rfe = rfe_res, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
          file.path(DIR$proc, sprintf("fs_objects_%s_lbr.rds", SEX_LABEL)))
  invisible(votes)
}
run_sex("F", "female", F$split_female_rds)
run_sex("M", "male",   F$split_male_rds)
log("DONE")
