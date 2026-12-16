#!/usr/bin/env Rscript
# =============================================================================
# 06_feature_selection_moduledmr.R -- third alternative candidate source for
# the LASSO/RF/SVM-RFE ensemble selector: CpGs that are BOTH (a) a member
# of the single most significant sex-specific WGCNA disease module AND (b)
# inside a genome-wide-significant DMR (dmr_fdr<0.05) -- the convergent-
# evidence CpG sets already computed by 07_MODULE_DMR_CONVERGENCE
# (blue_module_x_dmr_common_probes_female.csv, 864 CpGs; darkgrey_module_x_
# dmr_common_probes_male.csv, 733 CpGs).
#
# MODULE-RECENCY CHECK (done before writing this script, not assumed):
# 07_MODULE_DMR_CONVERGENCE/SCRIPT/02_venn_module_vs_dmr_male.R reads
# module_trait_male_merged10.csv / module_assignment_male_merged10.csv --
# NOT the plain module_trait_male.csv/module_assignment_male.csv (an older,
# non-merged network where the same "darkgrey" label refers to a
# DIFFERENT, non-significant 32-CpG module -- WGCNA colour labels are not
# stable identifiers across independent network-construction runs, see
# the header of 20_wgcna_eigengene_external_male.R, a script since removed) nor the wgcna_hub_cpgs_*
# files from a still further separate script (02_module_preservation_
# hubs.R). Confirmed the *_merged10.csv files (mtime 2026-09-16 20:49,
# same run as the rest of today's leakage-fix WGCNA rebuild) are what
# 07_MODULE_DMR_CONVERGENCE's own scripts (executed later that day, mtime
# 21:12, i.e. AFTER the merged10 files existed) actually used, and that
# under this correct, current source, BOTH sex-specific top modules are
# genuinely FDR-significant: female blue (9820 CpGs, FDR=1.75e-7), male
# darkgrey (9865 CpGs, FDR=0.0145) -- unlike the plain (non-merged10)
# module_trait tables, where neither reached FDR<0.05 (which is why
# that removed script had to fall back to a small, non-
# significant module, skyblue3, as an explicitly-flagged compromise). This
# script uses the correct, current, genuinely-significant module x DMR
# convergence sets instead.
#
# No arbitrary top-N cutoff needed here (unlike 05_feature_selection_dmp.R's
# top-1000-by-p_raw): the convergent-evidence CpG sets are already a
# principled, moderately-sized candidate pool (733-864 CpGs) by
# construction, requiring no truncation.
#
# PURELY ADDITIVE: "_moduledmr" suffix on every output; nothing the
# original or DMP-fed panels' scripts wrote is read for writing or
# modified.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
suppressMessages(library(ChAMPdata))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CONV_TAB <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "TABLE")

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

run_sex <- function(SEX_LVL, SEX_LABEL, split_file, conv_file) {
  log(sprintf("=== %s (module x DMR convergence-fed) ===", SEX_LABEL))
  ph <- droplevels(pheno[sex == SEX_LVL])
  stopifnot("train/test split not found" = file.exists(split_file))
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  conv <- fread(file.path(CONV_TAB, conv_file))
  cpgs <- conv$cpg[conv$cpg %in% rownames(beta)]
  log(sprintf("%s: %d module x DMR convergence CpGs as selector input (%s)", SEX_LABEL, length(cpgs), conv_file))
  X <- build_feature_matrix(beta, ph, cpgs); y <- ph$group

  las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
  fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", SEX_LABEL, length(las$selected), ncol(X)))

  rf <- sel_rf(X, y, ntree = 1000, seed = PARAM$seed, tune = TRUE)
  fwrite(rf$importance, file.path(DIR$tab, sprintf("rf_importance_%s_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: RF selected %d/%d (Gini > mean %.3f; tuned mtry=%d; OOB=%.3f)", SEX_LABEL, length(rf$selected), ncol(X), rf$gini_cut, rf$mtry, rf$oob))

  sv <- sel_svmrfe(X, y, seed = PARAM$seed, tune = TRUE)
  fwrite(data.table(rank = seq_along(sv$rank), cpg = sv$rank, cv_error_at_k = sv$curve$err), file.path(DIR$tab, sprintf("svmrfe_rank_%s_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: SVM-RFE selected %d/%d (tuned cost=%s; CV-optimal size %d, error %.3f)", SEX_LABEL, length(sv$selected), ncol(X), sv$cost, sv$curve$best, sv$curve$besterr))

  votes <- vote_table(las$selected, rf$selected, sv$selected)
  data("probe.features", package = "ChAMPdata", envir = environment())
  pf <- get("probe.features")
  gene_of <- ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))
  votes[, gene := gene_of]
  setorder(votes, -n_votes, cpg)
  fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s_moduledmr.csv", SEX_LABEL)))
  fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s_moduledmr.csv", SEX_LABEL)))
  summ <- data.table(method = c("LASSO", "RandomForest", "SVM-RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                     n_selected = c(length(las$selected), length(rf$selected), length(sv$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                     n_input = ncol(X), n_train = nrow(X))
  fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s_moduledmr.csv", SEX_LABEL)))
  log(sprintf("%s: module x DMR-fed majority panel = %d CpGs | consensus = %d", SEX_LABEL, sum(votes$n_votes >= 2), sum(votes$n_votes == 3)))

  saveRDS(list(lasso = las, rf = list(selected = rf$selected, importance = rf$importance, mtry = rf$mtry, oob = rf$oob), svm = sv, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
          file.path(DIR$proc, sprintf("fs_objects_%s_moduledmr.rds", SEX_LABEL)))
  invisible(votes)
}
run_sex("F", "female", F$split_female_rds, "blue_module_x_dmr_common_probes_female.csv")
run_sex("M", "male",   F$split_male_rds,   "darkgrey_module_x_dmr_common_probes_male.csv")
log("DONE")
