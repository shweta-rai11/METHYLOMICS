#!/usr/bin/env Rscript
# =============================================================================
# 14_feature_selection_lbr_moduledmr_pooled.R -- both-sex ("combined") counterpart of
# 10_feature_selection_lbr_moduledmr.R: LASSO + Boruta + RFE on the module x DMR pool.
#
# Candidate pool: the UNION of the two sex-specific module x DMR convergence sets (female blue
# module x DMR, 864 CpGs; male darkgrey module x DMR, 733 CpGs; 70 shared, so 1,527 unique CpGs),
# read from moduledmr_pooled_candidate_pool.csv written by 12_feature_selection_moduledmr_pooled.R.
# Everything else repeats 10 line for line: training fold only (the saved 70/30 split of each sex,
# taken together: 483 samples), M-values residualised on age, smoking and the six non-reference
# cell-type fractions plus, as in 12, sex (build_feature_matrix(extra = "sex")), then
#   LASSO   100 repeats of 10-fold CV, lambda.min, kept when selected in >= 50%
#   Boruta  maxRuns 200, ntree 500, "Confirmed" only
#   RFE     caret::rfe, random-forest wrapper, 15 log-spaced subset sizes, 10-fold CV
#   panel   CpGs selected by >= 2 of the 3 selectors; consensus = all three
# RFE dominates the run time (about 2 h for 483 x 1,527; the female run of script 10, 345 x 864,
# took 33 min). ChAMPdata is loaded after the RFE step (BiocGenerics masks sort()/unique(), which
# caret::rfe needs; see the header of script 10).
# Also saves the Boruta and RFE diagnostics that 13 saves for the single-sex runs. The LASSO CV
# curve and coefficient path of the combined figure are the ones 12 wrote
# (lasso_cv_curve / lasso_path _pooled_moduledmr.csv): same matrix, same seeds; the selection
# frequencies of the two designs are compared below and must be identical.
# Purely additive: "pooled_lbr_moduledmr" suffix on every output.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
DIR$tab <- file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE", "TABLE")
SFX <- "pooled_lbr_moduledmr"

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

split_dt <- rbind(as.data.table(readRDS(F$split_female_rds)), as.data.table(readRDS(F$split_male_rds)))
ph <- droplevels(pheno[split_dt[fold == "train"], on = "gsm"])
log(sprintf("pooled training fold n=%d (%s); sex %s", nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", "),
            paste(names(table(ph$sex)), table(ph$sex), sep = "=", collapse = ", ")))

pool <- fread(fs_tab("moduledmr_pooled_candidate_pool.csv"))
cpgs <- pool$cpg[pool$cpg %in% rownames(beta)]
log(sprintf("candidate pool: %d unique module x DMR CpGs, %d present in the beta matrix", nrow(pool), length(cpgs)))
X <- build_feature_matrix(beta, ph, cpgs, extra = "sex"); y <- ph$group
log(sprintf("feature matrix %d x %d", nrow(X), ncol(X)))

las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s.csv", SFX)))
log(sprintf("LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", length(las$selected), ncol(X)))
old <- fread(fs_tab("lasso_selection_frequency_pooled_moduledmr.csv"))
stopifnot("LASSO frequencies differ from the LASSO/RF/SVM-RFE design's pooled run" = isTRUE(all.equal(las$freq[order(cpg)], old[order(cpg)])))
log("CHECK LASSO selection frequencies identical to lasso_selection_frequency_pooled_moduledmr.csv")

bo <- sel_boruta(X, y, seed = PARAM$seed)
fwrite(bo$decision, file.path(DIR$tab, sprintf("boruta_decision_%s.csv", SFX)))
fwrite(as.data.table(Boruta::attStats(bo$boruta), keep.rownames = "cpg")[order(-medianImp)], file.path(DIR$tab, sprintf("boruta_importance_%s.csv", SFX)))
fwrite(as.data.table(bo$boruta$ImpHistory)[, .(shadowMax, shadowMean, shadowMin)][, lapply(.SD, median, na.rm = TRUE)], file.path(DIR$tab, sprintf("boruta_shadow_%s.csv", SFX)))
log(sprintf("Boruta confirmed %d/%d (%d tentative)", length(bo$selected), ncol(X), length(bo$tentative)))

rfe_res <- sel_rfe(X, y, seed = PARAM$seed)
fwrite(rfe_res$profile, file.path(DIR$tab, sprintf("rfe_profile_%s.csv", SFX)))
vi <- caret::varImp(rfe_res$rfe)
fwrite(data.table(cpg = rownames(vi), importance = vi$Overall)[order(-importance)], file.path(DIR$tab, sprintf("rfe_importance_%s.csv", SFX)))
log(sprintf("RFE selected %d/%d (caret::rfe, RF wrapper, optimal size=%d)", length(rfe_res$selected), ncol(X), rfe_res$optsize))

votes <- vote_table_lbr(las$selected, bo$selected, rfe_res$selected)
suppressMessages(library(ChAMPdata))   ## after the RFE step, see header
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
votes[, gene := ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))]
setorder(votes, -n_votes, cpg)
fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s.csv", SFX)))
fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s.csv", SFX)))
summ <- data.table(method = c("LASSO", "Boruta", "RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                   n_selected = c(length(las$selected), length(bo$selected), length(rfe_res$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                   n_input = ncol(X), n_train = nrow(X))
fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s.csv", SFX)))
log(sprintf("pooled module x DMR majority panel (LBR) = %d CpGs | consensus = %d", sum(votes$n_votes >= 2), sum(votes$n_votes == 3)))
saveRDS(list(lasso = las, boruta = list(selected = bo$selected, tentative = bo$tentative), rfe = rfe_res, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
        file.path(DIR$proc, sprintf("fs_objects_%s.rds", SFX)))
log("DONE")
