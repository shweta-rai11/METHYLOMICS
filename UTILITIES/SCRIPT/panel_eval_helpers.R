#!/usr/bin/env Rscript
# =============================================================================
# panel_eval_helpers.R -- panel definitions and data loaders for the eight
# diagnostic pipelines evaluated by 10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/
# 52_panel_eval.R. Purely additive: nothing here changes diagnostic_eval_
# helpers.R or any existing script. Sourced after config.R and
# diagnostic_eval_helpers.R.
#
# Pipeline numbering follows the diagnostic results outline (diagnostic.md):
#   p1  module x DMR pool, majority-vote panel (84 F / 54 M)        female, male
#   p2  MR-prioritised, majority-vote panel (7 F / 5 M)             female, male
#   p3  16 sex x RA interaction CpGs (no SVs), fitted per sex        female, male
#   p4  CpGs of the 7 combined-model (both sexes pooled) DMRs        female, male
#   p5  the 16 interaction CpGs split by dominant sex: the 9 female-dominant
#       CpGs fitted in females, the 7 male-dominant CpGs fitted in males  female, male
#   p6  the 7 female SV-adjusted DMP CpGs                            female
#   p7  the 17 combined-model SV-adjusted DMP CpGs, both sexes       pooled
#   p8  CellDMC cell-type-specific panel (11 F / 5 M)                female, male
#   p9  Mendelian-randomisation-prioritised CpGs, NO feature selection: every CpG with
#       MR FDR < 0.05 in the stratum (14 F / 15 M), pooled = their union (27)    female, male, pooled
# Added 2026-09-19 (p10): module x DMR pool, CONSENSUS panel = the CpGs picked by all three selectors (LASSO, random forest and
#   SVM-RFE): 11 F / 0 M / 8 pooled. Male has no such CpG (male LASSO keeps none), so p10 is female and pooled only.
# Added 2026-09-20 (p11, p12): the module x DMR pool again, but selected by LASSO + Boruta + RFE (09b_FEATURE_SELECTION_LASSO_BORUTA_RFE/SCRIPT/10, 14) instead of
#   LASSO + random forest + SVM-RFE. p11 = majority-vote panel (>= 2 of 3; 17 F / 13 M), p12 = CpGs picked by all three (4 F / 0 M); the
#   combined (pooled) panels come from script 14. p11 mirrors p1, p12 mirrors p10 (male has no p12 model).
# Added 2026-09-20 (p13-p15, female only): the CpGs kept by ONE selector of the LASSO / Boruta / RFE design, module x DMR pool:
#   p13 LASSO only (16), p14 Boruta only (29), p15 RFE only (18); together with p11 (>= 2 of 3, 17) and p12 (all three, 4) they are the five
#   female panels compared in 10_DIAGNOSTIC_CLASSIFICATION/FIGURE/6_modDMR_LBR/FEMALE.
# Added 2026-09-20 (male p14, p15): the same five-panel comparison for males (FIGURE/6_modDMR_LBR/MALE). Male LASSO keeps 0 CpGs (p13 male) and no CpG
#   is picked by all three selectors (p12 male), so neither can be fitted; male RFE keeps all 733 pool CpGs (p15 male), Boruta 13 (p14 male), p11 male = the same 13.
# Added 2026-09-19 (both-sex "combined" figures): p1 pooled = majority-vote panel selected from the
# 1,527 unique CpGs of the union of the female and male module x DMR pools (09/SCRIPT/12); p5 pooled =
# all 16 interaction CpGs in one model fitted in both sexes (the earlier pooled p5 run, archived
# 2026-09-19, used this same definition and runner).
#
# Every stratum uses the same feature representation as the rest of the
# chapter's diagnostic stage: raw M-values with the per-CpG granulocyte-fraction
# adjustment (M ~ Neutro + Eosino, fitted component subtracted), the saved
# 70/30 split (F$split_*_rds) for train / internal test, and external cohorts
# GSE111942 (female PBMC) and E-MTAB-6988 (whole-blood twins).
# =============================================================================

PIPE_STRATA <- list(p1 = c("female", "male", "pooled"), p2 = c("female", "male"), p3 = c("female", "male"), p4 = c("female", "male"),
                    p5 = c("female", "male", "pooled"), p6 = "female", p7 = "pooled", p8 = c("female", "male"), p9 = c("female", "male", "pooled"), p10 = c("female", "pooled"),
                    p11 = c("female", "male", "pooled"), p12 = c("female", "pooled"),
                    p13 = "female", p14 = c("female", "male"), p15 = c("female", "male"))
## p9 uses beta_raw, not the panel-only "frozen" file, which holds 11 CpGs and so covers only 11 of the 27 MR CpGs
PIPE_SOURCE <- c(p1 = "beta_raw", p2 = "frozen", p3 = "beta_raw", p4 = "beta_raw", p5 = "beta_raw", p6 = "beta_raw", p7 = "beta_raw", p8 = "beta_raw", p9 = "beta_raw", p10 = "beta_raw", p11 = "beta_raw", p12 = "beta_raw", p13 = "beta_raw", p14 = "beta_raw", p15 = "beta_raw")

get_panel <- function(pipe, stratum) {
  ft <- function(...) file.path(ROOT, ...)
  switch(pipe,
    p1 = fread(fs_tab(sprintf("ensemble_votes_%s_moduledmr.csv", stratum)))[n_votes >= 2, cpg],
    p2 = fread(fs_tab(sprintf("ensemble_votes_%s.csv", stratum)))[n_votes >= 2, cpg],
    p3 = fread(ft("03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))$cpg,
    p5 = { g <- fread(ft("03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv")); if (stratum == "pooled") g$cpg else g[dominant_sex == c(female = "F", male = "M")[[stratum]], cpg] },
    p9 = { mr <- function(s) fread(ft("08_MENDELIAN_RANDOMISATION", "TABLE", sprintf("MR_causal_FDR_%s.csv", s)))[FDR_stratum < 0.05, cpg]
           if (stratum == "pooled") union(mr("female"), mr("male")) else mr(stratum) },
    p4 = { d <- fread(ft("05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmrff_combined_significant.csv")); unique(unlist(strsplit(d$cpgs, ";"))) },
    p6 = fread(ft("04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "gene_panel_female.csv"))$cpg,
    p7 = fread(ft("04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "DMP_COMBINED_SVA.csv"))$probe_id,
    p8 = fread(fs_tab(sprintf("ensemble_votes_%s_celldmc.csv", stratum)))[n_votes >= 3, cpg],
    p10 = fread(fs_tab(sprintf("ensemble_votes_%s_moduledmr.csv", stratum)))[n_votes == 3, cpg],
    p11 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[n_votes >= 2, cpg],
    p12 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[n_votes == 3, cpg],
    p13 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[in_LASSO == TRUE, cpg],
    p14 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[in_Boruta == TRUE, cpg],
    p15 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[in_RFE == TRUE, cpg],
    stop("unknown pipeline ", pipe))
}

## Internal GSE42861 stratum: female, male or pooled (both sexes, one adjustment fit across all samples).
## source = "beta_raw": genome-wide GEO betas, adjustment applied here (as load_internal_*_cpgset).
## source = "frozen":   the panel-only, already granulocyte-adjusted Noob file used by the MR-panel scripts 04/05/23/25.
load_internal_stratum <- function(cpg_set, stratum, source = "beta_raw") {
  pheno_ct <- as.data.table(if (source == "frozen") readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))$pheno else readRDS(F$pheno_celltype_rds))
  keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
  pheno_ct <- pheno_ct[keep_smoke]; pheno_ct[, group := factor(group, levels = c("Control", "RA"))]
  ph <- if (stratum == "pooled") copy(pheno_ct) else droplevels(pheno_ct[sex == c(female = "F", male = "M")[[stratum]]])
  eps <- 1e-6
  if (source == "frozen") {
    b <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))$beta
    stopifnot(all(cpg_set %in% rownames(b)))
    present <- cpg_set; bc <- pmin(pmax(b[present, ph$gsm, drop = FALSE], eps), 1 - eps)
    M_adj <- log2(bc / (1 - bc))
  } else {
    b <- readRDS(F$beta_rds)
    present <- intersect(cpg_set, rownames(b))
    bc <- pmin(pmax(b[present, ph$gsm, drop = FALSE], eps), 1 - eps)
    rm(b); invisible(gc())
    M <- log2(bc / (1 - bc)); M_adj <- M
    for (i in seq_len(nrow(M))) {
      cf <- coef(lm(M[i, ] ~ ph$Neutro + ph$Eosino))
      M_adj[i, ] <- M[i, ] - cf[2] * ph$Neutro - cf[3] * ph$Eosino
    }
  }
  sp <- rbind(as.data.table(readRDS(F$split_female_rds)), as.data.table(readRDS(F$split_male_rds)))
  fold <- sp$fold[match(ph$gsm, sp$gsm)]; stopifnot(!anyNA(fold))
  list(M_adj = M_adj, present = present, ph = ph, train_idx = which(fold == "train"))
}

## External cohorts for a stratum. Each element: M (panel x samples, NA where the probe is absent), y, fam, sex.
external_sets <- function(stratum, panel) {
  eps <- 1e-6
  mk <- function(beta, group, fam, sex) {
    present <- intersect(panel, rownames(beta))
    b <- pmin(pmax(beta[present, , drop = FALSE], eps), 1 - eps)
    M <- matrix(NA_real_, nrow = length(panel), ncol = ncol(b), dimnames = list(panel, colnames(b)))
    M[present, ] <- log2(b / (1 - b))
    list(M = M, y = as.character(group), fam = fam, sex = sex, missing = setdiff(panel, present))
  }
  out <- list()
  if (stratum %in% c("female", "pooled")) {
    g <- readRDS(file.path(DIR$proc, "gse111942_external_fullbeta.rds"))
    out[["GSE111942"]] <- mk(g$beta, g$pheno$group, NULL, rep("F", ncol(g$beta)))
  }
  em_f <- if (stratum %in% c("female", "pooled")) readRDS(file.path(DIR$proc, "emtab6988_external_female_fullbeta.rds"))
  em_m <- if (stratum %in% c("male", "pooled")) readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
  parts <- Filter(Negate(is.null), list(em_f, em_m))
  present_rows <- Reduce(intersect, lapply(parts, function(e) rownames(e$beta)))
  beta <- do.call(cbind, lapply(parts, function(e) e$beta[present_rows, , drop = FALSE]))
  ph <- rbindlist(lapply(parts, function(e) as.data.table(e$pheno)[, .(group, family_id, sex_km)]))
  out[["E-MTAB-6988"]] <- mk(beta, ph$group, as.character(ph$family_id), ph$sex_km)
  out
}

## Fixed-direction univariate AUC: the direction (RA higher or lower) is read off the training fold only, so a CpG whose
## direction reverses in a test set scores below 0.5 instead of being flipped to look better.
univariate_auc <- function(x, y, dir) {
  ok <- !is.na(x)
  if (!any(ok) || length(unique(y[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(factor(y[ok], levels = c("Control", "RA")), dir * x[ok], levels = c("Control", "RA"), direction = "<", quiet = TRUE)))
}
