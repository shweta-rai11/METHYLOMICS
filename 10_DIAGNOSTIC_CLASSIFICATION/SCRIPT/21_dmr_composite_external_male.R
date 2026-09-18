#!/usr/bin/env Rscript
# =============================================================================
# 21_dmr_composite_external_male.R -- alternative male biomarker
# construction: a single composite score (mean M-value across a DMR's
# constituent CpGs) for the top male DMR, GNAS (05_DIFFERENTIALLY_
# METHYLATED_REGIONS/TABLE/biomarker_panel_male.csv: 66 CpGs, dmr_fdr=
# 0.0004 -- far the most significant of the 45 DMRs in that table; most of
# the rest share one of 3 tied dmr_fdr values, 0.021/0.036/0.044, an
# artifact of the underlying Stouffer/smoothed-FDR method's precision, not
# of the biology), in place of the majority-vote CpG panel.
# Averaging across a region's CpGs is the standard DMR-composite convention
# (not PC1/eigengene, unlike 20_wgcna_eigengene_external_male.R -- a
# co-methylation MODULE's dominant axis and a physically contiguous DMR's
# mean signal are different constructs with different standard summaries in
# the literature, and this script deliberately uses the DMR-appropriate one
# rather than reusing 20_...R's PCA approach for consistency's sake).
#
# GNAS was never touched by 09_FEATURE_SELECTION or 10_DIAGNOSTIC_
# CLASSIFICATION until this script -- the DMR panel and the majority-vote
# CpG panel are two independent lines of evidence produced by different
# stages (05_DIFFERENTIALLY_METHYLATED_REGIONS vs 09_FEATURE_SELECTION) that
# were never previously tested against an external cohort.
#
# No residual-adjustment mismatch to resolve here (unlike WGCNA's original
# eigengene, 20_...R header): dmr_male_full.csv/biomarker_panel_male.csv
# were themselves derived from the celltype-adjusted-only internal pipeline
# already used throughout this stage, so the composite score constructed
# here (mean M-value across the region's CpGs, celltype-adjusted-only data)
# is on the same footing as the DMR discovery analysis itself.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)
eps <- 1e-6

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. DMR definition ----------------------------------------------------------
bp <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "biomarker_panel_male.csv"))
dmr_summary <- bp[, .N, by = .(gene, dmr_fdr)][order(dmr_fdr)]
log(sprintf("male DMR panel (biomarker_panel_male.csv), %d regions, top 10 by dmr_fdr:", nrow(dmr_summary))); print(head(dmr_summary, 10))
TOP_DMR_GENE <- dmr_summary$gene[1]
dmr_cpgs <- bp[gene == TOP_DMR_GENE, cpg]
log(sprintf("top DMR chosen: %s (%d CpGs, dmr_fdr=%.2e)", TOP_DMR_GENE, length(dmr_cpgs), dmr_summary$dmr_fdr[1]))

## ---- 2. internal (GSE42861) train/internal-test, genome-wide raw beta, -------
## granulocyte-adjusted for this specific CpG set (see helper header) ---------
li <- load_internal_male_cpgset(dmr_cpgs)
m_dmr <- li$M_adj; present_dmr_cpgs <- li$present; ph <- li$ph; train_idx <- li$train_idx
log(sprintf("%d/%d DMR CpGs present in GSE42861's genome-wide beta matrix", length(present_dmr_cpgs), length(dmr_cpgs)))
composite_all <- colMeans(m_dmr)   # mean M-value across the region's CpGs, per sample

X_train <- data.frame(dmr_composite = composite_all[train_idx]); y_train <- ph$group[train_idx]
X_itest <- data.frame(dmr_composite = composite_all[-train_idx]); y_itest <- ph$group[-train_idx]
log(sprintf("train n=%d, internal test n=%d", nrow(X_train), nrow(X_itest)))

## ---- 3. external (E-MTAB-6988) --------------------------------------------------
extfb <- readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
present_ext <- intersect(present_dmr_cpgs, rownames(extfb$beta))
log(sprintf("%d/%d DMR CpGs present in E-MTAB-6988", length(present_ext), length(present_dmr_cpgs)))
m_ext_dmr <- log2(pmin(pmax(extfb$beta[present_ext, ], eps), 1 - eps) / (1 - pmin(pmax(extfb$beta[present_ext, ], eps), 1 - eps)))
X_ext <- data.frame(dmr_composite = colMeans(m_ext_dmr))
y_ext <- extfb$pheno$group
fam_ext <- extfb$pheno$family_id
log(sprintf("external (E-MTAB-6988) n=%d (%s), %d families, composite built from %d/%d region CpGs (missing ones simply excluded from the mean, not imputed)",
            nrow(X_ext), paste(names(table(y_ext)), table(y_ext), sep = "=", collapse = ", "), uniqueN(fam_ext),
            length(present_ext), length(present_dmr_cpgs)))

## ---- 4. fit + evaluate -----------------------------------------------------------
fits <- fit_panel_algorithms(X_train, y_train)
results <- eval_panel_train_itest_ext(fits, X_train, y_train, X_itest, y_itest, X_ext, y_ext, fam_ext)
setorder(results, -external_test_auc)
fwrite(results, file.path(DIR$tab, "diagnostic_dmr_composite_male_auc.csv"))
print(results)
log(sprintf("SUMMARY: DMR-composite (%s, %d CpGs) male external AUC range=[%.3f, %.3f], median=%.3f across %d algorithms",
            TOP_DMR_GENE, length(present_dmr_cpgs), min(results$external_test_auc, na.rm = TRUE), max(results$external_test_auc, na.rm = TRUE),
            median(results$external_test_auc, na.rm = TRUE), nrow(results)))
log("DONE.")
