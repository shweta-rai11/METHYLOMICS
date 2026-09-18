#!/usr/bin/env Rscript
# =============================================================================
# 20_wgcna_eigengene_external_male.R -- alternative male biomarker
# construction: a WGCNA module eigengene (one PC1 summary score per sample)
# in place of the 09_FEATURE_SELECTION majority-vote CpG panel, motivated by
# the combined-panel external-validation diagnosis (16_..., 18_...R): the
# panel's CpG-CpG correlation structure does not transfer to E-MTAB-6988,
# which per-feature standardization cannot fix (Section 2.GG update,
# 2026-09-16). An eigengene is a correlation-structure summary BY
# CONSTRUCTION (it IS the co-methylation module's dominant axis), so it is
# worth testing directly, rather than assuming it inherits the same
# failure mode.
#
# MODULE CHOICE -- stated explicitly, not assumed: module_trait_male.csv and
# module_assignment_male.csv (both from 06_WGCNA/SCRIPT/01_wgcna_sexstratified.R,
# mutually consistent, same run) report NO male module reaching FDR<0.05
# (METHODS_wgcna_sexstratified.md: "No male modules were tested [for the
# DMP/DMR panel enrichment], since no male module reached the FDR<0.05
# threshold"). This script therefore does NOT claim to use a validated
# disease module; it uses the best-available small, tractable module by
# nominal p (skyblue3: 22 CpGs, cor_RA=0.233, p_RA=0.0059, FDR=0.118),
# deliberately over the nominally-more-significant but 8454-CpG turquoise
# module (p_RA=0.0023, FDR=0.093), because a module that large is
# functionally indistinguishable from a whole-network first principal
# component and defeats the purpose of testing a SPECIFIC co-methylation
# signal. NOTE: 06_WGCNA/TABLE/wgcna_hub_cpgs_male_darkgrey_module.csv
# (from a separate, newer script, 02_module_preservation_hubs.R) reports a
# "darkgrey" module with 9865 CpGs, inconsistent with module_assignment_
# male.csv's own darkgrey (32 CpGs) -- WGCNA module colours are NOT stable
# identifiers across independent network-construction runs, so that file is
# deliberately not used here; module_trait_male.csv + module_assignment_
# male.csv (same run, mutually consistent) are used instead.
#
# EIGENGENE RECOMPUTED FROM SCRATCH, not read from 06_WGCNA's saved values:
# the original WGCNA eigengene was computed on age+smoking+celltype-
# adjusted residuals (resid_male_sva.rds), which cannot be reproduced in
# E-MTAB-6988 (no age/smoking metadata -- the same reason 10_DIAGNOSTIC_
# CLASSIFICATION uses raw/celltype-adjusted-only M-values throughout,
# Section 2.GG.1). The eigengene here is therefore recomputed as PC1 (prcomp,
# centred+scaled) of the module's member-CpG M-values from the SAME
# celltype-adjusted-only internal data used by the rest of this stage
# (gse42861_internal_panel_celltype_adjusted.rds), using TRAINING-SPLIT-ONLY
# loadings/center/scale applied unchanged to internal test and (separately)
# to E-MTAB-6988 -- this is a standard out-of-sample PCA projection, not a
# refit on new data. What is reused from 06_WGCNA is only the module
# DEFINITION (which CpGs belong together), not its original eigengene
# values.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)
eps <- 1e-6

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. module definition (consistent module_trait/module_assignment pair) ----
mt <- fread(file.path(ROOT, "06_WGCNA", "TABLE", "module_trait_male.csv"))
MODULE <- "skyblue3"
log(sprintf("male WGCNA module chosen: %s (cor_RA=%.3f, p_RA=%.4f, FDR=%.3f) -- see header for why not turquoise (larger, nominally more significant)",
            MODULE, mt[module == MODULE, cor_RA], mt[module == MODULE, p_RA], mt[module == MODULE, fdr_RA]))
ma <- fread(file.path(ROOT, "06_WGCNA", "TABLE", "module_assignment_male.csv"))
module_cpgs <- ma[module == MODULE, cpg]
log(sprintf("module %s: %d member CpGs", MODULE, length(module_cpgs)))

## ---- 2. internal (GSE42861) train/internal-test, genome-wide raw beta, -------
## granulocyte-adjusted for this specific CpG set (see helper header: the
## panel-only gse42861_internal_panel_celltype_adjusted.rds does not
## contain these CpGs) --------------------------------------------------------
li <- load_internal_male_cpgset(module_cpgs)
m_mod <- li$M_adj; present_module_cpgs <- li$present; ph <- li$ph; train_idx <- li$train_idx
log(sprintf("%d/%d module CpGs present in GSE42861's genome-wide beta matrix", length(present_module_cpgs), length(module_cpgs)))

## ---- 3. eigengene = PC1 of module CpGs, TRAINING-derived loadings/center/scale --
m_train_mat <- t(m_mod[, train_idx, drop = FALSE])   # samples x CpGs
pc <- prcomp(m_train_mat, center = TRUE, scale. = TRUE)
pc1_loadings <- pc$rotation[, 1]; pc1_center <- pc$center; pc1_scale <- pc$scale
project_pc1 <- function(m_mat_samples_x_cpgs) {
  scaled <- sweep(sweep(m_mat_samples_x_cpgs, 2, pc1_center, "-"), 2, pc1_scale, "/")
  as.numeric(scaled %*% pc1_loadings)
}
eg_train <- project_pc1(m_train_mat)
eg_itest <- project_pc1(t(m_mod[, -train_idx, drop = FALSE]))
# orient sign so higher eigengene = higher mean module methylation (a fixed,
# reproducible convention, not dependent on prcomp's arbitrary sign)
if (cor(eg_train, colMeans(m_mod[, train_idx, drop = FALSE])) < 0) {
  pc1_loadings <- -pc1_loadings; eg_train <- -eg_train; eg_itest <- -eg_itest
}
X_train <- data.frame(eigengene = eg_train); y_train <- ph$group[train_idx]
X_itest <- data.frame(eigengene = eg_itest); y_itest <- ph$group[-train_idx]
log(sprintf("eigengene explains %.1f%% of module variance (PC1); train n=%d, internal test n=%d",
            100 * summary(pc)$importance[2, 1], nrow(X_train), nrow(X_itest)))

## ---- 4. external (E-MTAB-6988), same TRAINING-derived projection -------------
extfb <- readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
present_ext <- intersect(present_module_cpgs, rownames(extfb$beta))
log(sprintf("%d/%d training module CpGs present in E-MTAB-6988", length(present_ext), length(present_module_cpgs)))
stopifnot("module CpGs missing from E-MTAB-6988 would require projecting with a reduced loading set -- not implemented, fail loudly instead" =
            length(present_ext) == length(present_module_cpgs))
m_ext_mod <- log2(pmin(pmax(extfb$beta[present_module_cpgs, ], eps), 1 - eps) / (1 - pmin(pmax(extfb$beta[present_module_cpgs, ], eps), 1 - eps)))
eg_ext <- project_pc1(t(m_ext_mod))
X_ext <- data.frame(eigengene = eg_ext)
y_ext <- extfb$pheno$group
fam_ext <- extfb$pheno$family_id
log(sprintf("external (E-MTAB-6988) n=%d (%s), %d families", nrow(X_ext),
            paste(names(table(y_ext)), table(y_ext), sep = "=", collapse = ", "), uniqueN(fam_ext)))

## ---- 5. fit + evaluate (single-feature: glm-based logreg slot, see helper) -----
fits <- fit_panel_algorithms(X_train, y_train)
results <- eval_panel_train_itest_ext(fits, X_train, y_train, X_itest, y_itest, X_ext, y_ext, fam_ext)
setorder(results, -external_test_auc)
fwrite(results, file.path(DIR$tab, "diagnostic_wgcna_eigengene_male_auc.csv"))
print(results)
log(sprintf("SUMMARY: WGCNA-eigengene (module %s) male external AUC range=[%.3f, %.3f], median=%.3f across %d algorithms",
            MODULE, min(results$external_test_auc, na.rm = TRUE), max(results$external_test_auc, na.rm = TRUE),
            median(results$external_test_auc, na.rm = TRUE), nrow(results)))
log("DONE.")
