#!/usr/bin/env Rscript
# =============================================================================
# 22_interaction_panel_external_male.R -- alternative male biomarker
# construction: the sex x methylation INTERACTION panel (03_DIFFERENTIAL_
# METHYLATION/TABLE/gene_panel_interaction.csv, 16 CpGs, fdr_bacon<0.05 for
# a sex-by-RA interaction term), in place of the sex-STRATIFIED majority-
# vote panel. This is a conceptually different definition of "sex-specific
# biomarker": the majority-vote panel (09_FEATURE_SELECTION) asks "which
# CpGs predict RA within males", selected and trained on males only, with
# no reference to whether the female association differs. The interaction
# panel instead asks "which CpGs' RA association differs BY sex" (a formal
# sex x disease interaction test run on the pooled cohort, 03_DIFFERENTIAL_
# METHYLATION) -- arguably the more defensible definition of a genuinely
# SEX-SPECIFIC (rather than merely sex-stratified) biomarker, and one this
# chapter identified but never carried into the diagnostic-classifier stage.
#
# DESIGN CHOICE, stated explicitly: this script still trains and evaluates
# on the MALE stratum only (GSE42861 train/internal-test, E-MTAB-6988
# external), for direct comparability with every other panel construction
# in this stage (05/16, 07/17, 20, 21). It does not fit a single pooled-sex
# model with an explicit interaction term -- that is a materially larger
# methodological change (a unified two-sex model) and is left as a further
# extension, not attempted here. What is tested here is narrower and
# cheaper to interpret: do the CpGs THAT THE INTERACTION TEST FLAGGED
# discriminate RA within males specifically, when trained and externally
# tested the same way as every other candidate panel in this stage.
#
# All 16 interaction-significant CpGs are used (not restricted to
# dominant_sex=="M"): a CpG whose male-dominant effect direction differs
# from its female-dominant counterpart is still a candidate for male
# discrimination if its male-specific magnitude (dbeta_male) is
# non-trivial, and restricting to dominant_sex=="M" a priori would drop
# CpGs before ever testing them, contradicting the point of testing this
# panel construction on its own terms.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)
eps <- 1e-6

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. interaction panel --------------------------------------------------------
gpi <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))
panel <- gpi$cpg
log(sprintf("sex-interaction panel: %d CpGs (fdr_bacon<0.05 for RA x sex interaction): %s",
            length(panel), paste(sprintf("%s/%s", panel, ifelse(is.na(gpi$gene) | gpi$gene == "", "?", gpi$gene)), collapse = ", ")))

## ---- 2. internal (GSE42861) train/internal-test (male stratum), genome-wide --
## raw beta, granulocyte-adjusted for this specific CpG set (see helper header) --
li <- load_internal_male_cpgset(panel)
m_panel <- li$M_adj; present_panel <- li$present; ph <- li$ph; train_idx <- li$train_idx
missing_panel <- setdiff(panel, present_panel)
if (length(missing_panel) > 0) log(sprintf("WARNING: %d interaction-panel CpG(s) not in GSE42861's genome-wide beta matrix (likely dropped during probe filtering, e.g. cross-hybridising/SNP-overlap probes -- excluded, not imputed): %s",
                                            length(missing_panel), paste(missing_panel, collapse = ", ")))
X_all <- as.data.frame(t(m_panel)); colnames(X_all) <- present_panel
y_all <- ph$group

X_train <- X_all[train_idx, , drop = FALSE]; y_train <- y_all[train_idx]
X_itest <- X_all[-train_idx, , drop = FALSE]; y_itest <- y_all[-train_idx]
log(sprintf("train n=%d, internal test n=%d, %d/%d panel CpGs present", nrow(X_train), nrow(X_itest), length(present_panel), length(panel)))

## ---- 3. external (E-MTAB-6988) --------------------------------------------------
extfb <- readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
present_ext <- intersect(present_panel, rownames(extfb$beta))
missing_ext <- setdiff(present_panel, rownames(extfb$beta))
if (length(missing_ext) > 0) log(sprintf("WARNING: %d panel CpG(s) absent from E-MTAB-6988: %s", length(missing_ext), paste(missing_ext, collapse = ", ")))
m_ext <- log2(pmin(pmax(extfb$beta[present_panel[present_panel %in% rownames(extfb$beta)], , drop = FALSE], eps), 1 - eps) /
              (1 - pmin(pmax(extfb$beta[present_panel[present_panel %in% rownames(extfb$beta)], , drop = FALSE], eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext)); colnames(X_ext) <- rownames(m_ext)
for (mc in missing_ext) X_ext[[mc]] <- 0   # same "fill with 0 on already-M-value scale, biases toward null not away from it" convention as 16_external_male_emtab6988_validation.R
X_ext <- X_ext[, present_panel, drop = FALSE]
y_ext <- extfb$pheno$group
fam_ext <- extfb$pheno$family_id
log(sprintf("external (E-MTAB-6988) n=%d (%s), %d families",
            nrow(X_ext), paste(names(table(y_ext)), table(y_ext), sep = "=", collapse = ", "), uniqueN(fam_ext)))

## ---- 4. fit + evaluate (multi-feature: glmnet-based logreg slot, see helper) ---
fits <- fit_panel_algorithms(X_train, y_train)
results <- eval_panel_train_itest_ext(fits, X_train, y_train, X_itest, y_itest, X_ext, y_ext, fam_ext)
setorder(results, -external_test_auc)
fwrite(results, file.path(DIR$tab, "diagnostic_interaction_panel_male_auc.csv"))
print(results)
log(sprintf("SUMMARY: sex-interaction-panel (%d CpGs) male external AUC range=[%.3f, %.3f], median=%.3f across %d algorithms",
            length(present_panel), min(results$external_test_auc, na.rm = TRUE), max(results$external_test_auc, na.rm = TRUE),
            median(results$external_test_auc, na.rm = TRUE), nrow(results)))
log("DONE.")
