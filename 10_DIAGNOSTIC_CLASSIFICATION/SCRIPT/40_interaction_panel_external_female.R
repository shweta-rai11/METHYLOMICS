#!/usr/bin/env Rscript
# =============================================================================
# 40_interaction_panel_external_female.R -- female counterpart of
# 22_interaction_panel_external_male.R: the same 16-CpG sex x RA
# interaction panel (03_DIFFERENTIAL_METHYLATION/TABLE/gene_panel_
# interaction.csv, fdr_bacon<0.05 for a sex-by-RA interaction term; 9
# female-dominant, 7 male-dominant CpGs), trained and evaluated on the
# FEMALE stratum this time (GSE42861 train/internal-test, external test on
# BOTH GSE111942 and the female subset of E-MTAB-6988 -- the same two
# cohorts every other female panel construction in this chapter is checked
# against, Sections 3.4.3b/3.4.5-3.4.6). All 16 CpGs are used, not just the
# 9 female-dominant ones, for the same reason 22_ uses all 16 for males:
# restricting a priori to dominant_sex=="F" would drop CpGs before ever
# testing them, contradicting the point of testing this panel construction
# (whichever CpGs the interaction TEST flagged, regardless of which sex the
# interaction happened to be labelled dominant in) on its own terms.
#
# Together with 22_'s male results (diagnostic_interaction_panel_male_
# auc.csv, already computed), this forms Pipeline 3 (Section 3.4.3c): a
# third, independent definition of "sex-specific panel", built from the
# formal sex x disease interaction test rather than from either sex-
# stratified feature-selection pipeline (Pipeline 1/no-MR, Pipeline 2/MR-
# filtered).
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
log(sprintf("sex-interaction panel: %d CpGs (fdr_bacon<0.05 for RA x sex interaction; %d female-dominant, %d male-dominant)",
            length(panel), sum(gpi$dominant_sex == "F"), sum(gpi$dominant_sex == "M")))

## ---- 2. internal (GSE42861) train/internal-test (female stratum) ---------------
li <- load_internal_female_cpgset(panel)
m_panel <- li$M_adj; present_panel <- li$present; ph <- li$ph; train_idx <- li$train_idx
missing_panel <- setdiff(panel, present_panel)
if (length(missing_panel) > 0) log(sprintf("WARNING: %d interaction-panel CpG(s) not in GSE42861's genome-wide beta matrix: %s",
                                            length(missing_panel), paste(missing_panel, collapse = ", ")))
X_all <- as.data.frame(t(m_panel)); colnames(X_all) <- present_panel
y_all <- ph$group

X_train <- X_all[train_idx, , drop = FALSE]; y_train <- y_all[train_idx]
X_itest <- X_all[-train_idx, , drop = FALSE]; y_itest <- y_all[-train_idx]
log(sprintf("train n=%d, internal test n=%d, %d/%d panel CpGs present", nrow(X_train), nrow(X_itest), length(present_panel), length(panel)))

## ---- 3a. external test: GSE111942 (full-beta) -----------------------------------
gse <- readRDS(file.path(DIR$proc, "gse111942_external_fullbeta.rds"))
present_gse <- intersect(present_panel, rownames(gse$beta))
missing_gse <- setdiff(present_panel, present_gse)
if (length(missing_gse) > 0) log(sprintf("WARNING: %d/%d panel CpG(s) absent from GSE111942: %s", length(missing_gse), length(present_panel), paste(missing_gse, collapse = ", ")))
m_gse <- log2(pmin(pmax(gse$beta[present_gse, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(gse$beta[present_gse, , drop = FALSE], eps), 1 - eps)))
X_gse <- as.data.frame(t(m_gse)); colnames(X_gse) <- present_gse
for (mc in missing_gse) X_gse[[mc]] <- 0
X_gse <- X_gse[, present_panel, drop = FALSE]
y_gse <- factor(gse$pheno$group, levels = c("Control", "RA"))
log(sprintf("external (GSE111942) n=%d (%s)", nrow(X_gse), paste(names(table(y_gse)), table(y_gse), sep = "=", collapse = ", ")))

## ---- 3b. external test: E-MTAB-6988 female subset (full-beta) -------------------
emtab <- readRDS(file.path(DIR$proc, "emtab6988_external_female_fullbeta.rds"))
present_emtab <- intersect(present_panel, rownames(emtab$beta))
missing_emtab <- setdiff(present_panel, present_emtab)
if (length(missing_emtab) > 0) log(sprintf("WARNING: %d/%d panel CpG(s) absent from E-MTAB-6988: %s", length(missing_emtab), length(present_panel), paste(missing_emtab, collapse = ", ")))
m_emtab <- log2(pmin(pmax(emtab$beta[present_emtab, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(emtab$beta[present_emtab, , drop = FALSE], eps), 1 - eps)))
X_emtab <- as.data.frame(t(m_emtab)); colnames(X_emtab) <- present_emtab
for (mc in missing_emtab) X_emtab[[mc]] <- 0
X_emtab <- X_emtab[, present_panel, drop = FALSE]
y_emtab <- emtab$pheno$group
fam_emtab <- emtab$pheno$family_id
family_ids_emtab <- unique(fam_emtab)
log(sprintf("external (E-MTAB-6988) n=%d (%s), %d families", nrow(X_emtab), paste(names(table(y_emtab)), table(y_emtab), sep = "=", collapse = ", "), uniqueN(fam_emtab)))

## ---- 4. fit + evaluate -----------------------------------------------------------
fits <- fit_panel_algorithms(X_train, y_train)

res_internal <- rbindlist(lapply(names(fits), function(nm) {
  p_train <- predict_prob_panel(fits[[nm]], X_train); p_itest <- predict_prob_panel(fits[[nm]], X_itest)
  a_train <- auc_ci_delong(p_train, y_train); a_itest <- auc_ci_delong(p_itest, y_itest)
  data.table(algorithm = nm, train_auc = a_train$auc, train_lo = a_train$lo, train_hi = a_train$hi,
             internal_test_auc = a_itest$auc, internal_test_lo = a_itest$lo, internal_test_hi = a_itest$hi)
}))
res_gse <- rbindlist(lapply(names(fits), function(nm) {
  p <- predict_prob_panel(fits[[nm]], X_gse); a <- auc_ci_delong(p, y_gse)
  data.table(algorithm = nm, cohort = "GSE111942", external_auc = a$auc, delong_lo = a$lo, delong_hi = a$hi)
}))
res_emtab <- rbindlist(lapply(names(fits), function(nm) {
  p <- predict_prob_panel(fits[[nm]], X_emtab); a <- auc_ci_delong(p, y_emtab)
  bc <- cluster_boot_ci(p, y_emtab, fam_emtab, family_ids_emtab)
  data.table(algorithm = nm, cohort = "E-MTAB-6988", external_auc = a$auc, delong_lo = a$lo, delong_hi = a$hi, boot_lo = bc["lo"], boot_hi = bc["hi"])
}))

res <- merge(res_internal, rbind(res_gse, res_emtab, fill = TRUE), by = "algorithm")
setorder(res, cohort, -external_auc)
fwrite(res, file.path(DIR$tab, "diagnostic_interaction_panel_female_auc.csv"))
print(res[, .(algorithm, cohort, train_auc, internal_test_auc, external_auc, delong_lo, delong_hi)])
log(sprintf("SUMMARY: sex-interaction-panel (%d CpGs) female external AUC -- GSE111942 range=[%.3f,%.3f], E-MTAB-6988 range=[%.3f,%.3f]",
            length(present_panel), min(res_gse$external_auc), max(res_gse$external_auc), min(res_emtab$external_auc), max(res_emtab$external_auc)))
log("DONE.")
