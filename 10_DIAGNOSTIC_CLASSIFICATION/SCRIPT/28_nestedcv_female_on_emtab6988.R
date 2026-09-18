#!/usr/bin/env Rscript
# =============================================================================
# 28_nestedcv_female_on_emtab6988.R -- checks whether the nested-CV-refit
# female models' ANN improvement on GSE111942 (25_nested_cv_diagnostic_
# female.R: 0.280 -> 0.576) replicates on the second female external
# cohort, E-MTAB-6988 (26_process_external_emtab6988_female.R), the same
# cross-cohort-agreement test that flagged the ORIGINAL-split KNN result
# (0.589 GSE111942, 0.587 E-MTAB-6988) as more credible than a single-
# cohort number. No refitting -- diagnostic_panel_fits_female_nestedcv_
# fullfit.rds (already fit on the full 491-sample internal stratum) is
# applied unchanged.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
eps <- 1e-6

fits_f_nested <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female_nestedcv_fullfit.rds"))
ext <- readRDS(file.path(DIR$proc, "emtab6988_external_female_panel.rds"))
panel_female <- ext$panel_female
present <- intersect(panel_female, rownames(ext$beta))
m_ext <- log2(pmin(pmax(ext$beta[present, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(ext$beta[present, , drop = FALSE], eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext)); colnames(X_ext) <- present
X_ext <- X_ext[, panel_female, drop = FALSE]
y_ext <- ext$pheno$group
fam_ext <- ext$pheno$family_id
family_ids <- unique(fam_ext)
log(sprintf("nested-CV-refit female models x E-MTAB-6988 female subset: n=%d (%s), %d families",
            nrow(X_ext), paste(names(table(y_ext)), table(y_ext), sep = "=", collapse = ", "), uniqueN(fam_ext)))

res <- rbindlist(lapply(names(fits_f_nested), function(nm) {
  p <- predict_prob_panel(fits_f_nested[[nm]], X_ext)
  ac <- auc_ci_delong(p, y_ext)
  bc <- cluster_boot_ci(p, y_ext, fam_ext, family_ids)
  data.table(algorithm = nm, auc = ac$auc, delong_lo = ac$lo, delong_hi = ac$hi, boot_lo = bc["lo"], boot_hi = bc["hi"])
}))
setorder(res, -auc)
fwrite(res, file.path(DIR$tab, "nestedcv_female_on_emtab6988_auc.csv"))
print(res)

## cross-cohort agreement check, same logic as the original-split KNN finding
gse111942_nested <- fread(file.path(DIR$tab, "nested_cv_diagnostic_female_with_external.csv"))[, .(algorithm, gse111942_auc = external_auc)]
cmp <- merge(gse111942_nested, res[, .(algorithm, emtab6988_auc = auc)], by = "algorithm")
cmp[, abs_diff := abs(gse111942_auc - emtab6988_auc)]
setorder(cmp, abs_diff)
fwrite(cmp, file.path(DIR$tab, "nestedcv_female_crosscohort_agreement.csv"))
log("Cross-cohort agreement (nested-CV-refit models), smallest gap first:")
print(cmp)
log("DONE.")
