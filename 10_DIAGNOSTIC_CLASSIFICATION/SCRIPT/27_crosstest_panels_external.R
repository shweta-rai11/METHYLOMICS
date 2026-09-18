#!/usr/bin/env Rscript
# =============================================================================
# 27_crosstest_panels_external.R -- cross-sex/cross-cohort external tests:
#   (a) the MALE panel (already-fitted diagnostic_panel_fits_male.rds)
#       scored against GSE111942 (its normal role is female-only external
#       test) -- a SEX-MISMATCHED test: GSE111942 is confirmed all-female
#       (Section 2.GG.2), so this asks whether the male panel's CpGs carry
#       any RA signal in a different sex and a different tissue (PBMC, not
#       whole blood) simultaneously. Reported as exploratory/robustness,
#       not as a validation claim -- two confounds (sex + tissue) are
#       stacked at once here, unlike every other external test in this
#       stage.
#   (b) the FEMALE panel (already-fitted diagnostic_panel_fits_female.rds)
#       scored against E-MTAB-6988's FEMALE subset (26_process_external_
#       emtab6988_female.R) -- same tissue (whole blood) as training, no
#       PBMC confound, a genuinely comparable second female external
#       cohort (unlike (a), only ONE variable differs here: cohort/
#       population, not sex or tissue).
#
# No refitting in either case: both already-fitted model sets are pointed,
# unchanged, at cohorts they were never evaluated against before.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
eps <- 1e-6

unclustered_boot_ci <- function(probs, truth, B = 2000) {
  n <- length(truth); boot_auc <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    yb <- truth[idx]; pb <- probs[idx]
    if (length(unique(yb)) < 2) next
    r <- tryCatch(roc(yb, pb, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (!is.null(r)) boot_auc[b] <- as.numeric(auc(r))
  }
  boot_auc <- boot_auc[!is.na(boot_auc)]
  c(lo = unname(quantile(boot_auc, 0.025)), hi = unname(quantile(boot_auc, 0.975)))
}

## ============================================================================
## (a) MALE panel -> GSE111942 (sex-mismatched: panel is male-derived, cohort
## is all-female; also tissue-mismatched: PBMC vs whole-blood training)
## ============================================================================
fits_m <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male.rds"))
ev_m <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel_male <- ev_m[n_votes >= 2, cpg]
ext_f <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
present_m <- intersect(panel_male, rownames(ext_f$beta))
missing_m <- setdiff(panel_male, present_m)
if (length(missing_m) > 0) log(sprintf("MALE panel on GSE111942: %d/%d CpG(s) missing: %s", length(missing_m), length(panel_male), paste(missing_m, collapse = ", ")))
m_gse111942 <- log2(pmin(pmax(ext_f$beta[present_m, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(ext_f$beta[present_m, , drop = FALSE], eps), 1 - eps)))
X_a <- as.data.frame(t(m_gse111942)); colnames(X_a) <- present_m
for (mc in missing_m) X_a[[mc]] <- 0
X_a <- X_a[, panel_male, drop = FALSE]
y_a <- factor(ext_f$pheno$group, levels = c("Control", "RA"))
log(sprintf("(a) male panel x GSE111942: n=%d (%s), %d/%d panel CpGs present -- SEX- AND TISSUE-MISMATCHED, exploratory only",
            nrow(X_a), paste(names(table(y_a)), table(y_a), sep = "=", collapse = ", "), length(present_m), length(panel_male)))

res_a <- rbindlist(lapply(names(fits_m), function(nm) {
  p <- predict_prob_panel(fits_m[[nm]], X_a)
  ac <- auc_ci_delong(p, y_a)
  bc <- unclustered_boot_ci(p, y_a)
  data.table(algorithm = nm, n = nrow(X_a), auc = ac$auc, delong_lo = ac$lo, delong_hi = ac$hi, boot_lo = bc["lo"], boot_hi = bc["hi"])
}))
setorder(res_a, -auc)
fwrite(res_a, file.path(DIR$tab, "crosstest_male_panel_on_gse111942_auc.csv"))
print(res_a)
log(sprintf("(a) SUMMARY: male panel on GSE111942, AUC range=[%.3f, %.3f]", min(res_a$auc), max(res_a$auc)))

## ============================================================================
## (b) FEMALE panel -> E-MTAB-6988 female subset (tissue-matched, sex-matched;
## only the cohort/population differs from GSE42861 training -- and from
## GSE111942, its usual external test)
## ============================================================================
fits_f <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female.rds"))
ext_m6988f <- readRDS(file.path(DIR$proc, "emtab6988_external_female_panel.rds"))
panel_female <- ext_m6988f$panel_female
present_f <- intersect(panel_female, rownames(ext_m6988f$beta))
missing_f <- setdiff(panel_female, present_f)
if (length(missing_f) > 0) log(sprintf("FEMALE panel on E-MTAB-6988: %d/%d CpG(s) missing: %s", length(missing_f), length(panel_female), paste(missing_f, collapse = ", ")))
m_emtabf <- log2(pmin(pmax(ext_m6988f$beta[present_f, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(ext_m6988f$beta[present_f, , drop = FALSE], eps), 1 - eps)))
X_b <- as.data.frame(t(m_emtabf)); colnames(X_b) <- present_f
for (mc in missing_f) X_b[[mc]] <- 0
X_b <- X_b[, panel_female, drop = FALSE]
y_b <- ext_m6988f$pheno$group
fam_b <- ext_m6988f$pheno$family_id
family_ids_b <- unique(fam_b)
log(sprintf("(b) female panel x E-MTAB-6988 (female subset): n=%d (%s), %d families, %d/%d panel CpGs present -- tissue- and sex-matched, cohort differs",
            nrow(X_b), paste(names(table(y_b)), table(y_b), sep = "=", collapse = ", "), uniqueN(fam_b), length(present_f), length(panel_female)))

res_b <- rbindlist(lapply(names(fits_f), function(nm) {
  p <- predict_prob_panel(fits_f[[nm]], X_b)
  ac <- auc_ci_delong(p, y_b)
  bc <- cluster_boot_ci(p, y_b, fam_b, family_ids_b)
  data.table(algorithm = nm, n = nrow(X_b), n_families = uniqueN(fam_b), auc = ac$auc, delong_lo = ac$lo, delong_hi = ac$hi, boot_lo = bc["lo"], boot_hi = bc["hi"])
}))
setorder(res_b, -auc)
fwrite(res_b, file.path(DIR$tab, "crosstest_female_panel_on_emtab6988_auc.csv"))
print(res_b)
log(sprintf("(b) SUMMARY: female panel on E-MTAB-6988 (female subset), AUC range=[%.3f, %.3f]", min(res_b$auc), max(res_b$auc)))
log("DONE.")
