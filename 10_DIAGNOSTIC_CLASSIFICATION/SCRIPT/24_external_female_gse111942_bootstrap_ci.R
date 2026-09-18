#!/usr/bin/env Rscript
# =============================================================================
# 24_external_female_gse111942_bootstrap_ci.R -- adds a bootstrap 95% CI to
# the female panel's GSE111942 external AUC, alongside the DeLong CI already
# reported in diagnostic_panel_auc_female.csv (04_diagnostic_panel_female.R).
#
# WHY: the male E-MTAB-6988 external validation (16_external_male_
# emtab6988_validation.R) reports both a DeLong CI and a family-clustered
# bootstrap CI, because E-MTAB-6988's 24 samples are 12 matched twin pairs,
# not independent draws. GSE111942 has no such pairing -- its 43 samples
# are unrelated individuals (confirmed, METHODS_diagnostic_classifier.md
# Section 2.GG.2) -- so DeLong's independence assumption genuinely holds
# there and a bootstrap CI was not originally computed for it. That
# asymmetry is methodologically correct, not an error, but it leaves the
# two external cohorts reported in an inconsistent FORMAT, which makes them
# harder to compare side by side. This script adds the appropriate
# bootstrap for GSE111942's actual design: an ORDINARY case-resampling
# bootstrap (resample the 43 individuals with replacement -- no family/pair
# structure to preserve, unlike E-MTAB-6988's family-clustered version).
# The two cohorts now report the same two CI types, each computed the way
# that specific cohort's design calls for.
#
# No refitting: reuses the already-fitted diagnostic_panel_fits_female.rds
# (05_diagnostic_panel_male.R's female counterpart, 04_diagnostic_panel_
# female.R) unchanged, applied to the already-processed GSE111942 external
# panel data. Reads both, writes only a new table.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages(library(data.table))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. load already-fitted female models + already-processed GSE111942 -----
fits_f <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female.rds"))
ext <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
panel_female <- ext$panel_female
present_probes <- intersect(panel_female, rownames(ext$beta))
eps <- 1e-6
m_ext <- log2(pmin(pmax(ext$beta, eps), 1 - eps) / (1 - pmin(pmax(ext$beta, eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext[present_probes, , drop = FALSE])); colnames(X_ext) <- present_probes
missing_probes <- setdiff(panel_female, present_probes)
for (mc in missing_probes) X_ext[[mc]] <- 0   # same "fill with 0 on M-value scale, biases toward null" convention as the male external scripts
X_ext <- X_ext[, panel_female, drop = FALSE]
y_ext <- factor(ext$pheno$group, levels = c("Control", "RA"))
log(sprintf("GSE111942 external: n=%d (%s), %d/%d panel CpGs present",
            nrow(X_ext), paste(names(table(y_ext)), table(y_ext), sep = "=", collapse = ", "),
            length(present_probes), length(panel_female)))

## ---- 2. ordinary (unclustered) case-resampling bootstrap --------------------
# GSE111942 has no pair/family structure (unrelated individuals) -- this is
# a standard nonparametric bootstrap over samples directly, the correct
# counterpart to E-MTAB-6988's family-clustered version for a cohort with
# no clustering to preserve. B=2000, same as the male-cohort scripts.
unclustered_boot_ci <- function(probs, truth, B = 2000) {
  n <- length(truth)
  boot_auc <- rep(NA_real_, B)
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

results <- rbindlist(lapply(names(fits_f), function(nm) {
  p_ext <- predict_prob_panel(fits_f[[nm]], X_ext)
  a_ext <- auc_ci_delong(p_ext, y_ext)
  bc <- unclustered_boot_ci(p_ext, y_ext)
  data.table(algorithm = nm, n = nrow(X_ext), external_auc = a_ext$auc,
             external_delong_lo = a_ext$lo, external_delong_hi = a_ext$hi,
             external_boot_lo = bc["lo"], external_boot_hi = bc["hi"])
}))
setorder(results, -external_auc)
fwrite(results, file.path(DIR$tab, "external_female_gse111942_auc_with_bootstrap.csv"))
print(results)

## ---- 3. cross-check against the original DeLong-only numbers ----------------
orig <- fread(file.path(DIR$tab, "diagnostic_panel_auc_female.csv"))[, .(algorithm, external_auc_orig = external_test_auc,
                                                                          delong_lo_orig = external_test_lo, delong_hi_orig = external_test_hi)]
cmp <- merge(orig, results, by = "algorithm")
stopifnot("re-derived DeLong point estimate must match the original 04_diagnostic_panel_female.R run exactly (same fitted models, same data)" =
            all(abs(cmp$external_auc_orig - cmp$external_auc) < 1e-9))
log("Cross-check passed: DeLong point estimates reproduced exactly from the already-fitted models (no drift). Bootstrap CI added:")
print(cmp[, .(algorithm, external_auc, delong_lo = external_delong_lo, delong_hi = external_delong_hi,
              boot_lo = external_boot_lo, boot_hi = external_boot_hi)])
log("DONE.")
