#!/usr/bin/env Rscript
# =============================================================================
# 16_external_male_emtab6988_validation.R -- genuine external validation of
# the trained male combined-panel classifiers (05_diagnostic_panel_male.R)
# against E-MTAB-6988 (Webster et al. 2018, Genome Medicine), the whole-blood
# male twin-pair cohort processed by 15_process_external_emtab6988_male.R.
#
# Unlike 09_external_male_gse121192_exploratory.R, this IS reported as a
# real external-validation result, not an exploratory aside: same tissue
# (whole blood) and same platform (450K) as the GSE42861 training cohort,
# n=24 (12 RA + 12 Control, 12 families), versus GSE121192's n=6
# cell-sorted, cross-lineage-mismatched donors.
#
# No refitting: the exact same fitted classifiers evaluated for the male
# internal-test split (diagnostic_panel_fits_male.rds) are pointed at this
# new cohort unchanged, so every AUC reported here is a genuine
# out-of-sample prediction.
#
# Two CIs are reported per algorithm, not one:
#   1. DeLong (pROC::ci.auc), for direct comparability with every other AUC
#      CI in this chapter (female external test, internal tests, etc.),
#      all of which assume independent samples.
#   2. A family-clustered bootstrap CI (resample families with replacement,
#      keeping both co-twins together in each resample), because the 12
#      RA/12 Control samples here are NOT independent -- they are 12
#      matched MZ twin pairs, and DeLong's independence assumption is
#      violated by construction. Reported honestly alongside DeLong rather
#      than silently substituted for it, since the two answer different
#      questions (DeLong: "if these were 24 independent draws"; cluster
#      bootstrap: "accounting for the actual twin-pair design").
#
# This script only READS diagnostic_panel_fits_male.rds and
# ensemble_votes_male.csv (never writes them) and only WRITES new files
# (external_male_emtab6988_auc.csv, a new ROC figure) -- see the repo-wide
# coordination note in 15_process_external_emtab6988_male.R.
#
# Run after 15_process_external_emtab6988_male.R and after
# 05_diagnostic_panel_male.R (needs diagnostic_panel_fits_male.rds).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(pROC); library(ggplot2); library(patchwork)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. load processed external cohort + already-fitted male models ----------
ext <- readRDS(file.path(DIR$proc, "emtab6988_external_male_panel.rds"))
panel_male <- ext$panel_male
present_probes <- intersect(panel_male, rownames(ext$beta))
stopifnot(nrow(ext$beta) == length(present_probes))

fits_m <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male.rds"))
predict_prob <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  else predict(fit, newX, type = "prob")[, "RA"]
}

eps <- 1e-6
m_ext <- log2(pmin(pmax(ext$beta, eps), 1 - eps) / (1 - pmin(pmax(ext$beta, eps), 1 - eps)))
X <- as.data.frame(t(m_ext[present_probes, , drop = FALSE])); colnames(X) <- present_probes
for (missing_cpg in ext$missing_probes) X[[missing_cpg]] <- 0   # see 09_external_male_gse121192_exploratory.R Section 5 for rationale: biases toward the null, never away from it
X <- X[, panel_male, drop = FALSE]
y <- ext$pheno$group
fam <- ext$pheno$family_id
log(sprintf("E-MTAB-6988 male external test: n=%d (%s), %d families, %d/%d panel CpGs present",
            length(y), paste(names(table(y)), table(y), sep = "=", collapse = ", "),
            uniqueN(fam), length(present_probes), length(panel_male)))

## ---- 2. family-clustered bootstrap CI -----------------------------------------
# Resample the 12 families with replacement (both co-twins move together in
# each resample), recompute AUC each time; percentile CI across B
# resamples. Iterations where the resample contains only one class (all-RA
# or all-Control, possible with small numbers of clusters) are skipped, not
# treated as AUC=0.5, so they don't bias the interval toward the null.
family_ids <- unique(fam)
B <- 2000
cluster_boot_ci <- function(probs, truth, fam_vec, family_ids, B = 2000) {
  boot_auc <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    fam_samp <- sample(family_ids, length(family_ids), replace = TRUE)
    idx <- unlist(lapply(fam_samp, function(f) which(fam_vec == f)))
    yb <- truth[idx]; pb <- probs[idx]
    if (length(unique(yb)) < 2) next
    r <- tryCatch(roc(yb, pb, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (!is.null(r)) boot_auc[b] <- as.numeric(auc(r))
  }
  boot_auc <- boot_auc[!is.na(boot_auc)]
  c(lo = unname(quantile(boot_auc, 0.025)), hi = unname(quantile(boot_auc, 0.975)), n_valid = length(boot_auc))
}

## ---- 3. per-algorithm AUC, both CIs -------------------------------------------
results <- rbindlist(lapply(names(fits_m), function(nm) {
  p <- predict_prob(fits_m[[nm]], X)
  r <- tryCatch(roc(y, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
  if (is.null(r)) {
    return(data.table(algorithm = nm, n = length(y), n_ra = sum(y == "RA"), n_control = sum(y == "Control"),
                       n_families = uniqueN(fam), auc = NA_real_, delong_lo = NA_real_, delong_hi = NA_real_,
                       boot_lo = NA_real_, boot_hi = NA_real_, boot_n_valid = NA_integer_))
  }
  a <- as.numeric(auc(r))
  delong_ci <- as.numeric(ci.auc(r, method = "delong"))
  bc <- cluster_boot_ci(p, y, fam, family_ids, B = B)
  data.table(algorithm = nm, n = length(y), n_ra = sum(y == "RA"), n_control = sum(y == "Control"),
             n_families = uniqueN(fam), auc = a, delong_lo = delong_ci[1], delong_hi = delong_ci[3],
             boot_lo = bc["lo"], boot_hi = bc["hi"], boot_n_valid = bc["n_valid"])
}))
setorder(results, -auc)
fwrite(results, file.path(DIR$tab, "external_male_emtab6988_auc.csv"))
print(results)
log(sprintf("SUMMARY: E-MTAB-6988 male external AUC range=[%.3f, %.3f], median=%.3f across %d algorithms (n=%d, %d families; family-clustered bootstrap CIs account for the twin-pair design, DeLong CIs assume independence and are reported for comparability with the rest of this chapter only)",
            min(results$auc, na.rm = TRUE), max(results$auc, na.rm = TRUE), median(results$auc, na.rm = TRUE),
            nrow(results), length(y), uniqueN(fam)))

## ---- 4. ROC figure (single panel, external test only; kept as a separate ------
## figure rather than merged into diagnostic_panel_roc_male.png -- see the
## coordination note in 15_process_external_emtab6988_male.R header) ------------
alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")
alg_colors  <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#e6ab02", "#17becf"), names(fits_m))

curve_dt <- rbindlist(lapply(names(fits_m), function(nm) {
  p <- predict_prob(fits_m[[nm]], X)
  r <- tryCatch(roc(y, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  a <- as.numeric(auc(r))
  data.table(fpr = 1 - r$specificities, tpr = r$sensitivities,
             curve = sprintf("%s (area = %.2f)", alg_display[nm], a), nm = nm)
}))
setorder(curve_dt, nm, fpr, tpr)
curve_levels <- curve_dt[, .(curve = curve[1]), by = nm][match(names(fits_m), nm), curve]
curve_dt[, curve := factor(curve, levels = curve_levels)]
diag_label <- "Random (area = 0.50)"
col_map <- setNames(alg_colors, curve_levels); col_map[diag_label] <- "#7f4f24"

p_ext <- ggplot() +
  geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
  geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
            aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
  scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
  labs(title = sprintf("Male combined panel ROC, external test (E-MTAB-6988, n=%d: %d RA / %d Control, %d families)",
                        length(y), sum(y == "RA"), sum(y == "Control"), uniqueN(fam)),
       x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
        legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
        legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"),
        panel.grid.minor = element_blank())
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_male_EMTAB6988_EXTERNAL.png"), p_ext,
       width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log("saved diagnostic_panel_roc_male_EMTAB6988_EXTERNAL.png and external_male_emtab6988_auc.csv")
log("DONE.")
