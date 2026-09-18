#!/usr/bin/env Rscript
# =============================================================================
# 30_nestedcv_male_on_gse111942.R -- completes the nested-CV combined-panel
# grid: the male panel's nested-CV-refit models (diagnostic_panel_fits_
# male_nestedcv_fullfit.rds, 23_nested_cv_diagnostic_male.R, fit on the
# full 196-sample internal male stratum) scored against GSE111942 -- the
# same sex- AND tissue-mismatched exploratory cross-test as
# 27_crosstest_panels_external.R part (a), just using the nested-CV-refit
# models instead of the original 138-sample-split fits, for parity with
# every other cell in the female/male x GSE111942/E-MTAB-6988 grid. No
# refitting -- fits are reused unchanged.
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

fits_m_nested <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male_nestedcv_fullfit.rds"))
ev_m <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel_male <- ev_m[n_votes >= 2, cpg]
ext_f <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
present_m <- intersect(panel_male, rownames(ext_f$beta))
missing_m <- setdiff(panel_male, present_m)
m_gse111942 <- log2(pmin(pmax(ext_f$beta[present_m, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(ext_f$beta[present_m, , drop = FALSE], eps), 1 - eps)))
X <- as.data.frame(t(m_gse111942)); colnames(X) <- present_m
for (mc in missing_m) X[[mc]] <- 0
X <- X[, panel_male, drop = FALSE]
y <- factor(ext_f$pheno$group, levels = c("Control", "RA"))
log(sprintf("nested-CV-refit male panel x GSE111942: n=%d (%s), %d/%d panel CpGs present -- SEX- AND TISSUE-MISMATCHED, exploratory only",
            nrow(X), paste(names(table(y)), table(y), sep = "=", collapse = ", "), length(present_m), length(panel_male)))

res <- rbindlist(lapply(names(fits_m_nested), function(nm) {
  p <- predict_prob_panel(fits_m_nested[[nm]], X)
  ac <- auc_ci_delong(p, y)
  bc <- unclustered_boot_ci(p, y)
  data.table(algorithm = nm, auc = ac$auc, delong_lo = ac$lo, delong_hi = ac$hi, boot_lo = bc["lo"], boot_hi = bc["hi"])
}))
setorder(res, -auc)
fwrite(res, file.path(DIR$tab, "nestedcv_male_on_gse111942_auc.csv"))
print(res)
log(sprintf("SUMMARY: nested-CV-refit male panel on GSE111942, AUC range=[%.3f, %.3f]", min(res$auc), max(res$auc)))
log("DONE.")
