#!/usr/bin/env Rscript
# =============================================================================
# 42_incremental_value_celltype_moduledmr.R -- Pipeline 1 (no MR, Section
# 3.4.3b) counterpart of 11_incremental_value_celltype.R (Pipeline 2's
# incremental-value-beyond-composition analysis, Table 3.19). Same question,
# same method (panel-only / composition-only / both / panel-residualised-on-
# composition logistic models, train + internal-test fold, DeLong and LRT),
# applied to the 84-CpG female / 54-CpG male module x DMR majority-vote
# panels instead of the 7/5-CpG MR-filtered panel.
#
# DIFFERENCE FROM 11_: 11_ reads gse42861_internal_panel_frozen.rds, the
# Noob-reprocessed beta matrix restricted to the union of the MR-filtered
# panels' 11 CpGs (02_process_internal_gse42861_frozen.R) -- it does not
# contain the module x DMR panels' CpGs. This script instead reads
# beta_raw.rds (the original GEO-submitted, genome-wide beta matrix), the
# same internal-cohort data source already used for Pipeline 1's own
# feature selection and diagnostic/external-validation scripts (06_feature_
# selection_moduledmr.R, 34-39_nested_cv_diagnostic_*_moduledmr*.R), so no
# new reprocessing is required and the internal data source is identical to
# every other Pipeline 1 result already reported in Section 3.4.3b.
#
# CAVEAT flagged in the header, not just the footnote: fitting an
# unpenalised logistic model with 84 (female) / 54 (male) predictors on
# 345 / 138 training samples is a high-dimensional regime (~4 / ~2.6
# observations per predictor) prone to (quasi-)separation; the existing
# separation_warning flag from 11_'s design is retained unchanged and
# should be checked before trusting any apparent/training-fold AUC here.
#
# PURELY ADDITIVE: writes only incremental_value_celltype_{sex}_moduledmr.csv
# and incremental_value_roc_{sex}_moduledmr.png; does not read or modify
# 11_'s own outputs.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(pROC) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FS_TAB <- file.path(ROOT, "09_FEATURE_SELECTION", "TABLE")
beta <- readRDS(F$beta_rds)
ct <- readRDS(F$pheno_celltype_rds)
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
eps <- 1e-6; to_m <- function(b) log2(pmin(pmax(b, eps), 1 - eps) / (1 - pmin(pmax(b, eps), 1 - eps)))
auc_ci <- function(y, p) { r <- roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE); c(as.numeric(auc(r)), as.numeric(ci.auc(r, method = "delong"))[c(1, 3)]) }

one <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s (module x DMR panel) ===", SEX_LABEL))
  panel <- fread(file.path(FS_TAB, sprintf("ensemble_votes_%s_moduledmr.csv", SEX_LABEL)))[n_votes >= 2, cpg]
  panel <- panel[panel %in% rownames(beta)]
  ph <- as.data.table(ct)[sex == SEX_LVL]
  ph <- merge(ph, readRDS(split_file), by = "gsm")
  ref <- names(which.max(colMeans(ph[, CELLTYPES, with = FALSE]))); comp <- setdiff(CELLTYPES, ref)
  M <- t(to_m(beta[panel, ph$gsm, drop = FALSE])); colnames(M) <- make.names(panel)
  D <- data.table(y = as.integer(ph$group == "RA"), fold = ph$fold, ph[, comp, with = FALSE], M)
  tr <- D[fold == "train"]; te <- D[fold == "test"]
  pn <- make.names(panel)
  log(sprintf("%s: %d-CpG panel, train n=%d (%.1f obs/predictor), internal test n=%d", SEX_LABEL, length(pn), nrow(tr), nrow(tr) / length(pn), nrow(te)))
  f_panel <- as.formula(paste("y ~", paste(pn, collapse = "+"))); f_comp <- as.formula(paste("y ~", paste(comp, collapse = "+")))
  f_both <- as.formula(paste("y ~", paste(c(pn, comp), collapse = "+")))
  m_panel <- suppressWarnings(glm(f_panel, tr, family = binomial)); m_comp <- suppressWarnings(glm(f_comp, tr, family = binomial)); m_both <- suppressWarnings(glm(f_both, tr, family = binomial))
  ## residualised panel: composition regressed out with train-fold coefficients
  R_tr <- M[D$fold == "train", , drop = FALSE]; R_te <- M[D$fold == "test", , drop = FALSE]
  Xc_tr <- cbind(1, as.matrix(tr[, comp, with = FALSE])); Xc_te <- cbind(1, as.matrix(te[, comp, with = FALSE]))
  Bhat <- solve(crossprod(Xc_tr), crossprod(Xc_tr, R_tr)); R_tr <- R_tr - Xc_tr %*% Bhat; R_te <- R_te - Xc_te %*% Bhat
  m_res <- suppressWarnings(glm(y ~ ., data.frame(y = tr$y, R_tr, check.names = FALSE), family = binomial))
  sep <- any(abs(coef(m_both)) > 15, na.rm = TRUE) | any(abs(coef(m_panel)) > 15, na.rm = TRUE)
  if (sep) log(sprintf("%s: WARNING -- (quasi-)separation detected (some |coef| > 15); apparent/training-fold AUC for 'panel'/'both' is not trustworthy at this panel-size-to-n ratio", SEX_LABEL))
  rows <- list(); rocs <- list()
  for (fd in c("train", "test")) {
    d <- if (fd == "train") tr else te; Rm <- if (fd == "train") R_tr else R_te
    preds <- list(panel = predict(m_panel, d, type = "response"), composition = predict(m_comp, d, type = "response"), both = predict(m_both, d, type = "response"),
                  residualised_panel = predict(m_res, data.frame(Rm, check.names = FALSE), type = "response"))
    for (nm in names(preds)) { a <- auc_ci(d$y, preds[[nm]]); rows[[length(rows) + 1]] <- data.table(sex = SEX_LABEL, fold = ifelse(fd == "train", "train (apparent)", "internal test"), model = nm, n = nrow(d), n_RA = sum(d$y), AUC = round(a[1], 3), AUC_lo = round(a[2], 3), AUC_hi = round(a[3], 3)) }
    dl <- roc.test(roc(d$y, preds$panel, quiet = TRUE), roc(d$y, preds$composition, quiet = TRUE), method = "delong")
    rows[[length(rows)]][, `:=`(delong_p_panel_vs_composition = signif(dl$p.value, 3))]
    rocs[[fd]] <- preds; rocs[[paste0(fd, "_y")]] <- d$y
  }
  lrt <- anova(m_comp, m_both, test = "Chisq")
  res <- rbindlist(rows, fill = TRUE)
  res[, `:=`(LRT_df = lrt$Df[2], LRT_deviance = round(lrt$Deviance[2], 2), LRT_p_panel_beyond_composition = signif(lrt$`Pr(>Chi)`[2], 3), reference_celltype = ref, separation_warning = sep, n_cpgs = length(panel))]
  fwrite(res, file.path(DIR$tab, sprintf("incremental_value_celltype_%s_moduledmr.csv", SEX_LABEL)))
  print(res[, .(fold, model, n, AUC, AUC_lo, AUC_hi, delong_p_panel_vs_composition, LRT_p_panel_beyond_composition, separation_warning)])
  png(file.path(DIR$fig, sprintf("incremental_value_roc_%s_moduledmr.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  y <- rocs$test_y; cols <- c(panel = "#C0392B", composition = "grey40", both = "#2E86C1", residualised_panel = "#27AE60")
  first <- TRUE
  for (nm in names(cols)) { r <- roc(y, rocs$test[[nm]], quiet = TRUE); if (first) { plot(r, col = cols[nm], lwd = 2.5, legacy.axes = TRUE, xlab = "1 - specificity (internal test)", ylab = "Sensitivity"); first <- FALSE } else lines(r, col = cols[nm], lwd = 2.5) }
  legend("bottomright", bty = "n", legend = sprintf("%s: AUC %.3f", names(cols), sapply(names(cols), function(nm) as.numeric(auc(roc(y, rocs$test[[nm]], quiet = TRUE))))), col = cols, lwd = 2.5)
  dev.off()
  res
}
all <- rbind(one("F", "female", F$split_female_rds), one("M", "male", F$split_male_rds))
fwrite(all, file.path(DIR$tab, "incremental_value_celltype_moduledmr_summary.csv")); log("DONE")
