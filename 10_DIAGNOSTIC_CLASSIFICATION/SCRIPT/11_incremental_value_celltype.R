#!/usr/bin/env Rscript
# =============================================================================
# 11_incremental_value_celltype.R -- does each sex's CpG panel add diagnostic
# signal beyond blood cell composition? Per sex, on the training and
# internal-test folds of the saved split:
#   panel-only        logistic model on raw panel M-values (frozen internal
#                     data, 02_process_internal_gse42861_frozen.R, i.e. BEFORE
#                     the granulocyte adjustment, so composition is still in
#                     the CpG values)
#   composition-only  logistic model on the six non-reference EpiDISH
#                     fractions (02_CELLTYPE_DECONVOLUTION)
#   both              panel + composition
#   residualised      panel M-values with the six fractions regressed out
#                     (train-fold coefficients applied to both folds)
# Reported: AUC (DeLong 95% CI) per model and fold, DeLong test panel vs
# composition, likelihood-ratio test of panel beyond composition (train).
# Mirrors 08_MODEL_EVALUATION/SCRIPT/02_testing_blood_celladjusted.R of the
# transcriptomics chapter. Run after 02_process_internal_gse42861_frozen.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(pROC) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FS_TAB <- file.path(ROOT, "09_FEATURE_SELECTION", "TABLE")
frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_frozen.rds"))
ct <- readRDS(F$pheno_celltype_rds)
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
eps <- 1e-6; to_m <- function(b) log2(pmin(pmax(b, eps), 1 - eps) / (1 - pmin(pmax(b, eps), 1 - eps)))
auc_ci <- function(y, p) { r <- roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE); c(as.numeric(auc(r)), as.numeric(ci.auc(r, method = "delong"))[c(1, 3)]) }

one <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s ===", SEX_LABEL))
  panel <- fread(file.path(FS_TAB, sprintf("ensemble_votes_%s.csv", SEX_LABEL)))[n_votes >= 2, cpg]; panel <- panel[panel %in% rownames(frozen$beta)]
  ph <- as.data.table(frozen$pheno)[sex == SEX_LVL]
  ph <- merge(ph, readRDS(split_file), by = "gsm"); ph <- merge(ph, ct[, c("gsm", CELLTYPES), with = FALSE], by = "gsm")
  ref <- names(which.max(colMeans(ph[, CELLTYPES, with = FALSE]))); comp <- setdiff(CELLTYPES, ref)
  M <- t(to_m(frozen$beta[panel, ph$gsm, drop = FALSE])); colnames(M) <- make.names(panel)
  D <- data.table(y = as.integer(ph$group == "RA"), fold = ph$fold, ph[, comp, with = FALSE], M)
  tr <- D[fold == "train"]; te <- D[fold == "test"]
  pn <- make.names(panel)
  f_panel <- as.formula(paste("y ~", paste(pn, collapse = "+"))); f_comp <- as.formula(paste("y ~", paste(comp, collapse = "+")))
  f_both <- as.formula(paste("y ~", paste(c(pn, comp), collapse = "+")))
  m_panel <- suppressWarnings(glm(f_panel, tr, family = binomial)); m_comp <- suppressWarnings(glm(f_comp, tr, family = binomial)); m_both <- suppressWarnings(glm(f_both, tr, family = binomial))
  ## residualised panel: composition regressed out with train-fold coefficients
  R_tr <- M[D$fold == "train", , drop = FALSE]; R_te <- M[D$fold == "test", , drop = FALSE]
  Xc_tr <- cbind(1, as.matrix(tr[, comp, with = FALSE])); Xc_te <- cbind(1, as.matrix(te[, comp, with = FALSE]))
  Bhat <- solve(crossprod(Xc_tr), crossprod(Xc_tr, R_tr)); R_tr <- R_tr - Xc_tr %*% Bhat; R_te <- R_te - Xc_te %*% Bhat
  m_res <- suppressWarnings(glm(y ~ ., data.frame(y = tr$y, R_tr, check.names = FALSE), family = binomial))
  sep <- any(abs(coef(m_both)) > 15, na.rm = TRUE) | any(abs(coef(m_panel)) > 15, na.rm = TRUE)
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
  fwrite(res, file.path(DIR$tab, sprintf("incremental_value_celltype_%s.csv", SEX_LABEL)))
  print(res[, .(fold, model, n, AUC, AUC_lo, AUC_hi, delong_p_panel_vs_composition, LRT_p_panel_beyond_composition)])
  png(file.path(DIR$fig, sprintf("incremental_value_roc_%s.png", SEX_LABEL)), FIG$w, FIG$h, res = FIG$res)
  y <- rocs$test_y; cols <- c(panel = "#C0392B", composition = "grey40", both = "#2E86C1", residualised_panel = "#27AE60")
  first <- TRUE
  for (nm in names(cols)) { r <- roc(y, rocs$test[[nm]], quiet = TRUE); if (first) { plot(r, col = cols[nm], lwd = 2.5, legacy.axes = TRUE, xlab = "1 - specificity (internal test)", ylab = "Sensitivity"); first <- FALSE } else lines(r, col = cols[nm], lwd = 2.5) }
  legend("bottomright", bty = "n", legend = sprintf("%s: AUC %.3f", names(cols), sapply(names(cols), function(nm) as.numeric(auc(roc(y, rocs$test[[nm]], quiet = TRUE))))), col = cols, lwd = 2.5)
  dev.off()
  res
}
all <- rbind(one("F", "female", F$split_female_rds), one("M", "male", F$split_male_rds))
fwrite(all, file.path(DIR$tab, "incremental_value_celltype_summary.csv")); log("DONE")
