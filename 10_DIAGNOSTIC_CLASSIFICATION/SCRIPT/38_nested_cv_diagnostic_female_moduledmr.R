#!/usr/bin/env Rscript
# =============================================================================
# 38_nested_cv_diagnostic_female_moduledmr.R -- diagnostic classifier for
# the female "module x DMR convergence"-fed panel (09_FEATURE_SELECTION/
# SCRIPT/06_feature_selection_moduledmr.R: candidates = CpGs that are BOTH
# members of the blue WGCNA disease module (merged10 network, FDR=1.75e-7)
# AND inside a genome-wide-significant female DMR -- see that script's
# header for the module-recency verification). Same nested-CV design as
# 25_nested_cv_diagnostic_female.R, tested against BOTH GSE111942 (reusing
# the 32_process_external_gse111942_fullbeta.R full-probe resource) and
# E-MTAB-6988 female subset (33_process_external_emtab6988_female_
# fullbeta.R), since both are valid matched-sex external cohorts for the
# female panel. PURELY ADDITIVE -- no earlier panel's file is touched.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages({ library(data.table); library(caret) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
KFOLD <- 10; REPEATS <- 5
SEX_LABEL <- "female"
eps <- 1e-6

## ---- 1. module x DMR-fed panel + full internal female stratum ------------------------
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female_moduledmr.csv"))
panel <- ev[n_votes >= 2, cpg]
log(sprintf("%s module x DMR-fed panel: %d CpGs", SEX_LABEL, length(panel)))

beta <- readRDS(F$beta_rds)
pheno_ct <- as.data.table(readRDS(F$pheno_celltype_rds))
keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno_ct <- pheno_ct[keep_smoke]; pheno_ct[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno_ct[sex == "F"])
present <- intersect(panel, rownames(beta))
beta_c <- pmin(pmax(beta[present, ph$gsm, drop = FALSE], eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
M_adj <- M
for (i in seq_len(nrow(M))) {
  fit <- lm(M[i, ] ~ ph$Neutro + ph$Eosino)
  cf <- coef(fit)
  M_adj[i, ] <- M[i, ] - cf["ph$Neutro"] * ph$Neutro - cf["ph$Eosino"] * ph$Eosino
}
X <- as.data.frame(t(M_adj)); colnames(X) <- present; panel <- present
y <- ph$group
log(sprintf("%s: nested CV on the FULL internal female stratum, n=%d (%s), %d CpGs (all present)",
            SEX_LABEL, nrow(X), paste(names(table(y)), table(y), sep = "=", collapse = ", "), length(panel)))

## ---- 2. outer K-fold x REPEATS, inner tuning ---------------------------------
alg_names <- c("rf", "logreg", "svm", "knn", "ann", "xgboost")
oof <- vector("list", length(alg_names)); names(oof) <- alg_names
for (nm in alg_names) oof[[nm]] <- data.table(rep = integer(0), gsm = character(0), prob = numeric(0), obs = character(0))

for (rp in seq_len(REPEATS)) {
  set.seed(1000 + rp)
  folds <- createFolds(y, k = KFOLD, returnTrain = FALSE)
  for (fi in seq_along(folds)) {
    te <- folds[[fi]]; tr <- setdiff(seq_along(y), te)
    fits_fold <- fit_panel_algorithms(X[tr, , drop = FALSE], y[tr], seed = 1000 * rp + fi)
    for (nm in alg_names) {
      p <- predict_prob_panel(fits_fold[[nm]], X[te, , drop = FALSE])
      oof[[nm]] <- rbind(oof[[nm]], data.table(rep = rp, gsm = ph$gsm[te], prob = p, obs = as.character(y[te])))
    }
    log(sprintf("%s: repeat %d/%d, outer fold %d/%d done", SEX_LABEL, rp, REPEATS, fi, KFOLD))
  }
}

nested_results <- rbindlist(lapply(alg_names, function(nm) {
  agg <- oof[[nm]][, .(prob = mean(prob), obs = obs[1]), by = gsm]
  a <- auc_ci_delong(agg$prob, factor(agg$obs, levels = c("Control", "RA")))
  data.table(algorithm = nm, nested_auc = a$auc, nested_lo = a$lo, nested_hi = a$hi)
}))
fits_all <- fit_panel_algorithms(X, y)
apparent <- rbindlist(lapply(alg_names, function(nm) {
  a <- auc_ci_delong(predict_prob_panel(fits_all[[nm]], X), y)
  data.table(algorithm = nm, apparent_auc = a$auc)
}))
nested_results <- merge(nested_results, apparent, by = "algorithm")
nested_results[, optimism := apparent_auc - nested_auc]
setorder(nested_results, -nested_auc)
fwrite(nested_results, file.path(DIR$tab, "nested_cv_diagnostic_female_moduledmr_summary.csv"))
print(nested_results)
log(sprintf("SUMMARY: module x DMR-fed female nested-CV internal AUC range=[%.3f, %.3f] (%d CpGs, vs original 7-CpG panel's [0.688,0.745])",
            min(nested_results$nested_auc), max(nested_results$nested_auc), length(panel)))
saveRDS(fits_all, file.path(DIR$proc, "diagnostic_panel_fits_female_moduledmr_nestedcv_fullfit.rds"))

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

## ---- 3a. external test: GSE111942 (full-beta) --------------------------------
gse <- readRDS(file.path(DIR$proc, "gse111942_external_fullbeta.rds"))
present_gse <- intersect(panel, rownames(gse$beta))
missing_gse <- setdiff(panel, present_gse)
if (length(missing_gse) > 0) log(sprintf("WARNING: %d/%d panel CpG(s) absent from GSE111942: %s", length(missing_gse), length(panel), paste(missing_gse, collapse = ", ")))
m_gse <- log2(pmin(pmax(gse$beta[present_gse, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(gse$beta[present_gse, , drop = FALSE], eps), 1 - eps)))
X_gse <- as.data.frame(t(m_gse)); colnames(X_gse) <- present_gse
for (mc in missing_gse) X_gse[[mc]] <- 0
X_gse <- X_gse[, panel, drop = FALSE]
y_gse <- factor(gse$pheno$group, levels = c("Control", "RA"))
res_gse <- rbindlist(lapply(alg_names, function(nm) {
  p <- predict_prob_panel(fits_all[[nm]], X_gse)
  a <- auc_ci_delong(p, y_gse); bc <- unclustered_boot_ci(p, y_gse)
  data.table(algorithm = nm, cohort = "GSE111942", external_auc = a$auc, delong_lo = a$lo, delong_hi = a$hi, boot_lo = bc["lo"], boot_hi = bc["hi"])
}))

## ---- 3b. external test: E-MTAB-6988 female subset (full-beta) ---------------
emtab <- readRDS(file.path(DIR$proc, "emtab6988_external_female_fullbeta.rds"))
present_emtab <- intersect(panel, rownames(emtab$beta))
missing_emtab <- setdiff(panel, present_emtab)
if (length(missing_emtab) > 0) log(sprintf("WARNING: %d/%d panel CpG(s) absent from E-MTAB-6988: %s", length(missing_emtab), length(panel), paste(missing_emtab, collapse = ", ")))
m_emtab <- log2(pmin(pmax(emtab$beta[present_emtab, , drop = FALSE], eps), 1 - eps) / (1 - pmin(pmax(emtab$beta[present_emtab, , drop = FALSE], eps), 1 - eps)))
X_emtab <- as.data.frame(t(m_emtab)); colnames(X_emtab) <- present_emtab
for (mc in missing_emtab) X_emtab[[mc]] <- 0
X_emtab <- X_emtab[, panel, drop = FALSE]
y_emtab <- emtab$pheno$group
fam_emtab <- emtab$pheno$family_id
family_ids_emtab <- unique(fam_emtab)
res_emtab <- rbindlist(lapply(alg_names, function(nm) {
  p <- predict_prob_panel(fits_all[[nm]], X_emtab)
  a <- auc_ci_delong(p, y_emtab); bc <- cluster_boot_ci(p, y_emtab, fam_emtab, family_ids_emtab)
  data.table(algorithm = nm, cohort = "E-MTAB-6988", external_auc = a$auc, delong_lo = a$lo, delong_hi = a$hi, boot_lo = bc["lo"], boot_hi = bc["hi"])
}))

res_all <- rbind(res_gse, res_emtab)
fwrite(res_all, file.path(DIR$tab, "nested_cv_diagnostic_female_moduledmr_with_external.csv"))
print(res_all)
log(sprintf("DONE. module x DMR-fed female panel (%d CpGs): GSE111942 AUC range=[%.3f,%.3f], E-MTAB-6988 AUC range=[%.3f,%.3f] (vs original 7-CpG panel's nested-CV-refit GSE111942=[0.249,0.576], E-MTAB-6988=[0.418,0.615])",
            length(panel), min(res_gse$external_auc), max(res_gse$external_auc), min(res_emtab$external_auc), max(res_emtab$external_auc)))
