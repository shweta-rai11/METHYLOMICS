#!/usr/bin/env Rscript
# =============================================================================
# 44_nested_cv_diagnostic_male_celldmc.R -- Pipeline 4 diagnostic classifier
# for the male CellDMC-derived panel (09_FEATURE_SELECTION/SCRIPT/08_
# feature_selection_celldmc.R's majority-vote, >=3-of-4-selector panel from
# the top-1,000-of-15,211-CpG bacon-corrected candidate pool, itself
# almost entirely B-cell coefficients -- see Section 2.Y.10's caution that
# this male result needs independent validation). Same nested-CV design as
# 23_/34_/37_nested_cv_diagnostic_male*.R; external test on E-MTAB-6988
# only (the only adequately powered male-inclusive external cohort; see
# Section 3.4.3b/3.4.6 for why GSE111942 is not usable for the male panel).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "diagnostic_eval_helpers.R"))
suppressMessages({ library(data.table); library(caret) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
KFOLD <- 10; REPEATS <- 5
SEX_LABEL <- "male"
eps <- 1e-6

## ---- 1. CellDMC-derived panel + full internal male stratum ------------------
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male_celldmc.csv"))
panel <- ev[n_votes >= 3, cpg]
log(sprintf("%s CellDMC-derived panel (majority, >=3/4 selectors): %d CpGs", SEX_LABEL, length(panel)))
stopifnot("majority panel is empty or too small for a meaningful classifier" = length(panel) >= 2)

beta <- readRDS(F$beta_rds)
pheno_ct <- as.data.table(readRDS(F$pheno_celltype_rds))
keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno_ct <- pheno_ct[keep_smoke]; pheno_ct[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno_ct[sex == "M"])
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
log(sprintf("%s: nested CV on the FULL internal male stratum, n=%d (%s), %d CpGs (all present)",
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
fwrite(nested_results, file.path(DIR$tab, "nested_cv_diagnostic_male_celldmc_summary.csv"))
print(nested_results)
log(sprintf("SUMMARY: CellDMC-derived male nested-CV internal AUC range=[%.3f, %.3f] (%d CpGs)",
            min(nested_results$nested_auc), max(nested_results$nested_auc), length(panel)))
saveRDS(fits_all, file.path(DIR$proc, "diagnostic_panel_fits_male_celldmc_nestedcv_fullfit.rds"))

## ---- 3. external test: E-MTAB-6988 male subset (full-beta) ------------------
emtab <- readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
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
fwrite(res_emtab, file.path(DIR$tab, "nested_cv_diagnostic_male_celldmc_with_external.csv"))
print(res_emtab)
log(sprintf("DONE. CellDMC-derived male panel (%d CpGs): E-MTAB-6988 AUC range=[%.3f,%.3f]",
            length(panel), min(res_emtab$external_auc), max(res_emtab$external_auc)))
