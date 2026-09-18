#!/usr/bin/env Rscript
# =============================================================================
# 18_cohortstd_external_male_emtab6988.R -- cohort-wise standardization fix
# for the male panel's E-MTAB-6988 external-validation null result
# (16_external_male_emtab6988_validation.R, 17_perprobe_external_
# emtab6988_male.R).
#
# DIAGNOSIS (established before writing this script, not assumed): comparing
# Control-only mean M-values between GSE42861 (training) and E-MTAB-6988
# (external) at the 5 panel CpGs showed a systematic additive shift of
# 0.005-0.022 beta units, 3-20x LARGER than the disease-associated
# RA-vs-Control difference the panel was selected on in the first place
# (0.0004-0.0053 beta units). A classifier trained to detect a signal that
# small is swamped by a cohort-level location shift that big the moment it
# is applied to a new cohort, independently of whether any real RA
# methylation signal exists at these CpGs. Additionally, the panel's
# CpG-CpG correlation structure (which the combined multivariate models
# exploit, unlike single-CpG models) does not transfer between cohorts
# (cg23207361/BAT2's correlation with the other 4 CpGs flips sign).
#
# FIX: unsupervised per-cohort standardization. Each cohort's panel-CpG
# M-values are centred and scaled using THAT COHORT'S OWN mean/SD (all
# samples, RA + Control pooled -- group labels are never used in computing
# the standardization, so this is not label leakage), before being handed
# to any model. This directly removes an additive/multiplicative
# cohort-level shift without touching the within-cohort disease contrast.
# This is standard practice in cross-cohort methylation/expression
# validation (a simplified, unsupervised relative of location-scale batch
# correction such as ComBat) and is a different, more targeted fix than the
# granulocyte-fraction regression used for the female panel's PBL/PBMC
# confound (Section 2.GG.2) -- E-MTAB-6988 is already the same tissue as
# GSE42861, so that specific confound does not apply here; this fixes a
# different (additive cohort/platform/population shift) problem.
#
# IMPORTANT ASYMMETRY, stated explicitly: the GSE42861 internal-test split
# is standardized using TRAINING-SPLIT-ONLY mean/SD (standard practice,
# no leakage from internal test into its own normalisation). E-MTAB-6988 is
# standardized using ITS OWN full-cohort mean/SD. This is deliberate, not
# an inconsistency: the whole point of the fix is that a genuinely new
# cohort's summary statistics are not known in advance and must be
# estimated from itself; using GSE42861's training mean/SD to standardize
# E-MTAB-6988 would not remove the cohort shift this script is correcting
# for. The caveat is that 24 external samples give a noisier mean/SD
# estimate than GSE42861's larger training split -- a real limitation of
# this cohort's size, not of the method.
#
# Reads (never writes) ensemble_votes_male.csv, gse42861_internal_panel_
# celltype_adjusted.rds, traintest_split_male.rds,
# emtab6988_external_male_panel.rds. Writes only new-filename outputs.
# Retrains all 6 algorithms (cannot reuse diagnostic_panel_fits_male.rds --
# those were fit on raw, unstandardized M-values).
#
# Run after 05_diagnostic_panel_male.R (panel/split convention) and
# 15_process_external_emtab6988_male.R (external cohort data).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2); library(patchwork)
  library(randomForest); library(glmnet); library(kernlab); library(nnet); library(xgboost)
  library(ChAMPdata)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
SEX_LABEL <- "male"

## ---- 1. panel + gene map (live) ------------------------------------------------
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel <- ev[n_votes >= 2, cpg]
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- setNames(ifelse(is.na(pf[panel, "gene"]) | pf[panel, "gene"] == "", "", as.character(pf[panel, "gene"])), panel)
log(sprintf("%s cohort-std: %d-CpG live panel: %s", SEX_LABEL, length(panel), paste(panel, collapse = ", ")))

## ---- 2. internal (GSE42861) train / internal-test, identical to 05/07 ---------
frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "M"])
eps <- 1e-6
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X_raw <- as.data.frame(t(m_panel)); colnames(X_raw) <- panel
y <- ph$group

split_dt <- readRDS(F$split_male_rds)
stopifnot(all(ph$gsm %in% split_dt$gsm), all(split_dt$gsm %in% ph$gsm))
fold <- split_dt$fold[match(ph$gsm, split_dt$gsm)]
train_idx <- which(fold == "train")
Xtr_raw <- X_raw[train_idx, ]; y_train <- y[train_idx]
Xit_raw <- X_raw[-train_idx, ]; y_itest <- y[-train_idx]

## ---- 3. external (E-MTAB-6988) --------------------------------------------------
ext <- readRDS(file.path(DIR$proc, "emtab6988_external_male_panel.rds"))
stopifnot(all(panel %in% rownames(ext$beta)))
m_ext <- log2(pmin(pmax(ext$beta, eps), 1 - eps) / (1 - pmin(pmax(ext$beta, eps), 1 - eps)))
Xex_raw <- as.data.frame(t(m_ext[panel, , drop = FALSE])); colnames(Xex_raw) <- panel
y_ext <- ext$pheno$group
fam_ext <- ext$pheno$family_id
log(sprintf("%s cohort-std: train n=%d, internal test n=%d, external (E-MTAB-6988) n=%d (%d families)",
            SEX_LABEL, nrow(Xtr_raw), nrow(Xit_raw), nrow(Xex_raw), uniqueN(fam_ext)))

## ---- 4. THE FIX: unsupervised per-cohort standardization -----------------------
# Training-split mean/SD applied to itself and to internal test (standard,
# no leakage). External cohort's OWN mean/SD applied to itself -- this is
# the cohort-shift-removing step (see header). Labels never enter this
# computation.
train_mean <- sapply(Xtr_raw, mean); train_sd <- sapply(Xtr_raw, sd)
ext_mean   <- sapply(Xex_raw, mean); ext_sd   <- sapply(Xex_raw, sd)
standardize <- function(df, mean_vec, sd_vec) as.data.frame(sweep(sweep(as.matrix(df), 2, mean_vec, "-"), 2, sd_vec, "/"))

X_train <- standardize(Xtr_raw, train_mean, train_sd)
X_itest <- standardize(Xit_raw, train_mean, train_sd)
X_ext   <- standardize(Xex_raw, ext_mean,   ext_sd)

shift_dt <- data.table(cpg = panel, gene = gene_map[panel],
                        train_mean = train_mean[panel], ext_mean = ext_mean[panel],
                        raw_shift = ext_mean[panel] - train_mean[panel])
log("cohort mean shift removed by standardization (external minus training, raw M-value scale):")
print(shift_dt)

## ---- 5. combined-panel: retrain all 6 algorithms on STANDARDIZED features -----
# preProcess = NULL for every algorithm now (data is already standardized
# uniformly above); leaving caret's own center/scale on top would
# re-standardize using train-fold statistics a second time, undoing the
# external-cohort-specific correction just applied.
ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                      classProbs = TRUE, summaryFunction = twoClassSummary,
                      savePredictions = "final", search = "grid")
grids <- list(
  rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = seq(1, length(panel)))),
  logreg  = list(method = "glmnet",    tuneGrid = expand.grid(alpha = seq(0, 1, 0.2), lambda = 10^seq(-4, 0, length.out = 10))),
  svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 2))),
  knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 2))),
  ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5, 7), decay = 10^seq(-4, 0, length.out = 5)))
)
fits <- list()
for (nm in names(grids)) {
  log(sprintf("%s cohort-std: tuning %s", SEX_LABEL, nm))
  set.seed(PARAM$seed)
  fits[[nm]] <- train(x = X_train, y = y_train, method = grids[[nm]]$method,
                       trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC", preProcess = NULL)
}
xgb_grid <- expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3), colsample_bytree = c(0.7, 1),
                         min_child_weight = 1, subsample = 1)
y_train_bin <- ifelse(y_train == "RA", 1, 0)
dtrain <- xgboost::xgb.DMatrix(data = as.matrix(X_train), label = y_train_bin)
xgb_grid$best_nrounds <- NA_integer_; xgb_grid$cv_auc <- NA_real_
for (i in seq_len(nrow(xgb_grid))) {
  set.seed(PARAM$seed)
  cvres <- xgboost::xgb.cv(data = dtrain, nrounds = 150, nfold = 10, verbose = 0, early_stopping_rounds = 20,
    params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = xgb_grid$max_depth[i], eta = xgb_grid$eta[i],
                  colsample_bytree = xgb_grid$colsample_bytree[i], min_child_weight = xgb_grid$min_child_weight[i], subsample = xgb_grid$subsample[i]))
  xgb_grid$best_nrounds[i] <- cvres$early_stop$best_iteration
  xgb_grid$cv_auc[i] <- cvres$evaluation_log$test_auc_mean[cvres$early_stop$best_iteration]
}
xgb_best <- xgb_grid[which.max(xgb_grid$cv_auc), ]
set.seed(PARAM$seed)
xgb_final <- xgboost::xgb.train(data = dtrain, nrounds = xgb_best$best_nrounds, verbose = 0,
  params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = xgb_best$max_depth, eta = xgb_best$eta,
                colsample_bytree = xgb_best$colsample_bytree, min_child_weight = xgb_best$min_child_weight, subsample = xgb_best$subsample))
fits[["xgboost"]] <- list(native_xgb = TRUE, model = xgb_final)

predict_prob <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  else predict(fit, newX, type = "prob")[, "RA"]
}
saveRDS(fits, file.path(DIR$proc, "diagnostic_panel_fits_male_cohortstd.rds"))

auc_ci <- function(probs, truth) {
  r <- roc(truth, probs, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
  ci_ <- ci.auc(r, method = "delong")
  list(auc = as.numeric(auc(r)), lo = ci_[1], hi = ci_[3])
}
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
  c(lo = unname(quantile(boot_auc, 0.025)), hi = unname(quantile(boot_auc, 0.975)))
}
family_ids <- unique(fam_ext)

results <- rbindlist(lapply(names(fits), function(nm) {
  p_train <- predict_prob(fits[[nm]], X_train); p_itest <- predict_prob(fits[[nm]], X_itest); p_ext <- predict_prob(fits[[nm]], X_ext)
  a_train <- auc_ci(p_train, y_train); a_itest <- auc_ci(p_itest, y_itest); a_ext <- auc_ci(p_ext, y_ext)
  bc <- cluster_boot_ci(p_ext, y_ext, fam_ext, family_ids)
  data.table(algorithm = nm,
             train_auc = a_train$auc, train_lo = a_train$lo, train_hi = a_train$hi,
             internal_test_auc = a_itest$auc, internal_test_lo = a_itest$lo, internal_test_hi = a_itest$hi,
             external_test_auc = a_ext$auc, external_delong_lo = a_ext$lo, external_delong_hi = a_ext$hi,
             external_boot_lo = bc["lo"], external_boot_hi = bc["hi"])
}))
setorder(results, -external_test_auc)
fwrite(results, file.path(DIR$tab, "diagnostic_panel_auc_male_cohortstd.csv"))
print(results)

## ---- 6. before/after comparison table ------------------------------------------
raw_ext <- fread(file.path(DIR$tab, "external_male_emtab6988_auc.csv"))[, .(algorithm, auc_raw = auc)]
cmp <- merge(raw_ext, results[, .(algorithm, auc_cohortstd = external_test_auc,
                                   lo_cohortstd = external_delong_lo, hi_cohortstd = external_delong_hi)],
             by = "algorithm")
setorder(cmp, -auc_cohortstd)
fwrite(cmp, file.path(DIR$tab, "external_male_emtab6988_before_after_cohortstd.csv"))
log("BEFORE (raw M-values) vs AFTER (per-cohort standardized) external AUC:")
print(cmp)
log(sprintf("SUMMARY: raw external AUC range=[%.3f, %.3f], cohort-standardized external AUC range=[%.3f, %.3f]",
            min(cmp$auc_raw), max(cmp$auc_raw), min(cmp$auc_cohortstd), max(cmp$auc_cohortstd)))

## ---- 7. ROC figure (3-panel: train | internal test | external test, standardized) --
alg_colors <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#e6ab02", "#17becf"), names(fits))
alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")
make_alg_roc_panel <- function(Xs, ys, panel_title) {
  curve_dt <- rbindlist(lapply(names(fits), function(nm) {
    p <- predict_prob(fits[[nm]], Xs)
    r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
    a <- as.numeric(auc(r))
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, curve = sprintf("%s (area = %.2f)", alg_display[nm], a), nm = nm)
  }))
  setorder(curve_dt, nm, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = nm][match(names(fits), nm), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(alg_colors, curve_levels); col_map[diag_label] <- "#7f4f24"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label), aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"), panel.grid.minor = element_blank())
}
p_train <- make_alg_roc_panel(X_train, y_train, "Combined panel ROC, cohort-standardized (training)")
p_itest <- make_alg_roc_panel(X_itest, y_itest, "Combined panel ROC, cohort-standardized (internal test)")
p_ext   <- make_alg_roc_panel(X_ext,   y_ext,   "Combined panel ROC, cohort-standardized (external, E-MTAB-6988)")
combined <- p_train + p_itest + p_ext + plot_layout(ncol = 3, nrow = 1)  # fills the full canvas, no blank cell
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_male_EMTAB6988_COHORTSTD.png"), combined,
       width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")

## ---- 8. per-CpG (single-probe), cohort-standardized, best algorithm by internal test --
make_grids_pp <- function() list(
  rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = 1)),
  logreg  = list(method = "glm",       tuneGrid = NULL),
  svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 3))),
  knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 4))),
  ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5), decay = 10^seq(-4, 0, length.out = 3)))
)
xgb_grid_template <- expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3), colsample_bytree = 1, min_child_weight = 1, subsample = 1)
predict_prob_pp <- function(fit, newx_vec) {
  newX <- data.frame(x = newx_vec)
  if (is.list(fit) && isTRUE(fit$native_xgb)) predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX))) else predict(fit, newX, type = "prob")[, "RA"]
}
fit_xgb_pp <- function(df_train, y_tr) {
  y_bin <- ifelse(y_tr == "RA", 1, 0)
  dtrain_ <- xgboost::xgb.DMatrix(data = as.matrix(df_train), label = y_bin)
  g <- xgb_grid_template; g$best_nrounds <- NA_integer_; g$cv_auc <- NA_real_
  for (i in seq_len(nrow(g))) {
    set.seed(PARAM$seed)
    cvres <- xgboost::xgb.cv(data = dtrain_, nrounds = 100, nfold = 10, verbose = 0, early_stopping_rounds = 15,
      params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = g$max_depth[i], eta = g$eta[i],
                    colsample_bytree = g$colsample_bytree[i], min_child_weight = g$min_child_weight[i], subsample = g$subsample[i]))
    g$best_nrounds[i] <- cvres$early_stop$best_iteration
    g$cv_auc[i] <- cvres$evaluation_log$test_auc_mean[cvres$early_stop$best_iteration]
  }
  gbest <- g[which.max(g$cv_auc), ]
  set.seed(PARAM$seed)
  xgb_final_ <- xgboost::xgb.train(data = dtrain_, nrounds = gbest$best_nrounds, verbose = 0,
    params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = gbest$max_depth, eta = gbest$eta,
                  colsample_bytree = gbest$colsample_bytree, min_child_weight = gbest$min_child_weight, subsample = gbest$subsample))
  list(native_xgb = TRUE, model = xgb_final_)
}
auc_of_pp <- function(fit, xs, ys) {
  r <- tryCatch(roc(ys, predict_prob_pp(fit, xs), levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
  if (is.null(r)) NA_real_ else as.numeric(auc(r))
}
fit_one_cpg_pp <- function(cpg_id) {
  df_train <- data.frame(x = X_train[[cpg_id]])
  grids <- make_grids_pp(); fits_ <- list()
  for (nm in names(grids)) {
    set.seed(PARAM$seed)
    fits_[[nm]] <- suppressWarnings(train(x = df_train, y = y_train, method = grids[[nm]]$method, trControl = ctrl,
                          tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC", preProcess = NULL))
  }
  fits_[["xgboost"]] <- fit_xgb_pp(df_train, y_train)
  fits_
}
log(sprintf("%s cohort-std: per-CpG tuning x %d CpGs", SEX_LABEL, length(panel)))
pp_all <- rbindlist(lapply(panel, function(cpg_id) {
  log(sprintf("%s cohort-std: fitting %s (%s)", SEX_LABEL, cpg_id, gene_map[cpg_id]))
  fits_ <- fit_one_cpg_pp(cpg_id)
  rbindlist(lapply(names(fits_), function(nm) {
    data.table(cpg = cpg_id, gene = gene_map[cpg_id], algorithm = nm,
               train_auc = auc_of_pp(fits_[[nm]], X_train[[cpg_id]], y_train),
               internal_test_auc = auc_of_pp(fits_[[nm]], X_itest[[cpg_id]], y_itest),
               external_test_auc = auc_of_pp(fits_[[nm]], X_ext[[cpg_id]], y_ext))
  }))
}))
fwrite(pp_all, file.path(DIR$tab, "diagnostic_perprobe_all_algorithms_male_EMTAB6988_COHORTSTD.csv"))
pp_best <- pp_all[pp_all[, .I[which.max(internal_test_auc)], by = cpg]$V1]
setorder(pp_best, -external_test_auc)
fwrite(pp_best, file.path(DIR$tab, "diagnostic_perprobe_auc_male_EMTAB6988_COHORTSTD.csv"))
print(pp_best)

pp_raw <- fread(file.path(DIR$tab, "diagnostic_perprobe_auc_male_EMTAB6988_EXTERNAL.csv"))[, .(cpg, gene, auc_raw = external_test_auc)]
pp_cmp <- merge(pp_raw, pp_best[, .(cpg, auc_cohortstd = external_test_auc)], by = "cpg")
setorder(pp_cmp, -auc_cohortstd)
fwrite(pp_cmp, file.path(DIR$tab, "diagnostic_perprobe_before_after_cohortstd_male.csv"))
log("BEFORE (raw) vs AFTER (cohort-standardized) per-CpG external AUC:")
print(pp_cmp)

log(sprintf("DONE. Combined-panel external AUC range: raw=[%.3f,%.3f] -> cohort-std=[%.3f,%.3f]. Per-CpG external AUC range: raw=[%.3f,%.3f] -> cohort-std=[%.3f,%.3f]",
            min(cmp$auc_raw), max(cmp$auc_raw), min(cmp$auc_cohortstd), max(cmp$auc_cohortstd),
            min(pp_cmp$auc_raw), max(pp_cmp$auc_raw), min(pp_cmp$auc_cohortstd), max(pp_cmp$auc_cohortstd)))
