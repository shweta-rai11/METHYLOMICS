#!/usr/bin/env Rscript
# =============================================================================
# 17_perprobe_external_emtab6988_male.R -- per-CpG (single-probe) diagnostic
# performance for each male majority-vote panel CpG individually, evaluated
# on train / internal test (GSE42861, identical construction to
# 07_diagnostic_perprobe_male.R) AND, newly, the E-MTAB-6988 external test
# set (15_process_external_emtab6988_male.R). Fills the gap flagged in
# METHODS_diagnostic_classifier.md's 2026-09-16 update: the combined-panel
# external test (16_external_male_emtab6988_validation.R) was a null result,
# but whether that null result holds at the single-CpG level is a separate
# question that per-probe external testing answers directly, the same way
# 06_diagnostic_perprobe_female.R already does for the female panel against
# GSE111942.
#
# Same six-algorithm-per-CpG tuning as 07_diagnostic_perprobe_male.R (see
# that script's header, and 06_diagnostic_perprobe_female.R Section 1, for
# the full rationale: glm substituted for glmnet since regularisation over
# a single coefficient is undefined; gene symbols resolved live from
# ChAMPdata::probe.features so this does not break when the panel changes).
#
# Reads (never writes) ensemble_votes_male.csv, gse42861_internal_panel_
# celltype_adjusted.rds, traintest_split_male.rds, and
# emtab6988_external_male_panel.rds. Writes only new-filename outputs
# (diagnostic_perprobe_{auc,all_algorithms}_male_EMTAB6988_EXTERNAL.csv,
# diagnostic_perprobe_roc_male_EMTAB6988_EXTERNAL.png) -- does not touch
# 07's own outputs, per the repo-wide coordination note in
# 15_process_external_emtab6988_male.R.
#
# Run after 07_diagnostic_perprobe_male.R (panel/gene-map convention) and
# 15_process_external_emtab6988_male.R (external cohort data).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2); library(patchwork)
  library(randomForest); library(glmnet); library(kernlab); library(nnet); library(xgboost)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
SEX_LABEL <- "male"

## ---- 1. panel + gene map (live, matches whatever 07_diagnostic_perprobe_male.R would use today) --
ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel <- ev[n_votes >= 2, cpg]
suppressMessages(library(ChAMPdata))
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- setNames(ifelse(is.na(pf[panel, "gene"]) | pf[panel, "gene"] == "", "", as.character(pf[panel, "gene"])), panel)
log(sprintf("%s per-probe external: %d-CpG live panel: %s", SEX_LABEL,
            length(panel), paste(sprintf("%s (%s)", panel, ifelse(nzchar(gene_map[panel]), gene_map[panel], "no gene")), collapse = ", ")))

## ---- 2. internal (GSE42861) train / internal-test -- identical construction to 07 --
frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno <- as.data.table(frozen$pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno[, group := factor(group, levels = c("Control", "RA"))]
ph <- droplevels(pheno[sex == "M"])
eps <- 1e-6
stopifnot(all(panel %in% rownames(frozen$beta)))
beta_panel <- frozen$beta[panel, ph$gsm]
m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
X <- as.data.frame(t(m_panel)); colnames(X) <- panel
y <- ph$group

split_dt <- readRDS(F$split_male_rds)
stopifnot(all(ph$gsm %in% split_dt$gsm), all(split_dt$gsm %in% ph$gsm))
fold <- split_dt$fold[match(ph$gsm, split_dt$gsm)]
train_idx <- which(fold == "train")
X_train <- X[train_idx, ]; y_train <- y[train_idx]
X_itest <- X[-train_idx, ]; y_itest <- y[-train_idx]
log(sprintf("%s per-probe external: train n=%d, internal test n=%d", SEX_LABEL, nrow(X_train), nrow(X_itest)))

## ---- 3. external (E-MTAB-6988) -------------------------------------------------
ext <- readRDS(file.path(DIR$proc, "emtab6988_external_male_panel.rds"))
present_probes <- intersect(panel, rownames(ext$beta))
stopifnot("all live panel CpGs must be present in the processed E-MTAB-6988 data" = length(present_probes) == length(panel))
m_ext <- log2(pmin(pmax(ext$beta, eps), 1 - eps) / (1 - pmin(pmax(ext$beta, eps), 1 - eps)))
X_ext <- as.data.frame(t(m_ext[panel, , drop = FALSE])); colnames(X_ext) <- panel
y_ext <- ext$pheno$group
fam_ext <- ext$pheno$family_id
log(sprintf("%s per-probe external: E-MTAB-6988 n=%d (%s), %d families",
            SEX_LABEL, nrow(X_ext), paste(names(table(y_ext)), table(y_ext), sep = "=", collapse = ", "), uniqueN(fam_ext)))

## ---- 4. per-CpG, per-algorithm tuned fits (identical grids/design to 07) -------
ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                      classProbs = TRUE, summaryFunction = twoClassSummary,
                      savePredictions = "final", search = "grid")

make_grids <- function() list(
  rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = 1)),
  logreg  = list(method = "glm",       tuneGrid = NULL),
  svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 3))),
  knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 4))),
  ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5), decay = 10^seq(-4, 0, length.out = 3)))
)
xgb_grid_template <- expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3),
                                  colsample_bytree = 1, min_child_weight = 1, subsample = 1)

predict_prob <- function(fit, newx_vec) {
  newX <- data.frame(x = newx_vec)
  if (is.list(fit) && isTRUE(fit$native_xgb)) predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  else predict(fit, newX, type = "prob")[, "RA"]
}

fit_xgb <- function(df_train) {
  y_bin <- ifelse(y_train == "RA", 1, 0)
  dtrain <- xgboost::xgb.DMatrix(data = as.matrix(df_train), label = y_bin)
  g <- xgb_grid_template; g$best_nrounds <- NA_integer_; g$cv_auc <- NA_real_
  for (i in seq_len(nrow(g))) {
    set.seed(PARAM$seed)
    cvres <- xgboost::xgb.cv(data = dtrain, nrounds = 100, nfold = 10, verbose = 0, early_stopping_rounds = 15,
      params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = g$max_depth[i], eta = g$eta[i],
                    colsample_bytree = g$colsample_bytree[i], min_child_weight = g$min_child_weight[i], subsample = g$subsample[i]))
    g$best_nrounds[i] <- cvres$early_stop$best_iteration
    g$cv_auc[i] <- cvres$evaluation_log$test_auc_mean[cvres$early_stop$best_iteration]
  }
  gbest <- g[which.max(g$cv_auc), ]
  set.seed(PARAM$seed)
  xgb_final <- xgboost::xgb.train(data = dtrain, nrounds = gbest$best_nrounds, verbose = 0,
    params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = gbest$max_depth, eta = gbest$eta,
                  colsample_bytree = gbest$colsample_bytree, min_child_weight = gbest$min_child_weight, subsample = gbest$subsample))
  list(native_xgb = TRUE, model = xgb_final)
}

fit_one_cpg <- function(cpg_id) {
  df_train <- data.frame(x = X_train[[cpg_id]])
  grids <- make_grids()
  fits <- list()
  for (nm in names(grids)) {
    set.seed(PARAM$seed)
    fits[[nm]] <- suppressWarnings(train(x = df_train, y = y_train, method = grids[[nm]]$method,
                         trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC",
                         preProcess = if (nm %in% c("svm", "knn", "ann")) c("center", "scale") else NULL))
  }
  fits[["xgboost"]] <- fit_xgb(df_train)
  fits
}

auc_of <- function(fit, xs, ys) {
  r <- tryCatch(roc(ys, predict_prob(fit, xs), levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
  if (is.null(r)) NA_real_ else as.numeric(auc(r))
}

log(sprintf("%s: tuning 6 algorithms x %d CpGs (train/internal-test/external)", SEX_LABEL, length(panel)))
all_results <- rbindlist(lapply(panel, function(cpg_id) {
  log(sprintf("%s: fitting %s (%s)", SEX_LABEL, cpg_id, gene_map[cpg_id]))
  fits <- fit_one_cpg(cpg_id)
  rbindlist(lapply(names(fits), function(nm) {
    data.table(cpg = cpg_id, gene = gene_map[cpg_id], algorithm = nm,
               train_auc = auc_of(fits[[nm]], X_train[[cpg_id]], y_train),
               internal_test_auc = auc_of(fits[[nm]], X_itest[[cpg_id]], y_itest),
               external_test_auc = auc_of(fits[[nm]], X_ext[[cpg_id]], y_ext))
  }))
}))
fwrite(all_results, file.path(DIR$tab, sprintf("diagnostic_perprobe_all_algorithms_%s_EMTAB6988_EXTERNAL.csv", SEX_LABEL)))

## ---- 5. best algorithm per CpG (selected by INTERNAL-test AUC, same rule as 07, --
## so external AUC here is a genuine out-of-sample number for the algorithm choice
## that would have been made without ever looking at the external cohort) --------
best_per_cpg <- all_results[all_results[, .I[which.max(internal_test_auc)], by = cpg]$V1]
setorder(best_per_cpg, -internal_test_auc)
fwrite(best_per_cpg, file.path(DIR$tab, sprintf("diagnostic_perprobe_auc_%s_EMTAB6988_EXTERNAL.csv", SEX_LABEL)))
print(best_per_cpg)
log(sprintf("SUMMARY: external (E-MTAB-6988) per-CpG AUC range=[%.3f, %.3f], median=%.3f across %d CpGs (best-tuned algorithm per CpG, selected by internal-test AUC only)",
            min(best_per_cpg$external_test_auc, na.rm = TRUE), max(best_per_cpg$external_test_auc, na.rm = TRUE),
            median(best_per_cpg$external_test_auc, na.rm = TRUE), nrow(best_per_cpg)))

## ---- 6. per-probe ROC figure (train | internal test | external test) ----------
best_alg_of <- setNames(best_per_cpg$algorithm, best_per_cpg$cpg)
best_fits <- setNames(vector("list", length(panel)), panel)
for (cpg_id in panel) {
  df_train <- data.frame(x = X_train[[cpg_id]])
  nm <- best_alg_of[[cpg_id]]
  if (nm == "xgboost") {
    best_fits[[cpg_id]] <- fit_xgb(df_train)
  } else {
    grids <- make_grids()
    set.seed(PARAM$seed)
    best_fits[[cpg_id]] <- suppressWarnings(train(x = df_train, y = y_train, method = grids[[nm]]$method,
                              trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC",
                              preProcess = if (nm %in% c("svm", "knn", "ann")) c("center", "scale") else NULL))
  }
}

gene_colors <- setNames(colorRampPalette(c("#1f77b4","#ff7f0e","#2ca02c","#d62728","#e6ab02","#17becf","#9467bd"))(length(panel)), panel)
alg_display <- c(rf = "RF", logreg = "LogReg", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")

make_final_roc_panel <- function(Xs, ys, panel_title) {
  label_of <- character(0)
  curve_dt <- rbindlist(lapply(panel, function(cpg_id) {
    p <- predict_prob(best_fits[[cpg_id]], Xs[[cpg_id]])
    r <- tryCatch(roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    a <- as.numeric(auc(r))
    gene_lab <- if (nzchar(gene_map[cpg_id])) gene_map[cpg_id] else cpg_id
    label_of[cpg_id] <<- sprintf("%s, %s (area = %.2f)", gene_lab, alg_display[best_alg_of[[cpg_id]]], a)
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, cpg = cpg_id)
  }))
  setorder(curve_dt, cpg, fpr, tpr)
  curve_dt[, curve := label_of[cpg]]
  curve_levels <- unname(label_of[intersect(panel, names(label_of))])
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(gene_colors[names(label_of)], curve_levels); col_map[diag_label] <- "#7f4f24"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
              aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 6.3), legend.key.height = unit(0.32, "cm"),
          panel.grid.minor = element_blank())
}

p_train <- make_final_roc_panel(X_train, y_train, "Per-gene ROC (training cohort, best-tuned algorithm)")
p_itest <- make_final_roc_panel(X_itest, y_itest, "Per-gene ROC (internal test, best-tuned algorithm)")
p_ext   <- make_final_roc_panel(X_ext,   y_ext,   "Per-gene ROC (external test, E-MTAB-6988, best-tuned algorithm)")
combined <- p_train + p_itest + p_ext + plot_layout(ncol = 3, nrow = 1)  # shared FIG canvas: fills the full canvas, no blank cell
ggsave(file.path(DIR$fig, sprintf("diagnostic_perprobe_roc_%s_EMTAB6988_EXTERNAL.png", SEX_LABEL)), combined,
       width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log(sprintf("%s: saved per-probe external ROC figure and tables", SEX_LABEL))
log("DONE.")
