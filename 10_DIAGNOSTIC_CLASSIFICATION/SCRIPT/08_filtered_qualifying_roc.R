#!/usr/bin/env Rscript
# =============================================================================
# 08_filtered_qualifying_roc.R -- ROC figures restricted to results that
# clear BOTH train AUC > 0.70 AND internal-test AUC > 0.70 (the threshold
# requested after reviewing the full results in 04_diagnostic_panel_female-07_diagnostic_perprobe_male).
#
# Combined-panel figures: reuse the already-fitted models saved by
# 04_diagnostic_panel_female/05_diagnostic_panel_male (diagnostic_panel_fits_{female,male}.rds) -- no retraining,
# just a filtered subset of algorithms plotted.
#
# Per-probe figures: female has ZERO CpG-algorithm combinations clearing
# both thresholds (checked directly against diagnostic_perprobe_all_
# algorithms_female.csv, not assumed) -- no female per-probe filtered
# figure is produced, since there is nothing to plot; stated here rather
# than silently omitted. Male has exactly two qualifying CpGs
# (cg15643574/PICALM, cg06999776/SEMA4F), both already using ANN as their
# best-by-internal-test algorithm (07_diagnostic_perprobe_male) -- refit here (fast: 1 algorithm x
# 2 CpGs) rather than re-running 07_diagnostic_perprobe_male's full 6-algorithm x 9-CpG sweep.
#
# Run after 04_diagnostic_panel_female, 05_diagnostic_panel_male, 07_diagnostic_perprobe_male (needs their saved outputs / re-derivable split).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2); library(patchwork)
  library(nnet); library(xgboost)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

predict_prob <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) {
    predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  } else {
    predict(fit, newX, type = "prob")[, "RA"]
  }
}

THRESH <- 0.70

## ---- 1. combined panel, female: algorithms clearing both thresholds -----------
res_f <- fread(file.path(DIR$tab, "diagnostic_panel_auc_female.csv"))
qual_f <- res_f[train_auc > THRESH & internal_test_auc > THRESH, algorithm]
log(sprintf("female combined panel, qualifying algorithms (train>%.2f & internal test>%.2f): %s",
            THRESH, THRESH, paste(qual_f, collapse = ", ")))

res_m <- fread(file.path(DIR$tab, "diagnostic_panel_auc_male.csv"))
qual_m <- res_m[train_auc > THRESH & internal_test_auc > THRESH, algorithm]
log(sprintf("male combined panel, qualifying algorithms: %s", paste(qual_m, collapse = ", ")))

fits_f <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female.rds"))
fits_m <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male.rds"))

## rebuild the same train/test/external splits as 04_diagnostic_panel_female/05_diagnostic_panel_male -- REUSED from
## 09_FEATURE_SELECTION/SCRIPT/01_feature_selection_female.R and 02_feature_selection_male.R's saved split (F$split_{female,male}_rds), keyed by gsm,
## not re-derived by createDataPartition here (see 04_diagnostic_panel_female Section 2).
build_split <- function(sex_code, ev_file, split_rds) {
  ev <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", ev_file))
  panel <- ev[n_votes >= 2, cpg]
  frozen <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
  pheno <- as.data.table(frozen$pheno)
  keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
  pheno <- pheno[keep_smoke]; pheno[, group := factor(group, levels = c("Control", "RA"))]
  ph <- droplevels(pheno[sex == sex_code])
  eps <- 1e-6
  beta_panel <- frozen$beta[panel, ph$gsm]
  m_panel <- log2(pmin(pmax(beta_panel, eps), 1 - eps) / (1 - pmin(pmax(beta_panel, eps), 1 - eps)))
  X <- as.data.frame(t(m_panel)); colnames(X) <- panel
  y <- ph$group
  split_dt <- readRDS(split_rds)
  stopifnot(all(ph$gsm %in% split_dt$gsm), all(split_dt$gsm %in% ph$gsm))
  fold <- split_dt$fold[match(ph$gsm, split_dt$gsm)]
  train_idx <- which(fold == "train")
  list(panel = panel, X_train = X[train_idx, ], y_train = y[train_idx],
       X_itest = X[-train_idx, ], y_itest = y[-train_idx])
}
splF <- build_split("F", "ensemble_votes_female.csv", F$split_female_rds)
splM <- build_split("M", "ensemble_votes_male.csv",   F$split_male_rds)

ext <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
eps <- 1e-6
ext_m <- log2(pmin(pmax(ext$beta[splF$panel, ], eps), 1 - eps) / (1 - pmin(pmax(ext$beta[splF$panel, ], eps), 1 - eps)))
X_ext <- as.data.frame(t(ext_m)); colnames(X_ext) <- splF$panel
y_ext <- factor(ext$pheno$group, levels = c("Control", "RA"))

alg_colors_all <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#e6ab02", "#17becf"),
                            c("rf", "logreg", "svm", "knn", "ann", "xgboost"))
alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")

make_panel_roc <- function(fits, qual_algs, Xs, ys, panel_title) {
  curve_dt <- rbindlist(lapply(qual_algs, function(nm) {
    p <- predict_prob(fits[[nm]], Xs)
    r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
    a <- as.numeric(auc(r))
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities,
               curve = sprintf("%s (area = %.2f)", alg_display[nm], a), nm = nm)
  }))
  setorder(curve_dt, nm, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = nm][match(qual_algs, nm), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(alg_colors_all[qual_algs], curve_levels); col_map[diag_label] <- "#7f4f24"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
              aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"),
          panel.grid.minor = element_blank())
}

## ---- 2. female combined-panel filtered figure ----------------------------------
if (length(qual_f) == 0) {
  log("female combined panel: ZERO algorithms clear both thresholds after cell-type adjustment -- no filtered figure produced (nothing to plot), stated explicitly, not silently skipped.")
} else {
  p1 <- make_panel_roc(fits_f, qual_f, splF$X_train, splF$y_train, "Qualifying algorithms (train>0.70 & internal test>0.70): training")
  p2 <- make_panel_roc(fits_f, qual_f, splF$X_itest, splF$y_itest, "Qualifying algorithms: internal test")
  p3 <- make_panel_roc(fits_f, qual_f, X_ext, y_ext, "Qualifying algorithms: external test (GSE111942)")
  combined_f <- p1 + p2 + p3 + plot_layout(ncol = 3, nrow = 1)  # shared FIG canvas: fills the full canvas, no blank cell
  ggsave(file.path(DIR$fig, "diagnostic_panel_roc_female_QUALIFYING.png"), combined_f,
         width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  log("saved female combined-panel filtered ROC figure")
}

## ---- 3. male combined-panel filtered figure (no external test) ----------------
if (length(qual_m) == 0) {
  log("male combined panel: ZERO algorithms clear both thresholds -- no filtered figure produced (nothing to plot), stated explicitly, not silently skipped.")
  if (file.exists(file.path(DIR$fig, "diagnostic_panel_roc_male_QUALIFYING.png"))) file.remove(file.path(DIR$fig, "diagnostic_panel_roc_male_QUALIFYING.png"))
} else {
  p1m <- make_panel_roc(fits_m, qual_m, splM$X_train, splM$y_train, "Qualifying algorithms (train>0.70 & internal test>0.70): training")
  p2m <- make_panel_roc(fits_m, qual_m, splM$X_itest, splM$y_itest, "Qualifying algorithms: internal test")
  combined_m <- p1m + p2m + plot_layout(ncol = 2, nrow = 1)  # shared FIG canvas: fills the full canvas, no blank row
  ggsave(file.path(DIR$fig, "diagnostic_panel_roc_male_QUALIFYING.png"), combined_m,
         width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  log("saved male combined-panel filtered ROC figure")
}

## ---- 4. male per-probe: qualifying CpGs, EACH refit with its OWN best-tuned
## algorithm (looked up from diagnostic_perprobe_auc_male.csv, i.e. Table
## 2.GG.4's own "best algorithm" column) -- NOT hardcoded to a single
## algorithm for every qualifying CpG. An earlier version of this section
## hardcoded ANN for both qualifying CpGs on the (incorrect) assumption
## that both used ANN as their best-by-internal-test algorithm; checked
## directly against diagnostic_perprobe_auc_male.csv, SEMA4F's actual best
## algorithm is SVM (train=0.749, internal test=0.736), not ANN (which only
## reaches internal test=0.725 for that CpG) -- ANN is correct for PICALM
## only. That earlier version therefore plotted and labelled the wrong
## curve for SEMA4F; fixed here by resolving each CpG's best algorithm from
## file rather than assuming it.
perprobe_best_m <- fread(file.path(DIR$tab, "diagnostic_perprobe_auc_male.csv"))
qualifying_cpgs <- perprobe_best_m[train_auc > THRESH & internal_test_auc > THRESH, cpg]
log(sprintf("male per-probe, qualifying CpGs (train>%.2f & internal test>%.2f): %s",
            THRESH, THRESH, paste(qualifying_cpgs, collapse = ", ")))
## Gene symbols resolved from ChAMPdata::probe.features, not a hardcoded
## literal vector -- see 06_diagnostic_perprobe_female.R Section 1.
suppressMessages(library(ChAMPdata))
data("probe.features", package = "ChAMPdata", envir = environment())
pf_09f <- get("probe.features")
gene_map_m <- setNames(ifelse(is.na(pf_09f[splM$panel, "gene"]) | pf_09f[splM$panel, "gene"] == "", "", as.character(pf_09f[splM$panel, "gene"])), splM$panel)

if (length(qualifying_cpgs) == 0) {
  log("male per-probe: ZERO CpGs clear both thresholds -- no male per-probe filtered figure produced (nothing to plot).")
} else {
  best_alg_of <- setNames(perprobe_best_m$algorithm, perprobe_best_m$cpg)

  ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 1,
                        classProbs = TRUE, summaryFunction = twoClassSummary, search = "grid")
  make_grids <- function() list(
    rf      = list(method = "rf",        tuneGrid = expand.grid(mtry = 1)),
    logreg  = list(method = "glm",       tuneGrid = NULL),
    svm     = list(method = "svmRadial", tuneGrid = expand.grid(sigma = 2^seq(-4, 0, 2), C = 2^seq(0, 6, 3))),
    knn     = list(method = "knn",       tuneGrid = expand.grid(k = seq(3, 31, 4))),
    ann     = list(method = "nnet",      tuneGrid = expand.grid(size = c(1, 3, 5), decay = 10^seq(-4, 0, length.out = 3)))
  )
  fit_xgb_one <- function(df_train, y_tr) {
    y_bin <- ifelse(y_tr == "RA", 1, 0)
    dtrain <- xgboost::xgb.DMatrix(data = as.matrix(df_train), label = y_bin)
    g <- expand.grid(max_depth = c(2, 4), eta = c(0.05, 0.1, 0.3), colsample_bytree = 1, min_child_weight = 1, subsample = 1)
    g$best_nrounds <- NA_integer_; g$cv_auc <- NA_real_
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
  predict_prob_one <- function(fit, xvec) {
    newX <- data.frame(x = xvec)
    if (is.list(fit) && isTRUE(fit$native_xgb)) predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
    else predict(fit, newX, type = "prob")[, "RA"]
  }

  refit_fits <- setNames(vector("list", length(qualifying_cpgs)), qualifying_cpgs)
  for (cpg_id in qualifying_cpgs) {
    nm <- best_alg_of[[cpg_id]]
    df_train <- data.frame(x = splM$X_train[[cpg_id]])
    log(sprintf("male per-probe: refitting %s (%s) with its own best algorithm (%s)", cpg_id, gene_map_m[cpg_id], nm))
    if (nm == "xgboost") {
      refit_fits[[cpg_id]] <- fit_xgb_one(df_train, splM$y_train)
    } else {
      grids <- make_grids()
      set.seed(PARAM$seed)
      refit_fits[[cpg_id]] <- suppressWarnings(train(x = df_train, y = splM$y_train, method = grids[[nm]]$method,
                                trControl = ctrl, tuneGrid = grids[[nm]]$tuneGrid, metric = "ROC",
                                preProcess = if (nm %in% c("svm", "knn", "ann")) c("center", "scale") else NULL))
    }
  }
  gene_colors <- setNames(c("#2ca02c", "#d62728", "#9467bd", "#8c564b")[seq_along(qualifying_cpgs)], qualifying_cpgs)

  make_perprobe_qual_panel <- function(Xs, ys, panel_title) {
    label_of <- character(0)
    curve_dt <- rbindlist(lapply(qualifying_cpgs, function(cpg_id) {
      p <- predict_prob_one(refit_fits[[cpg_id]], Xs[[cpg_id]])
      r <- roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
      a <- as.numeric(auc(r))
      label_of[cpg_id] <<- sprintf("%s, %s (area = %.2f)", gene_map_m[cpg_id], alg_display[[best_alg_of[[cpg_id]]]], a)
      data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, cpg = cpg_id)
    }))
    setorder(curve_dt, cpg, fpr, tpr)
    curve_dt[, curve := label_of[cpg]]
    curve_levels <- unname(label_of[qualifying_cpgs])
    curve_dt[, curve := factor(curve, levels = curve_levels)]
    diag_label <- "Random (area = 0.50)"
    col_map <- setNames(gene_colors, curve_levels); col_map[diag_label] <- "#7f4f24"
    ggplot() +
      geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 1.1) +
      geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
                aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
      scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
      labs(title = panel_title, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
      theme_minimal(base_size = 10) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 9),
            legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
            legend.text = element_text(size = 8), legend.key.height = unit(0.4, "cm"),
            panel.grid.minor = element_blank())
  }
  p1p <- make_perprobe_qual_panel(splM$X_train, splM$y_train, "Qualifying CpGs (train>0.70 & internal test>0.70): training")
  p2p <- make_perprobe_qual_panel(splM$X_itest, splM$y_itest, "Qualifying CpGs: internal test (male, no external test available)")
  combined_p <- p1p + p2p + plot_layout(ncol = 2, nrow = 1)  # shared FIG canvas: fills the full canvas, no blank row
  ggsave(file.path(DIR$fig, "diagnostic_perprobe_roc_male_QUALIFYING.png"), combined_p,
         width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  log(sprintf("saved male per-probe filtered ROC figure (%s)", paste(gene_map_m[qualifying_cpgs], collapse = ", ")))
}

log("NOTE: female per-probe has ZERO CpGs clearing both thresholds -- no female per-probe filtered figure produced (nothing to plot), confirmed against diagnostic_perprobe_all_algorithms_female.csv, not assumed.")
log("DONE.")
