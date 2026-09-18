#!/usr/bin/env Rscript
# =============================================================================
# 13_diagnostic_panel_roc_facet_by_algorithm.R -- one ROC figure PER SEX,
# faceted by algorithm (Logistic Regression / SVM (RBF) / k-NN / Random
# Forest / ANN (nnet) / XGBoost), each facet overlaying that algorithm's
# train / internal-test / external-test curves with AUC values printed
# in-panel and a single shared legend -- the same visual format as the
# reference figure this was modelled on (Logistic regression / SVM (RBF) /
# k-NN / Random forest / ANN grid, colour-coded Train / Internal test
# (blood) / External test (blood) / Synovium curves, AUC list bottom-right,
# one legend at the bottom).
#
# WHAT DIFFERS FROM THE REFERENCE, AND WHY: this pipeline's data has no
# fourth tissue curve analogous to the reference's "Synovium" -- there is no
# synovial-tissue methylation cohort anywhere in this chapter (GSE42861 and
# GSE111942/GSE121192 are all whole blood/PBMC or sorted blood-cell
# subsets). Rather than inventing a fourth curve, each facet here shows the
# three evaluation sets that actually exist: Train (in-sample; see
# 04_diagnostic_panel_female.R header -- NOT cross-validated, unlike a
# "nested CV" label would imply), Internal test (GSE42861 held-out split),
# External test. XGBoost is fitted by 04/05_diagnostic_panel_{female,male}.R
# (and appears in diagnostic_panel_auc_{female,male}.csv) but is deliberately
# excluded from this figure to match the reference's 5-algorithm layout
# (Logistic Regression, SVM (RBF), k-NN, Random Forest, ANN); the resulting
# facet_wrap(ncol=3) grid leaves one empty cell, same as the reference.
#
# MALE EXTERNAL CURVE: pooled across the 3 GSE121192 cell types (naive CD4T,
# memory CD4T, monocyte) purely so a third curve can be drawn in the same
# format as the female panel. This pools up to 3 samples per donor as if
# independent (pseudo-replication) and mixes cell types -- both confounds
# 09_external_male_gse121192_exploratory.R deliberately avoided by
# evaluating cell types separately. It is labelled "exploratory" throughout
# for this reason and is not a validation claim (see 05/09 headers, and
# 12_diagnostic_panel_roc_best_algorithm.R's header for the same caveat).
#
# No model is refit here: loads the exact fitted objects saved by
# 04/05_diagnostic_panel_{female,male}.R and the male external cache written
# by 12_diagnostic_panel_roc_best_algorithm.R, so every AUC here matches
# diagnostic_panel_auc_{female,male}.csv and the corresponding curve in
# 12's output exactly -- only the layout (per-algorithm facets instead of a
# single best-algorithm overlay) is new.
#
# Run after 04_diagnostic_panel_female.R, 05_diagnostic_panel_male.R, and
# 12_diagnostic_panel_roc_best_algorithm.R (needs the male external cache,
# data/processed/gse121192_external_male_pooled.rds, the latter creates).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2)
  library(randomForest); library(glmnet); library(kernlab); library(nnet); library(xgboost)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
set.seed(PARAM$seed)

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
eps <- 1e-6
m_val <- function(beta) log2(pmin(pmax(beta, eps), 1 - eps) / (1 - pmin(pmax(beta, eps), 1 - eps)))

predict_prob <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) {
    predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  } else {
    predict(fit, newX, type = "prob")[, "RA"]
  }
}

alg_display <- c(logreg = "Logistic Regression", svm = "SVM (RBF)", knn = "k-NN",
                  rf = "Random Forest", ann = "ANN (nnet)")
alg_order <- c("logreg", "svm", "knn", "rf", "ann")  # 5-panel layout (XGBoost excluded), matches reference exactly

## ---- 1. rebuild female train / internal-test / external-test sets (== 04) -----
ev_f <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_female.csv"))
panel_f <- ev_f[n_votes >= 2, cpg]

frozen_f <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))
pheno_f <- as.data.table(frozen_f$pheno)
keep_smoke_f <- !is.na(pheno_f$smoking) & !(pheno_f$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno_f <- pheno_f[keep_smoke_f]
pheno_f[, group := factor(group, levels = c("Control", "RA"))]
ph_f <- droplevels(pheno_f[sex == "F"])
beta_panel_f <- frozen_f$beta[panel_f, ph_f$gsm]
X_f <- as.data.frame(t(m_val(beta_panel_f))); colnames(X_f) <- panel_f
y_f <- ph_f$group

split_f <- readRDS(F$split_female_rds)
fold_f <- split_f$fold[match(ph_f$gsm, split_f$gsm)]
train_idx_f <- which(fold_f == "train")
X_train_f <- X_f[train_idx_f, ]; y_train_f <- y_f[train_idx_f]
X_itest_f <- X_f[-train_idx_f, ]; y_itest_f <- y_f[-train_idx_f]

ext <- readRDS(file.path(DIR$proc, "gse111942_external_panel.rds"))
ext_beta_f <- ext$beta[panel_f, ]
X_ext_f <- as.data.frame(t(m_val(ext_beta_f))); colnames(X_ext_f) <- panel_f
y_ext_f <- factor(ext$pheno$group, levels = c("Control", "RA"))

fits_f <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_female.rds"))

## ---- 2. rebuild male train / internal-test sets (== 05) -----------------------
ev_m <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel_m <- ev_m[n_votes >= 2, cpg]

pheno_m <- as.data.table(frozen_f$pheno)
pheno_m <- pheno_m[keep_smoke_f]
pheno_m[, group := factor(group, levels = c("Control", "RA"))]
ph_m <- droplevels(pheno_m[sex == "M"])
beta_panel_m <- frozen_f$beta[panel_m, ph_m$gsm]
X_m <- as.data.frame(t(m_val(beta_panel_m))); colnames(X_m) <- panel_m
y_m <- ph_m$group

split_m <- readRDS(F$split_male_rds)
fold_m <- split_m$fold[match(ph_m$gsm, split_m$gsm)]
train_idx_m <- which(fold_m == "train")
X_train_m <- X_m[train_idx_m, ]; y_train_m <- y_m[train_idx_m]
X_itest_m <- X_m[-train_idx_m, ]; y_itest_m <- y_m[-train_idx_m]

fits_m <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male.rds"))

## ---- 2b. male external set: GSE121192 pooled across cell types (cached by -----
## 12_diagnostic_panel_roc_best_algorithm.R; see that script's header for the
## full reprocessing code if the cache does not exist yet) -----------------------
male_ext_cache <- file.path(DIR$proc, "gse121192_external_male_pooled.rds")
stopifnot("male external cache missing -- run 12_diagnostic_panel_roc_best_algorithm.R first (it creates this cache)" =
            file.exists(male_ext_cache))
ext_m_obj <- readRDS(male_ext_cache)
missing_probes_m <- setdiff(panel_m, rownames(ext_m_obj$beta))
present_probes_m <- intersect(panel_m, rownames(ext_m_obj$beta))
X_ext_m <- as.data.frame(t(m_val(ext_m_obj$beta[present_probes_m, ext_m_obj$pheno$gsm, drop = FALSE])))
colnames(X_ext_m) <- present_probes_m
for (cpg in missing_probes_m) X_ext_m[[cpg]] <- 0
X_ext_m <- X_ext_m[, panel_m, drop = FALSE]
y_ext_m <- ext_m_obj$pheno$group
n_donors_m <- uniqueN(sub("(N|M|B)$", "", ext_m_obj$pheno$title))

## ---- 3. facet-figure builder ----------------------------------------------------
# `sets` is a named list of list(X=, y=, color=), legend order == draw order.
# Each facet = one algorithm; AUC values are printed inside the panel
# (bottom-right, stacked, colour-matched to their curve), not in the
# legend -- legend only carries the set-name -> colour mapping, shared once
# at the bottom for the whole figure (matches the reference layout).
make_facet_fig <- function(fits, sets, caption_txt, short_labels = names(sets)) {
  set_names <- names(sets)
  curve_dt <- rbindlist(lapply(alg_order, function(alg) {
    rbindlist(lapply(set_names, function(nm) {
      s <- sets[[nm]]
      p <- predict_prob(fits[[alg]], s$X)
      r <- roc(s$y, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
      data.table(algorithm = alg_display[alg], set = nm, fpr = 1 - r$specificities, tpr = r$sensitivities)
    }))
  }))
  curve_dt[, algorithm := factor(algorithm, levels = alg_display[alg_order])]
  curve_dt[, set := factor(set, levels = set_names)]

  auc_dt <- rbindlist(lapply(alg_order, function(alg) {
    rbindlist(lapply(seq_along(set_names), function(i) {
      nm <- set_names[i]; s <- sets[[nm]]
      p <- predict_prob(fits[[alg]], s$X)
      a <- as.numeric(auc(roc(s$y, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE)))
      data.table(algorithm = alg_display[alg], set = nm, auc = a,
                 label = sprintf("%s: %.3f", short_labels[i], a), y = 0.27 - (i - 1) * 0.10)
    }))
  }))
  auc_dt[, algorithm := factor(algorithm, levels = alg_display[alg_order])]
  auc_dt[, set := factor(set, levels = set_names)]

  col_map <- setNames(vapply(sets, `[[`, "", "color"), set_names)

  ggplot(curve_dt, aes(x = fpr, y = tpr, color = set)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey70") +
    geom_step(linewidth = 0.8) +
    geom_text(data = auc_dt, aes(x = 0.55, y = y, label = label, color = set),
              hjust = 0, size = 3.3, show.legend = FALSE) +
    facet_wrap(~algorithm, ncol = 3) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    scale_color_manual(values = col_map, breaks = set_names) +
    coord_equal() +
    labs(x = "1 - Specificity", y = "Sensitivity", color = NULL, caption = caption_txt) +
    theme_bw(base_size = 11) +
    theme(strip.background = element_rect(fill = "grey90", colour = NA),
          strip.text = element_text(face = "bold", size = 10),
          legend.position = "bottom",
          panel.grid.minor = element_blank(),
          plot.caption = element_text(hjust = 0, size = 8, colour = "grey30"))
}

## ---- 4. female figure ------------------------------------------------------------
fig_f <- make_facet_fig(
  fits_f,
  list(
    "Train"        = list(X = X_train_f, y = y_train_f, color = "#1f77b4"),
    "Internal test" = list(X = X_itest_f, y = y_itest_f, color = "#ff7f0e"),
    "External test (GSE111942)" = list(X = X_ext_f, y = y_ext_f, color = "#2ca02c")
  ),
  sprintf("Female, %d-CpG panel. n: train=%d, internal test=%d, external test=%d.",
          length(panel_f), nrow(X_train_f), nrow(X_itest_f), nrow(X_ext_f)),
  short_labels = c("Train", "Internal test", "External")
)
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_facet_by_algorithm_female.png"), fig_f,
       width = FIG$w / FIG$res * 1.3, height = FIG$h / FIG$res * 0.95, dpi = FIG$res, bg = "white")
log("saved diagnostic_panel_roc_facet_by_algorithm_female.png")

## ---- 5. male figure (external curve = pooled GSE121192, exploratory) ------------
fig_m <- make_facet_fig(
  fits_m,
  list(
    "Train"        = list(X = X_train_m, y = y_train_m, color = "#1f77b4"),
    "Internal test" = list(X = X_itest_m, y = y_itest_m, color = "#ff7f0e"),
    "External test (GSE121192, exploratory)" = list(X = X_ext_m, y = y_ext_m, color = "#2ca02c")
  ),
  sprintf("Male, %d-CpG panel. n: train=%d, internal test=%d, external test=%d (%d donors, cell-sorted, pooled across cell types -- exploratory, not a validation claim; see script header).",
          length(panel_m), nrow(X_train_m), nrow(X_itest_m), nrow(X_ext_m), n_donors_m),
  short_labels = c("Train", "Internal test", "External")
)
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_facet_by_algorithm_male.png"), fig_m,
       width = FIG$w / FIG$res * 1.3, height = FIG$h / FIG$res * 0.95, dpi = FIG$res, bg = "white")
log("saved diagnostic_panel_roc_facet_by_algorithm_male.png")
log("DONE.")
