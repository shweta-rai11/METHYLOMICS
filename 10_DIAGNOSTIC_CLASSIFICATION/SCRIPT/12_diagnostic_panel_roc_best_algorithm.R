#!/usr/bin/env Rscript
# =============================================================================
# 12_diagnostic_panel_roc_best_algorithm.R -- single best-algorithm ROC
# summary figure (one curve per evaluation set, overlaid, per sex), companion
# to the multi-algorithm comparison figures already produced by
# 04_diagnostic_panel_female.R / 05_diagnostic_panel_male.R.
#
# WHY THIS EXISTS: 04/05 plot all six algorithms per evaluation set (train /
# internal test / external test) so every algorithm's generalisation can be
# compared. This script instead fixes ONE algorithm per sex -- the one
# already selected as "best" by internal-test AUC in 04/05 Section 8 (same
# ranking `results$algorithm[1]` used there for variable importance) -- and
# overlays its train / internal-test / external-test ROC curves on a single
# panel per sex, for a compact two-panel (A) Female / B) Male) summary.
#
# No model is refit here: this loads the exact fitted objects saved by 04/05
# (diagnostic_panel_fits_{female,male}.rds) and re-derives the identical
# train/internal-test/external-test feature matrices those scripts built, so
# results here are guaranteed identical to the corresponding rows already in
# diagnostic_panel_auc_{female,male}.csv -- this script only changes how they
# are displayed, not how they were computed.
#
# Legend labelling is deliberately NOT copied from the external reference
# figure this was modelled on: that figure labels its training-set curve
# "Train (nested CV)", i.e. cross-validated out-of-fold training predictions.
# This project's training-set AUC (04/05 Section 6) is genuinely in-sample
# (the fitted model evaluated on the same rows it was fit on, per 04's
# header, "reported for reference, not as a generalisation estimate") -- so
# it is labelled "Train (in-sample)" here instead, to avoid misrepresenting
# an in-sample fit as a cross-validated one.
#
# MALE EXTERNAL CURVE (GSE121192, POOLED ACROSS CELL TYPES) IS SHOWN, BUT
# LABELLED EXPLORATORY, NOT "External" ON EQUAL FOOTING WITH THE FEMALE
# PANEL: 05_diagnostic_panel_male.R's header documents that no adequate
# whole-blood/PBMC male external RA-methylation cohort exists.
# 09_external_male_gse121192_exploratory.R identifies GSE121192 (Pitaksalee
# et al. 2020) as the only male-inclusive public RA-methylation dataset, but
# it profiles only 6 unique donors (3 RA + 3 Control) of FACS-sorted naive
# CD4+ T-cells / memory CD4+ T-cells / monocytes -- NOT whole blood/PBMC --
# and evaluates each cell type separately there specifically because pooling
# would confound cell type with disease/sex composition.
#
# This script pools all 17 male GSE121192 samples (5 naive CD4T + 6 memory
# CD4T + 6 monocyte) across cell types into ONE ROC curve, purely so a third
# curve can be shown on this panel in the same visual format as the female
# panel. That pooling reintroduces the exact confound
# 09_external_male_gse121192_exploratory.R deliberately avoided, AND treats
# up to 3 samples per donor as independent observations (pseudo-replication)
# -- so this pooled AUC is explicitly weaker evidence than both the female
# external AUC (a real, independent, whole-blood cohort) and even the
# per-cell-type numbers already reported in
# external_male_gse121192_exploratory_auc.csv. It is labelled "(exploratory,
# cell-sorted, pooled)" in the legend for this reason, and should not be
# read as a validation of equivalent standing to the female external curve.
#
# Run after 04_diagnostic_panel_female.R and 05_diagnostic_panel_male.R
# (needs diagnostic_panel_fits_{female,male}.rds and
# diagnostic_panel_auc_{female,male}.csv). The male external panel needs
# GSE121192_RAW.tar extracted into data/raw/gse121192_external/idat/ (same
# prerequisite as 09_external_male_gse121192_exploratory.R); the
# preprocessNoob reprocessing this requires is cached to
# data/processed/gse121192_external_male_pooled.rds after the first run.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(caret); library(pROC); library(ggplot2); library(patchwork)
  library(randomForest); library(glmnet); library(kernlab); library(nnet); library(xgboost)
  library(minfi); library(IlluminaHumanMethylation450kmanifest); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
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
res_f <- fread(file.path(DIR$tab, "diagnostic_panel_auc_female.csv"))
best_f <- res_f$algorithm[1]
log(sprintf("female: best algorithm by internal-test AUC = %s (%.3f)", best_f, res_f$internal_test_auc[1]))

## ---- 2. rebuild male train / internal-test sets (== 05; no external) ----------
ev_m <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel_m <- ev_m[n_votes >= 2, cpg]

pheno_m <- as.data.table(frozen_f$pheno)  # same frozen object holds both sexes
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
res_m <- fread(file.path(DIR$tab, "diagnostic_panel_auc_male.csv"))
best_m <- res_m$algorithm[1]
log(sprintf("male: best algorithm by internal-test AUC = %s (%.3f)", best_m, res_m$internal_test_auc[1]))

## ---- 2b. male external set: GSE121192, pooled across cell types (== 09, ------
## but pooled instead of per-cell-type -- see header for why this is a
## deliberately weaker, exploratory addition, not a validation claim) --------
male_ext_cache <- file.path(DIR$proc, "gse121192_external_male_pooled.rds")
if (file.exists(male_ext_cache)) {
  log("male external (GSE121192): loading cached preprocessNoob reprocessing")
  ext_m_obj <- readRDS(male_ext_cache)
} else {
  log("male external (GSE121192): no cache found, reprocessing IDATs (preprocessNoob) -- this is slow, first run only")
  EXT_DIR_M  <- file.path(DIR$raw, "gse121192_external")
  IDAT_DIR_M <- file.path(EXT_DIR_M, "idat")
  pheno_meta_m <- file.path(EXT_DIR_M, "gse121192_sample_metadata.csv")
  stopifnot("gse121192_sample_metadata.csv not found -- see 09_external_male_gse121192_exploratory.R header" = file.exists(pheno_meta_m))
  pheno_all_m <- fread(pheno_meta_m)
  pheno_all_m[, group := factor(group, levels = c("Control", "RA"))]
  male_pheno_ext <- pheno_all_m[sex == "M"]

  idat_files_m <- list.files(IDAT_DIR_M, pattern = "_(Grn|Red)\\.idat\\.gz$", full.names = TRUE)
  stopifnot("no IDAT files found -- extract GSE121192_RAW.tar into data/raw/gse121192_external/idat/ first" = length(idat_files_m) > 0)
  basenames_full_m <- unique(sub("_(Grn|Red)\\.idat\\.gz$", "", idat_files_m))
  gsm_of_m <- sub("_.*$", "", basename(basenames_full_m))
  male_basenames <- basenames_full_m[gsm_of_m %in% male_pheno_ext$gsm]
  stopifnot("not all male GSMs have IDAT pairs on disk" = length(male_basenames) == nrow(male_pheno_ext))

  targets_m <- data.frame(Basename = male_basenames, gsm = sub("_.*$", "", basename(male_basenames)))
  targets_m <- merge(targets_m, male_pheno_ext, by = "gsm", sort = FALSE)
  rgset_m <- read.metharray.exp(targets = targets_m, force = TRUE)
  sampleNames(rgset_m) <- targets_m$gsm
  mset_m <- preprocessNoob(rgset_m)
  beta_ext_m <- getBeta(mset_m)
  rm(rgset_m); gc()

  ext_m_obj <- list(beta = beta_ext_m, pheno = male_pheno_ext)
  saveRDS(ext_m_obj, male_ext_cache)
  log(sprintf("male external (GSE121192): cached reprocessed beta matrix to %s", male_ext_cache))
}

missing_probes_m <- setdiff(panel_m, rownames(ext_m_obj$beta))
if (length(missing_probes_m) > 0) log(sprintf("WARNING: %d male panel CpG(s) absent from GSE121192 array/processing, filled with 0 (M-value): %s", length(missing_probes_m), paste(missing_probes_m, collapse = ", ")))
present_probes_m <- intersect(panel_m, rownames(ext_m_obj$beta))
X_ext_m <- as.data.frame(t(m_val(ext_m_obj$beta[present_probes_m, ext_m_obj$pheno$gsm, drop = FALSE])))
colnames(X_ext_m) <- present_probes_m
for (cpg in missing_probes_m) X_ext_m[[cpg]] <- 0
X_ext_m <- X_ext_m[, panel_m, drop = FALSE]
y_ext_m <- ext_m_obj$pheno$group
# `title` (e.g. "C06N"/"C06M"/"C06B") is per SAMPLE, not per donor -- the
# trailing letter encodes cell type (N=naive CD4T, M=memory CD4T,
# B=monocyte); stripping it recovers the true donor code so the pooled n is
# not misreported as 17 independent donors when it is 6 donors x up to 3
# cell-type samples each (the pseudo-replication flagged in the header).
donor_id_m <- sub("(N|M|B)$", "", ext_m_obj$pheno$title)
n_donors_m <- uniqueN(donor_id_m)
log(sprintf("male external (GSE121192, pooled): n=%d samples from %d unique donors, %d cell types (%s) -- pseudo-replicated across cell types, see header",
            nrow(X_ext_m), n_donors_m, uniqueN(ext_m_obj$pheno$celltype),
            paste(sprintf("%s=%d", names(table(y_ext_m)), table(y_ext_m)), collapse = ", ")))

## ---- 3. ROC + DeLong CI helper (== 04/05 Section 6) ---------------------------
auc_ci <- function(probs, truth) {
  r <- roc(truth, probs, levels = c("Control", "RA"), direction = "<", quiet = TRUE)
  ci_ <- ci.auc(r, method = "delong")
  list(roc = r, auc = as.numeric(auc(r)), lo = ci_[1], hi = ci_[3])
}

## ---- 4. overlay panel builder --------------------------------------------------
# `sets` is a named list of list(X=, y=, color=, n_note=), in draw order.
# Legend label: "<set name>: AUC 0.xxx (lo-hi) [n=N<n_note>]", two lines,
# matching the reference figure's legend layout but with methodologically
# accurate set names (header above) rather than copying its "nested CV"
# wording. `n_note` is optional extra text after n= (e.g. donor count for a
# pseudo-replicated set); sets without it get plain "[n=N]".
make_overlay_panel <- function(fit, sets, panel_label) {
  curve_dt <- rbindlist(lapply(names(sets), function(nm) {
    s <- sets[[nm]]
    p <- predict_prob(fit, s$X)
    a <- auc_ci(p, s$y)
    n_note <- if (!is.null(s$n_note)) s$n_note else ""
    lbl <- sprintf("%s: AUC %.3f\n(%.3f-%.3f) [n=%d%s]", nm, a$auc, a$lo, a$hi, nrow(s$X), n_note)
    data.table(fpr = 1 - a$roc$specificities, tpr = a$roc$sensitivities, curve = lbl, ord = match(nm, names(sets)))
  }))
  setorder(curve_dt, ord, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = ord][order(ord), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  col_map <- setNames(vapply(sets, `[[`, "", "color"), curve_levels)

  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.5, colour = "grey60") +
    scale_color_manual(values = col_map) +
    coord_equal() +
    labs(title = panel_label, x = "1 - Specificity", y = "Sensitivity", color = NULL) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7.5), legend.key.height = unit(0.5, "cm"),
          panel.grid.minor = element_blank())
}

alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")

p_female <- make_overlay_panel(
  fits_f[[best_f]],
  list(
    "Train (in-sample)" = list(X = X_train_f, y = y_train_f, color = "#1f77b4"),
    "Internal test"     = list(X = X_itest_f, y = y_itest_f, color = "#ff7f0e"),
    "External (GSE111942)" = list(X = X_ext_f, y = y_ext_f, color = "#2ca02c")
  ),
  sprintf("Female (%s panel, %d CpGs)", alg_display[best_f], length(panel_f))
)

p_male <- make_overlay_panel(
  fits_m[[best_m]],
  list(
    "Train (in-sample)" = list(X = X_train_m, y = y_train_m, color = "#1f77b4"),
    "Internal test"     = list(X = X_itest_m, y = y_itest_m, color = "#ff7f0e"),
    "External (GSE121192, exploratory, cell-sorted, pooled)" = list(X = X_ext_m, y = y_ext_m, color = "#2ca02c",
                                                                     n_note = sprintf(", %d donors", n_donors_m))
  ),
  sprintf("Male (%s panel, %d CpGs)", alg_display[best_m], length(panel_m))
)

combined <- (p_female | p_male) +
  plot_annotation(tag_levels = "A", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(DIR$fig, "diagnostic_panel_roc_best_algorithm_by_sex.png"), combined,
       width = FIG$w / FIG$res * 1.6, height = FIG$h / FIG$res * 0.75, dpi = FIG$res, bg = "white")
log("saved diagnostic_panel_roc_best_algorithm_by_sex.png (A = Female, B = Male incl. pooled GSE121192 exploratory external curve -- see header)")
log("DONE.")
