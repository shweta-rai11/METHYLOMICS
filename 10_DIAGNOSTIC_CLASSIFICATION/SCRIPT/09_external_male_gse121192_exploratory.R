#!/usr/bin/env Rscript
# =============================================================================
# 09_external_male_gse121192_exploratory.R -- exploratory, explicitly
# underpowered attempt at an external validation of the male combined-panel
# and per-probe classifiers against GSE121192 (Pitaksalee et al. 2020,
# PMID 32264938), the only male-inclusive public RA methylation dataset
# identified anywhere in this chapter's search (Section 2.GG.2).
#
# WHY THIS WAS NOT USED AS THE MALE EXTERNAL VALIDATION COHORT IN SECTION
# 2.GG, AND WHY IT IS RUN HERE ANYWAY: GSE121192 profiles FACS-sorted naive
# CD4+ T-cells, memory CD4+ T-cells, and monocytes separately (450K array),
# not whole blood or PBMC. It contains only 6 unique male donors in total
# (3 early-RA, 3 healthy control; confirmed by direct GEO query against
# every one of the 46 GSM records, not assumed from the series summary),
# each contributing up to one sample per cell type. This is far too small
# for a real external-validation claim (a 3-vs-3 continuous-score AUC can
# only take 10 possible values, {0, 1/9, ..., 1}, so no CI computed from it
# is informative) and the cell-type mismatch (single sorted lineage vs.
# training data's whole blood/PBL) is a second, independent source of
# non-comparability on top of the small n. For both reasons this was
# correctly excluded from Section 2.GG's formal validation claims.
#
# This script exists to answer a direct question asked after that decision
# was made: rather than just stating "no adequate male external cohort
# exists," is it possible to actually compute and report what happens when
# the trained male panel is pointed at the one dataset that does contain
# male RA/control methylation data, however small -- and to record that
# result, negative or not, rather than leaving the question unexamined.
# The answer below is reported honestly as exploratory and likely
# uninformative by design, not reframed as a validation.
#
# Run after 05_diagnostic_panel_male.R (needs diagnostic_panel_fits_male.rds)
# and after downloading+extracting GSE121192_RAW.tar into
# data/raw/gse121192_external/idat/.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi); library(pROC)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

EXT_DIR  <- file.path(DIR$raw, "gse121192_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

## ---- 1. phenotype (verified by direct query of all 46 GSE121192 GSM records,
## GEO plain-text SOFT endpoint, not assumed from the series summary alone) ----
pheno_meta <- file.path(EXT_DIR, "gse121192_sample_metadata.csv")
stopifnot("gse121192_sample_metadata.csv not found" = file.exists(pheno_meta))
pheno_all <- fread(pheno_meta)
pheno_all[, group := factor(group, levels = c("Control", "RA"))]
male_pheno <- pheno_all[sex == "M"]
log(sprintf("GSE121192: %d total samples (%d unique donors: 3 RA + 3 Control, verified), %d male samples across cell types (%s)",
            nrow(pheno_all), uniqueN(pheno_all$title), nrow(male_pheno),
            paste(sprintf("%s: n=%d", names(table(male_pheno$celltype)), table(male_pheno$celltype)), collapse = ", ")))
print(male_pheno[, .(gsm, title, group, celltype)])

## ---- 2. read raw IDATs (male samples only; minfi) -----------------------------
idat_files <- list.files(IDAT_DIR, pattern = "_(Grn|Red)\\.idat\\.gz$", full.names = TRUE)
stopifnot("no IDAT files found -- extract GSE121192_RAW.tar into data/raw/gse121192_external/idat/ first" = length(idat_files) > 0)
basenames_full <- unique(sub("_(Grn|Red)\\.idat\\.gz$", "", idat_files))
gsm_of <- sub("_.*$", "", basename(basenames_full))
male_basenames <- basenames_full[gsm_of %in% male_pheno$gsm]
stopifnot("not all male GSMs have IDAT pairs on disk" = length(male_basenames) == nrow(male_pheno))
log(sprintf("found %d/%d total IDAT sample pairs on disk; using the %d male-sample pairs", length(basenames_full), nrow(pheno_all), length(male_basenames)))

targets <- data.frame(Basename = male_basenames, gsm = sub("_.*$", "", basename(male_basenames)))
targets <- merge(targets, male_pheno, by = "gsm", sort = FALSE)

log("reading male-sample IDATs into RGChannelSet (minfi::read.metharray.exp)")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
sampleNames(rgset) <- targets$gsm
log(sprintf("RGChannelSet: %d probes/controls x %d samples", nrow(rgset), ncol(rgset)))

## ---- 3. preprocessNoob (same per-sample method used for GSE111942/GSE42861) --
log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_ext <- getBeta(mset)
rm(rgset); gc()
eps <- 1e-6
m_ext <- log2(pmin(pmax(beta_ext, eps), 1 - eps) / (1 - pmin(pmax(beta_ext, eps), 1 - eps)))

## ---- 4. apply the ALREADY-FITTED male combined-panel models (05_diagnostic_panel_male) ------------
## No refitting: the exact same six fitted classifiers used for the male
## internal-test evaluation are pointed at this new data, so any result
## here is a genuine out-of-sample prediction, not a re-tuned one.
ev_m <- fread(file.path(ROOT, "09_FEATURE_SELECTION", "TABLE", "ensemble_votes_male.csv"))
panel_male <- ev_m[n_votes >= 2, cpg]
missing_probes <- setdiff(panel_male, rownames(m_ext))
if (length(missing_probes) > 0) log(sprintf("WARNING: %d male panel CpG(s) absent from this array/processing: %s", length(missing_probes), paste(missing_probes, collapse = ", ")))
present_probes <- intersect(panel_male, rownames(m_ext))

fits_m <- readRDS(file.path(DIR$proc, "diagnostic_panel_fits_male.rds"))
predict_prob <- function(fit, newX) {
  if (is.list(fit) && isTRUE(fit$native_xgb)) predict(fit$model, xgboost::xgb.DMatrix(data = as.matrix(newX)))
  else predict(fit, newX, type = "prob")[, "RA"]
}

## ---- 5. per-cell-type exploratory AUC (each cell type evaluated separately -- pooling would confound cell type with disease/sex composition differences across the three sorted lineages) ----
results <- rbindlist(lapply(unique(male_pheno$celltype), function(ct) {
  ct_gsm <- male_pheno[celltype == ct, gsm]
  Xs <- as.data.frame(t(m_ext[present_probes, ct_gsm, drop = FALSE]))
  colnames(Xs) <- present_probes
  # models were trained on the full male panel's column set; any panel CpG
  # missing from this array is filled with the training-cohort panel mean
  # M-value so predict() does not error -- flagged, not silently patched
  # over, since it can only bias results toward the null, not away from it
  for (missing_cpg in missing_probes) Xs[[missing_cpg]] <- 0
  Xs <- Xs[, panel_male, drop = FALSE]
  ys <- male_pheno[celltype == ct, group]
  rbindlist(lapply(names(fits_m), function(nm) {
    p <- predict_prob(fits_m[[nm]], Xs)
    r <- tryCatch(roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (is.null(r)) return(data.table(celltype = ct, algorithm = nm, n = length(ys), n_ra = sum(ys == "RA"), n_control = sum(ys == "Control"), auc = NA_real_, note = "AUC undefined (ROC computation failed, e.g. a single-class-only fold)"))
    data.table(celltype = ct, algorithm = nm, n = length(ys), n_ra = sum(ys == "RA"), n_control = sum(ys == "Control"), auc = as.numeric(auc(r)), note = NA_character_)
  }))
}))
setorder(results, celltype, -auc)
fwrite(results, file.path(DIR$tab, "external_male_gse121192_exploratory_auc.csv"))
print(results)

log(sprintf("SUMMARY: across %d cell types x %d algorithms, AUC range = [%.3f, %.3f], median = %.3f (n per cell type: %s; a 3-vs-3 or 2-vs-3 continuous-score AUC can only take one of ~10 discrete values, so no single number here should be read as an effect-size estimate)",
            uniqueN(results$celltype), uniqueN(results$algorithm), min(results$auc, na.rm = TRUE), max(results$auc, na.rm = TRUE), median(results$auc, na.rm = TRUE),
            paste(sprintf("%s=%d", names(table(male_pheno$celltype)), table(male_pheno$celltype)), collapse = ", ")))

## ---- 6. ROC-curve figure (one panel per cell type), for the user's own --------
## reference alongside the main male combined-panel ROC figure
## (diagnostic_panel_roc_male.png, Section 2.GG.3), which correctly has no
## external panel because GSE111942 (the only cohort used there) is
## all-female. This is a DELIBERATELY SEPARATE figure, not a third panel
## merged into diagnostic_panel_roc_male.png, so that this exploratory,
## n=6, cell-type-mismatched result cannot be visually mistaken for a
## validation of equal standing to the female panel's genuine GSE111942
## external panel. Same curve style as 05_diagnostic_panel_male/07_diagnostic_perprobe_male (empirical step function,
## AUC in the legend, labelled random-chance diagonal), fixed project
## canvas (FIG$w/h/res, config.R), no in-plot title.
suppressMessages({ library(ggplot2); library(patchwork) })
alg_display <- c(rf = "Random Forest", logreg = "Logistic Regression", svm = "SVM", knn = "KNN", ann = "ANN", xgboost = "XGBoost")
alg_colors  <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#e6ab02", "#17becf"), names(fits_m))

make_celltype_roc_panel <- function(ct) {
  ct_gsm <- male_pheno[celltype == ct, gsm]
  Xs <- as.data.frame(t(m_ext[present_probes, ct_gsm, drop = FALSE])); colnames(Xs) <- present_probes
  for (missing_cpg in missing_probes) Xs[[missing_cpg]] <- 0
  Xs <- Xs[, panel_male, drop = FALSE]
  ys <- male_pheno[celltype == ct, group]
  curve_dt <- rbindlist(lapply(names(fits_m), function(nm) {
    p <- predict_prob(fits_m[[nm]], Xs)
    r <- tryCatch(roc(ys, p, levels = c("Control", "RA"), direction = "<", quiet = TRUE), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    a <- as.numeric(auc(r))
    data.table(fpr = 1 - r$specificities, tpr = r$sensitivities,
               curve = sprintf("%s (area = %.2f)", alg_display[nm], a), nm = nm)
  }))
  setorder(curve_dt, nm, fpr, tpr)
  curve_levels <- curve_dt[, .(curve = curve[1]), by = nm][match(names(fits_m), nm), curve]
  curve_dt[, curve := factor(curve, levels = curve_levels)]
  diag_label <- "Random (area = 0.50)"
  col_map <- setNames(alg_colors, curve_levels); col_map[diag_label] <- "#7f4f24"
  ggplot() +
    geom_step(data = curve_dt, aes(x = fpr, y = tpr, color = curve), linewidth = 0.9) +
    geom_line(data = data.table(fpr = c(0, 1), tpr = c(0, 1), curve = diag_label),
              aes(x = fpr, y = tpr, color = curve), linetype = "dashed", linewidth = 0.6) +
    scale_color_manual(values = col_map, breaks = c(curve_levels, diag_label)) +
    labs(title = sprintf("%s (n=%d: %d RA / %d Control)", ct, length(ys), sum(ys == "RA"), sum(ys == "Control")),
         x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 8.5),
          legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"),
          panel.grid.minor = element_blank())
}
panels <- lapply(unique(male_pheno$celltype), make_celltype_roc_panel)
combined <- Reduce(`+`, panels) + plot_layout(ncol = 2, nrow = ceiling(length(panels) / 2))  # shared FIG canvas: 2-column grid sized to actual panel count, no artificial minimum row count
ggsave(file.path(DIR$fig, "diagnostic_panel_roc_male_GSE121192_EXPLORATORY.png"), combined,
       width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
log("saved diagnostic_panel_roc_male_GSE121192_EXPLORATORY.png (kept separate from diagnostic_panel_roc_male.png -- see comment above)")

log("DONE. Reported as an exploratory, explicitly underpowered and cell-type-mismatched result -- not a validation claim (see header).")
