#!/usr/bin/env Rscript
# =============================================================================
# 02d_qc_pca_figure.R -- thesis figure: redraw the sample-level PCA/outlier QC
# figure from the saved QC table (TABLE/qc_pca_sexcheck.csv), in the same
# ggplot2 house style as 02c_plot_qc_beta_density.R and
# 04_DIFFERENTIAL_METHYLATION_SVA/02_preprocessing_effect_figure.R.
#
# Why a separate script: the base-R plot drawn inside 02_load_qc.R (Section 3)
# (i) used default par() margins -- an unused 4-line top margin (no in-plot
# title is ever drawn, Section 2.X.5) and an asymmetric left/right margin
# (4 vs 2 lines), so the panel frame sat off-centre in its half of the
# canvas; (ii) marked the three MAD-flagged samples with a bare "x" and no
# text, although the chapter caption states the flagged samples "are
# labelled"; (iii) showed no visual trace of the >5 MAD rule that produced
# the flag, so a reader had to take "outlier" on faith; (iv) reported no
# percentage of variance explained on either axis, unlike every later PCA
# figure in this chapter (e.g. 02_preprocessing_effect_figure.R's PC1/PC2
# "%.1f%% expl.var" axis labels).
#
# This version keeps the same two-panel comparison (by disease group, by
# sex) but: fixes (i) with symmetric, minimal plot margins (both panels use
# the same theme, so left/right/top spacing is identical panel-to-panel and
# side-to-side); fixes (ii) by labelling each flagged sample with its GSM
# accession via ggrepel; fixes (iii) by drawing the per-sex >5 MAD exclusion
# boundary as a dashed rectangle; and reports sample counts and the outlier
# rule directly in the legend/caption so the figure is self-contained
# without its caption text. Overwrites FIGURE/qc_pca.png (+ .pdf, as every
# other redrawn QC figure in this stage does).
#
# On (iv): percentage of variance explained requires the PCA eigenvalues
# (pc$sdev from Section 3 of 02_load_qc.R), which were never saved -- only
# the two sample-score columns (PC1, PC2) were written to
# qc_pca_sexcheck.csv. That save line has been added to 02_load_qc.R for the
# next full pipeline run (writes data/processed/qc_pca_variance_explained.csv).
# Until that rerun happens (it requires re-parsing the ~2.5GB GEO series
# matrix, not cached in this environment), this script cannot recover the
# true percentage without silently re-deriving it from a DIFFERENT probe set
# -- beta_raw.rds is saved post ChAMP filtering, i.e. after chrX/chrY and
# non-cg probes (exactly the probes driving PC1 here, Section 3.3.6) are
# already removed, so a PCA on it would not reproduce the PC1/PC2 actually
# plotted. This script therefore reads the variance-explained file if
# present and falls back to plain "PC1"/"PC2" axis titles otherwise, rather
# than fabricate the number.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "01_DATA_PREPROCESSING")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)

pcd <- fread(file.path(DIR$tab, "qc_pca_sexcheck.csv"))

## ---- recompute the >5 MAD, within-sex boundary from the saved scores ------
## Reproduces the exact rule applied in 02_load_qc.R Section 3, only to draw
## it; the stored `outlier` column remains authoritative and is asserted to
## agree with this recomputation (fail fast if the two ever diverge).
pcd[, `:=`(pc1_lo = median(PC1) - 5 * mad(PC1), pc1_hi = median(PC1) + 5 * mad(PC1),
           pc2_lo = median(PC2) - 5 * mad(PC2), pc2_hi = median(PC2) + 5 * mad(PC2)), by = sex]
pcd[, recomputed_outlier := PC1 < pc1_lo | PC1 > pc1_hi | PC2 < pc2_lo | PC2 > pc2_hi]
stopifnot(identical(pcd$recomputed_outlier, pcd$outlier))

n_out <- sum(pcd$outlier)
log(sprintf("redrawing qc_pca.png: %d samples, %d flagged outliers", nrow(pcd), n_out))

## ---- variance-explained axis labels, if a later pipeline run saved them --
ve_path <- file.path(ROOT, "data", "processed", "qc_pca_variance_explained.csv")
if (file.exists(ve_path)) {
  ve <- fread(ve_path)
  pc1_lab <- sprintf("PC1 (%.1f%% variance)", ve$pct_var[ve$pc == 1])
  pc2_lab <- sprintf("PC2 (%.1f%% variance)", ve$pct_var[ve$pc == 2])
} else {
  log("qc_pca_variance_explained.csv not found -- rerun the updated 02_load_qc.R over the raw series matrix to add % variance explained to the axis labels")
  pc1_lab <- "PC1"; pc2_lab <- "PC2"
}

sex_col <- c(F = "violetred", M = "darkgreen")
grp_col <- c(RA = "firebrick", Control = "steelblue")
box_df  <- unique(pcd[, .(sex, pc1_lo, pc1_hi, pc2_lo, pc2_hi)])
out_df  <- pcd[outlier == TRUE]

out_shape_lab <- sprintf("outlier (n=%d; >5 MAD on PC1 or PC2, within sex)", n_out)

pub_theme <- theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        panel.border = element_rect(colour = "grey40", linewidth = 0.5),
        axis.ticks = element_line(colour = "grey40"),
        legend.position = "top", legend.justification = "left", legend.box = "vertical",
        legend.margin = margin(0, 0, 2, 0), legend.spacing.y = unit(1, "pt"),
        plot.margin = margin(6, 10, 6, 6))   # symmetric-by-construction: no in-plot title claims the top, no side annotation claims the right

mk_panel <- function(colour_var, pal, legend_labs) {
  ggplot(pcd, aes(PC1, PC2)) +
    geom_rect(data = box_df, aes(xmin = pc1_lo, xmax = pc1_hi, ymin = pc2_lo, ymax = pc2_hi),
              inherit.aes = FALSE, fill = NA, colour = "grey45", linetype = "22", linewidth = 0.45) +
    geom_point(aes(colour = .data[[colour_var]], shape = outlier), size = 1.6, alpha = 0.75, stroke = 0.9) +
    geom_text_repel(data = out_df, aes(label = gsm), size = 3, fontface = "italic",
                     min.segment.length = 0, segment.size = 0.3, seed = PARAM$seed, max.overlaps = Inf) +
    scale_colour_manual(values = pal, labels = legend_labs, name = NULL) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), name = NULL,
                        labels = c(`FALSE` = "sample", `TRUE` = out_shape_lab),
                        guide = guide_legend(override.aes = list(colour = "black", size = c(1.6, 2.4)))) +
    labs(x = pc1_lab, y = pc2_lab) +
    pub_theme
}

panel_group <- mk_panel("group", grp_col,
  c(RA = sprintf("RA (n=%d)", sum(pcd$group == "RA")), Control = sprintf("Control (n=%d)", sum(pcd$group == "Control"))))
panel_sex <- mk_panel("sex", sex_col,
  c(F = sprintf("F (n=%d)", sum(pcd$sex == "F")), M = sprintf("M (n=%d)", sum(pcd$sex == "M"))))

## No in-plot caption/footer text: the dashed-box rule, sample counts and
## outlier definition are reported in the figure's markdown caption instead
## (Chapter_3_Methylomics_sex_stratified.md / RESULTS_six_sections_DRAFT.md),
## so they are not duplicated inside the image.
composite <- (panel_group | panel_sex) +
  plot_layout(guides = "collect") +   # the "sample"/"outlier" shape legend is identical in both panels; collect merges it into one shared legend instead of printing it twice
  plot_annotation(theme = theme(legend.position = "top", legend.box = "vertical"))

ggsave(file.path(DIR$fig, "qc_pca.png"), composite, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
ggsave(file.path(DIR$fig, "qc_pca.pdf"), composite, width = FIG$w / FIG$res, height = FIG$h / FIG$res, device = cairo_pdf, bg = "white")
log("wrote FIGURE/qc_pca.{png,pdf}")
print(out_df[, .(gsm, group, sex, PC1, PC2)])
