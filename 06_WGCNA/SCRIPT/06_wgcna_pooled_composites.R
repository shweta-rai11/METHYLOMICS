#!/usr/bin/env Rscript
# =============================================================================
# 06_wgcna_pooled_composites.R -- assemble the pooled-network WGCNA panels
# (03-05 of this stage) into the thesis-canvas composite figures, one per
# figure of the transcriptomics chapter's WGCNA figure set, at the fixed
# FIG canvas (3000 x 2850 px, 300 dpi, i.e. 10 x 9.5 in / 25.4 x 24.1 cm;
# UTILITIES/SCRIPT/config.R). Each panel is drawn at its native aspect ratio
# (cowplot::draw_image), never stretched, exactly as the transcriptomics
# composite scripts do. Every panel within a composite is labelled A), B),
# C), ... (top-left corner, cowplot::plot_grid's `labels` argument) in
# reading order, so each sub-panel can be referenced individually in the
# thesis text.
#
# Composites written to 06_WGCNA/FIGURE:
#   fig_wgcna_soft_threshold_composite.png           A) CpG variability  B) sample clustering  C) scale independence / mean connectivity
#   fig_wgcna_female_dendro_moduletrait_composite.png A) female CpG dendrogram  B) module-trait (female samples)
#   fig_wgcna_male_dendro_moduletrait_composite.png   A) male CpG dendrogram    B) module-trait (male samples)
#   fig_wgcna_dendro_moduletrait_composite.png        A) pooled CpG dendrogram  B) module-trait (disease, sex)
#   fig_wgcna_disease_heatmap_moduletrait_composite.png  A) disease-module heatmap  B) module-trait (all samples)
#   fig_wgcna_candidates_composite.png               A) candidates scatter  B) disease-module eigengene by group x sex
#   fig_wgcna_hubs_correlation_composite.png         A) hub CpGs  B) kME vs GS  C) module eigengene correlation
#   fig_diseasemod_venn_<module>_composite.png       A) male hypo  B) male hyper  C) female hypo  D) female hyper, one composite per disease module
#   fig_venn_disease_candidates_composite.png        A) male candidates  B) female candidates
#   fig_module_trait_disease_selection_composite.png single-panel heatmap (All / Female / Male columns already inside the one image; not sub-labelled)
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(cowplot); library(magick) })
STAGE_DIR <- file.path(ROOT, "06_WGCNA"); DIR$fig <- file.path(STAGE_DIR, "FIGURE")
say <- function(...) cat(sprintf(...), "\n", sep = "")
W_IN <- FIG$w / FIG$res; H_IN <- FIG$h / FIG$res
LBL_SIZE <- 18

P <- function(f, ...) {
  p <- file.path(DIR$fig, f)
  if (!file.exists(p)) stop("missing panel: ", p)
  ggdraw() + draw_image(p, ...)
}
lbls <- function(n) paste0(LETTERS[seq_len(n)], ")")
save_comp <- function(g, name) {
  ggsave2(file.path(DIR$fig, name), g, width = W_IN, height = H_IN, dpi = FIG$res, bg = "white")
  say("wrote %s", name)
}
w <- readRDS(file.path(DIR$proc, "wgcna_pooled_results.rds"))
dis_mods <- w$disease_modules

# 1. network construction summary: A) B) top row, C) bottom row (already a 2-subpanel base-R image)
top <- plot_grid(P("fig_wgcna_01_cpg_variance.png"), P("fig_wgcna_02_sample_clustering.png"),
                 ncol = 2, rel_widths = c(0.64, 1), labels = lbls(2), label_size = LBL_SIZE)
save_comp(plot_grid(top, P("fig_wgcna_03_soft_threshold.png"), ncol = 1, rel_heights = c(0.6, 1),
                    labels = c("", "C)"), label_size = LBL_SIZE),
          "fig_wgcna_soft_threshold_composite.png")

# 2-3. per-sex dendrogram | module-trait heatmap of that sex's samples
for (sx in c("female", "male")) {
  g <- plot_grid(P(sprintf("fig_wgcna_%s_dendro_%s.png", if (sx == "female") "13" else "14", sx)),
                 P(sprintf("fig_wgcna_module_trait_RAvsControl_%s.png", sx)),
                 ncol = 2, rel_widths = c(1.45, 1), labels = lbls(2), label_size = LBL_SIZE)
  save_comp(g, sprintf("fig_wgcna_%s_dendro_moduletrait_composite.png", sx))
}

# 4. pooled dendrogram | module-trait (disease, sex)
save_comp(plot_grid(P("fig_wgcna_04_dendrogram.png"), P("fig_wgcna_05_module_trait.png"),
                    ncol = 2, rel_widths = c(1.5, 1), labels = lbls(2), label_size = LBL_SIZE),
          "fig_wgcna_dendro_moduletrait_composite.png")

# 5. disease-module heatmap | module-trait, all samples
save_comp(plot_grid(P("fig_wgcna_10_disease_heatmap.png"), P("fig_wgcna_module_trait_RAvsControl_all.png"),
                    ncol = 2, rel_widths = c(1.55, 1), labels = lbls(2), label_size = LBL_SIZE),
          "fig_wgcna_disease_heatmap_moduletrait_composite.png")

# 6. candidates | disease-module eigengene by group x sex
save_comp(plot_grid(P("fig_wgcna_16_candidates.png"), P("fig_wgcna_11_ME_by_group_sex.png"),
                    ncol = 2, rel_widths = c(1.6, 1), labels = lbls(2), label_size = LBL_SIZE),
          "fig_wgcna_candidates_composite.png")

# 7. hub CpGs (A) / kME vs GS (B), stacked | module eigengene correlation (C)
left <- plot_grid(P("fig_wgcna_09_hub_cpgs.png"), P("fig_wgcna_08_kME_vs_GS.png"),
                  ncol = 1, labels = lbls(2), label_size = LBL_SIZE)
save_comp(plot_grid(left, P("fig_wgcna_07_ME_correlation.png"), ncol = 2, rel_widths = c(1.25, 1),
                    labels = c("", "C)"), label_size = LBL_SIZE),
          "fig_wgcna_hubs_correlation_composite.png")

# 8-9. directional Venns per disease module: A) male hypo  B) male hyper  C) female hypo  D) female hyper
for (m in dis_mods) {
  g <- plot_grid(P(sprintf("fig_diseasemod_venn_%s_male_hypo.png", m)),   P(sprintf("fig_diseasemod_venn_%s_male_hyper.png", m)),
                 P(sprintf("fig_diseasemod_venn_%s_female_hypo.png", m)), P(sprintf("fig_diseasemod_venn_%s_female_hyper.png", m)),
                 ncol = 2, labels = lbls(4), label_size = LBL_SIZE)
  save_comp(g, sprintf("fig_diseasemod_venn_%s_composite.png", m))
}

# 10. candidate Venns: A) male  B) female
save_comp(plot_grid(P("fig_venn_male_disease_candidates.png"), P("fig_venn_female_disease_candidates.png"),
                    ncol = 2, labels = lbls(2), label_size = LBL_SIZE),
          "fig_venn_disease_candidates_composite.png")

# 11. module-trait disease-selection heatmap on the canvas (single panel, no sub-label)
save_comp(P("fig_module_trait_disease_selection.png"), "fig_module_trait_disease_selection_composite.png")
say("DONE")
