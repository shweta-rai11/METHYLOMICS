# =============================================================================
# 07_wgcna_dendro_heatmap_composite.R -- one dendrogram + one module-trait
# heatmap PER SEX for the sex-stratified networks, on the chapter's fixed
# canvas. Visualisation only: reads the saved networks and tables of
# 01_wgcna_sexstratified.R, recomputes nothing.
#
# One figure per sex (female, male), each with:
# (a) Dendrogram: that sex's network, block 1 (its largest block, ~5,000 of
#     the 20,000 CpGs). The per-sex networks of 01_wgcna_sexstratified.R were
#     built with blockwiseModules() in 5,000-CpG blocks, so no single whole-
#     network dendrogram exists for either sex; block 1 is shown with two
#     colour rows: the initial modules from blockwiseModules() (27 female,
#     40 male) and the modules after consolidation (mergeCloseModules(); 10
#     female, 7 male; TABLE/module_assignment_{sex}_merged10.csv).
# (b) Heatmap: module-eigengene correlation with disease status for that
#     sex's consolidated modules, in the transcriptomics chapter's
#     labeledHeatmap format: columns Control / RA, blue-white-red, "r (p)" in
#     each cell, "*" on the top (highest |r|) module, provided it also clears
#     BH-FDR < 0.05. Restricted to the top module rather than every FDR<0.05
#     module: with 10 female modules tested, all 10 pass FDR<0.05 (n=345
#     gives power down to r~0.12), so starring every significant module
#     starred the whole female heatmap. Both sexes share the same colour
#     scale (-0.4 to 0.4) so the two figures are directly comparable. Source
#     tables: TABLE/module_trait_{female,male}_merged10.csv.
# Output: FIGURE/fig_wgcna_dendro_moduletrait_{female,male}.png
# (FIG canvas 3000 x 2850 px, 300 dpi). Run after 01_wgcna_sexstratified.R.
# Supersedes the single both-sex composite
# (fig_wgcna_dendro_female_moduletrait_bothsexes.png: female dendrogram only,
# both sexes stacked in one heatmap).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(WGCNA); library(magick) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "06_WGCNA"); DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
tmp <- tempdir()
W_A <- 1500; W_B <- FIG$w - W_A          # panel widths in px; heights = FIG$h

make_figure <- function(sx) {
  ## ---- (a) dendrogram, block 1, two colour rows ------------------------------
  net  <- readRDS(file.path(DIR$proc, sprintf("wgcna_sexstrat_net_%s.rds", sx)))
  inp  <- readRDS(file.path(DIR$proc, sprintf("wgcna_input_%s.rds", sx)))       # 20000 CpGs x samples
  cons <- fread(file.path(DIR$tab, sprintf("module_assignment_%s_merged10.csv", sx)))
  stopifnot(identical(cons$cpg, rownames(inp)))
  bg <- net$blockGenes[[1]]
  n_init <- length(setdiff(unique(net$colors), "grey")); n_cons <- length(setdiff(unique(cons$module), "grey"))
  cols <- cbind(net$colors[bg], cons$module[bg])
  colnames(cols) <- c(sprintf("initial (%d)", n_init), sprintf("merged (%d)", n_cons))
  log(sprintf("%s block 1: %d CpGs; %d initial / %d consolidated non-grey modules across the network",
              sx, length(bg), n_init, n_cons))
  pa <- file.path(tmp, sprintf("panel_a_%s.png", sx))
  png(pa, W_A, FIG$h, res = FIG$res)
  plotDendroAndColors(net$dendrograms[[1]], colors = cols, groupLabels = colnames(cols),
                      dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
                      main = "", cex.colorLabels = 0.75, cex.axis = 0.8, cex.lab = 0.9,
                      marAll = c(1, 5, 1.5, 1), ylab = "Height (1 - TOM)")
  dev.off()

  ## ---- (b) module-trait heatmap, this sex only --------------------------------
  mt <- fread(file.path(DIR$tab, sprintf("module_trait_%s_merged10.csv", sx)))[module != "grey"]
  mt <- mt[order(-abs(cor_RA))]
  mt[, sig := !is.na(fdr_RA) & fdr_RA < 0.05]
  # star = significant AND the top (highest |r|) module, not every module
  # clearing FDR<0.05 (see header). Rows are sorted by -abs(cor_RA) above, so
  # row 1 is the top module.
  mt[, star := sig & seq_len(.N) == 1L]
  # trim = TRUE: format() otherwise right-pads every count to the width of the
  # largest value in the vector, baking leading spaces into smaller counts
  # (e.g. "( 126)" not "(126)").
  ysym <- sprintf("%s%s (%s)", ifelse(mt$star, "* ", ""), mt$module, format(mt$n_cpgs, big.mark = ",", trim = TRUE))
  C <- cbind(Control = -mt$cor_RA, RA = mt$cor_RA); rownames(C) <- seq_len(nrow(C))
  txt <- matrix(sprintf("%.2f (%.0e)", C, cbind(mt$p_RA, mt$p_RA)), ncol = 2)
  pb <- file.path(tmp, sprintf("panel_b_%s.png", sx))
  png(pb, W_B, FIG$h, res = FIG$res)
  par(mar = c(3.5, 11, 4.5, 5))
  # yLabels = ysym directly, not rownames(C)+ySymbols: with colorLabels =
  # FALSE, WGCNA::labeledHeatmap displays yLabels verbatim and does NOT
  # substitute ySymbols for it.
  labeledHeatmap(Matrix = C, xLabels = colnames(C), yLabels = ysym, colorLabels = FALSE,
                 colors = blueWhiteRed(50), textMatrix = txt, setStdMargins = FALSE, cex.text = 0.6, cex.lab = 0.85,
                 zlim = c(-0.4, 0.4), main = "", naColor = "white")   # |r| <= 0.30 for every module: a +-1 scale renders every cell near-white
  xc <- grconvertX(0.5, from = "ndc", to = "user")     # centre titles on the whole panel, not the narrow plot region
  mtext("Module-eigengene correlation with RA status", side = 3, line = 2.4, at = xc, cex = 0.75)
  mtext("cell: r (p); colour scale -0.4 to 0.4; * top (highest |r|) module at BH-FDR < 0.05", side = 3, line = 1.1, at = xc, cex = 0.6)
  dev.off()

  ## ---- assemble on the FIG canvas ---------------------------------------------
  A <- image_read(pa); B <- image_read(pb)
  A <- image_annotate(A, "a", size = 60, weight = 700, location = "+30+20")
  B <- image_annotate(B, "b", size = 60, weight = 700, location = "+20+20")
  out <- image_append(c(A, B))
  out <- image_extent(out, sprintf("%dx%d", FIG$w, FIG$h), gravity = "west", color = "white")
  path <- file.path(DIR$fig, sprintf("fig_wgcna_dendro_moduletrait_%s.png", sx))
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%s)", basename(path), paste(image_info(out)[, c("width", "height")], collapse = "x")))
  log(sprintf("%s heatmap: %d modules (%d at FDR<0.05, %d starred [top])", sx, nrow(mt), sum(mt$sig), sum(mt$star)))
}

for (sx in c("female", "male")) make_figure(sx)
