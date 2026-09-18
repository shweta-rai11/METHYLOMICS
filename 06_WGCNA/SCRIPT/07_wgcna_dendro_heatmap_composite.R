# =============================================================================
# 07_wgcna_dendro_heatmap_composite.R -- one dendrogram + one module-trait
# heatmap for the sex-stratified networks, on the chapter's fixed canvas.
#
# (a) Dendrogram: the female network, block 1 (its largest block, 5,000 of
#     the 20,000 CpGs). The per-sex networks of 01_wgcna_sexstratified.R were
#     built with blockwiseModules() in 5,000-CpG blocks, so no single whole-
#     network dendrogram exists for either sex; block 1 is shown with two
#     colour rows: the 27 modules from blockwiseModules() and the 10 modules
#     after consolidation (mergeCloseModules(), TABLE/module_assignment_
#     female_merged10.csv). The female stratum is shown because it is the
#     primary stratum (all 10 consolidated modules RA-associated; its top
#     module, blue, is strongly preserved in the male network, Zsummary 54).
# (b) Heatmap: module-eigengene correlation with disease status for the
#     consolidated modules of BOTH sexes in one panel (female block, then
#     male block), in the transcriptomics chapter's labeledHeatmap format:
#     columns Control / RA, blue-white-red, "r (p)" in each cell, "*" on the
#     top (highest |r|) module within each sex, provided it also clears
#     BH-FDR < 0.05 there. Restricted to the top module per sex rather than
#     every FDR<0.05 module: with 10 female modules tested, all 10 pass
#     FDR<0.05 (n=491 gives power down to r~0.12), so starring every
#     significant module starred the whole female block. Source tables:
#     TABLE/module_trait_{female,male}_merged10.csv.
# Output: FIGURE/fig_wgcna_dendro_female_moduletrait_bothsexes.png
# (FIG canvas 3000 x 2850 px, 300 dpi). Run after 01_wgcna_sexstratified.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(WGCNA); library(magick) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "06_WGCNA"); DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
tmp <- tempdir()
W_A <- 1500; W_B <- FIG$w - W_A          # panel widths in px; heights = FIG$h
# W_B widened from the original 1250px: this composite crams 18 rows (10
# female + 1 blank separator + 7 male modules) into panel b, more than the
# transcriptomics chapter's single-sex heatmap this format was copied from,
# and at the original W_A=1750/W_B=1250 split the two-line "r\n(p)" cell
# text overlapped both within cells (column too narrow) and across rows
# (row too short) -- confirmed by direct visual inspection of the rendered
# PNG, not assumed. Fixed here by giving panel b more width and shrinking
# cex.text/the p-value format below, rather than by dropping information.

## ---- (a) female dendrogram, block 1, two colour rows ------------------------
net  <- readRDS(file.path(DIR$proc, "wgcna_sexstrat_net_female.rds"))
inp  <- readRDS(file.path(DIR$proc, "wgcna_input_female.rds"))            # 20000 CpGs x samples
cons <- fread(file.path(DIR$tab, "module_assignment_female_merged10.csv"))
stopifnot(identical(cons$cpg, rownames(inp)))
bg <- net$blockGenes[[1]]
cols <- cbind(`initial (27)` = net$colors[bg], `merged (10)` = cons$module[bg])
log(sprintf("female block 1: %d CpGs; %d initial / %d consolidated non-grey modules across the network",
            length(bg), length(setdiff(unique(net$colors), "grey")), length(setdiff(unique(cons$module), "grey"))))
pa <- file.path(tmp, "panel_a.png")
png(pa, W_A, FIG$h, res = FIG$res)
plotDendroAndColors(net$dendrograms[[1]], colors = cols, groupLabels = colnames(cols),
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
                    main = "", cex.colorLabels = 0.75, cex.axis = 0.8, cex.lab = 0.9,
                    marAll = c(1, 5, 1.5, 1), ylab = "Height (1 - TOM)")
dev.off()

## ---- (b) one module-trait heatmap, both sexes ------------------------------
mt <- rbindlist(lapply(c("female", "male"), function(sx) {
  d <- fread(file.path(DIR$tab, sprintf("module_trait_%s_merged10.csv", sx)))[module != "grey"]
  d[, sex := sx]; d[order(-abs(cor_RA))]
}))
mt[, sig := !is.na(fdr_RA) & fdr_RA < 0.05]
# star = significant AND the top (highest |r|) module within its sex, not
# every module clearing FDR<0.05: with 10 female modules tested, all 10 pass
# FDR<0.05 (n=491 gives power to detect even r~0.12), so an FDR-only star
# made every female row look equally noteworthy. Rows are already sorted by
# -abs(cor_RA) per sex (line 58), so row 1 within each sex group is the top
# module; restricting the star to that row highlights the strongest
# association per sex instead of the full significant set.
mt[, star := sig & seq_len(.N) == 1L, by = sex]
lab <- function(d) sprintf("%s%s (%s)", ifelse(d$star, "* ", ""), d$module, format(d$n_cpgs, big.mark = ",", trim = TRUE))
# trim = TRUE: format() otherwise right-pads every count to the width of the
# largest value in the whole 17-row vector ("9,820"/"9,865", 5 characters),
# so smaller counts silently pick up leading spaces baked into the label
# (e.g. male yellow, 126 CpGs, rendered as "( 126)" not "(126)") -- caught
# by direct visual inspection of the rendered PNG. trim gives each count
# its own tight width instead of aligning to the vector's widest entry.
blank <- data.table(module = "", n_cpgs = NA, cor_RA = NA, p_RA = NA, fdr_RA = NA, sex = "", sig = FALSE, star = FALSE)
rows <- rbindlist(list(mt[sex == "female"], blank, mt[sex == "male"]), fill = TRUE)
C <- cbind(Control = -rows$cor_RA, RA = rows$cor_RA); rownames(C) <- seq_len(nrow(C))
txt <- matrix(sprintf("%.2f (%.0e)", C, cbind(rows$p_RA, rows$p_RA)), ncol = 2)
txt[is.na(C)] <- ""
# single-line "r (p)" text, not "r\n(p)": at 18 rows (10 female + blank +
# 7 male) this panel has far more rows than the transcriptomics chapter's
# single-sex heatmap this format was copied from, and the two-line version
# overlapped both within a cell and across rows at the row heights this
# many rows leaves available -- confirmed by direct visual inspection of
# the rendered PNG. A single line plus the wider W_B above and smaller
# cex.text below fit all 18 rows without overlap.
ysym <- ifelse(rows$module == "", "", lab(rows))
nF <- sum(mt$sex == "female"); nM <- sum(mt$sex == "male")
pb <- file.path(tmp, "panel_b.png")
png(pb, W_B, FIG$h, res = FIG$res)
par(mar = c(3.5, 12.5, 4.5, 5))
# yLabels = ysym directly, not rownames(C)+ySymbols: with colorLabels =
# FALSE, WGCNA::labeledHeatmap displays yLabels verbatim and does NOT
# substitute ySymbols for it (ySymbols only overrides when colorLabels =
# TRUE, i.e. when yLabels are colour names to be swatched) -- confirmed by
# the previous render showing bare row numbers ("1".."18") instead of the
# intended "* blue (9,820)"-style module names.
labeledHeatmap(Matrix = C, xLabels = colnames(C), yLabels = ysym, colorLabels = FALSE,
               colors = blueWhiteRed(50), textMatrix = txt, setStdMargins = FALSE, cex.text = 0.5, cex.lab = 0.8,
               zlim = c(-0.4, 0.4), main = "", naColor = "white")   # |r| <= 0.30 for every module: a +-1 scale renders every cell near-white
# sex block labels in the left margin
usr <- par("usr"); n <- nrow(C)
yF <- usr[4] - (mean(seq_len(nF)) - 0.5) / n * (usr[4] - usr[3])
yM <- usr[4] - (mean(seq(nF + 2, n)) - 0.5) / n * (usr[4] - usr[3])
mtext("Female", side = 2, line = 10.8, at = yF, font = 2, cex = 0.85, las = 0)
mtext("Male",   side = 2, line = 10.8, at = yM, font = 2, cex = 0.85, las = 0)
xc <- grconvertX(0.5, from = "ndc", to = "user")     # centre titles on the whole panel, not the narrow plot region
mtext("Module-eigengene correlation with RA status", side = 3, line = 2.4, at = xc, cex = 0.75)
mtext("cell: r (p); colour scale -0.4 to 0.4; * top (highest |r|) module at BH-FDR < 0.05 within sex", side = 3, line = 1.1, at = xc, cex = 0.6)
dev.off()

## ---- assemble on the FIG canvas ---------------------------------------------
A <- image_read(pa); B <- image_read(pb)
A <- image_annotate(A, "a", size = 60, weight = 700, location = "+30+20")
B <- image_annotate(B, "b", size = 60, weight = 700, location = "+20+20")
out <- image_append(c(A, B))
out <- image_extent(out, sprintf("%dx%d", FIG$w, FIG$h), gravity = "west", color = "white")
path <- file.path(DIR$fig, "fig_wgcna_dendro_female_moduletrait_bothsexes.png")
image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
log(sprintf("wrote %s (%s)", basename(path), paste(image_info(out)[, c("width", "height")], collapse = "x")))
log(sprintf("heatmap rows: female %d modules (%d at FDR<0.05, %d starred [top]), male %d modules (%d at FDR<0.05, %d starred [top])",
            nF, sum(mt[sex == "female"]$sig), sum(mt[sex == "female"]$star),
            nM, sum(mt[sex == "male"]$sig), sum(mt[sex == "male"]$star)))
