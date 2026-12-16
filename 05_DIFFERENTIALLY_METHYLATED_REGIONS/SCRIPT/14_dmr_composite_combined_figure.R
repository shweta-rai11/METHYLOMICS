#!/usr/bin/env Rscript
# =============================================================================
# 14_dmr_composite_combined_figure.R -- the region-level analysis of the combined model
# (both sexes pooled, sex as covariate, dmrff; training fold n = 483) in the format of
# Figure1_COMBINED_selection.png (stage 10): project canvas (config.R FIG), Arial, lettered
# panels, grey strip header on every box, gap from page edge to the outermost box border equal
# left and right. Two figures, both in FIGURE/DMR_combined/:
#
#   DMR_combined.png                         (as the per-sex files of script 15, table last)
#     a  Figure 16: region-level Manhattan plot, 1,997 candidate regions (full width)
#     b  regions hypermethylated / hypomethylated in RA (descriptive tier, region p < 1e-3;
#        the DMRs among them are counted in the panel)
#     c  region Delta-beta (RA - Control) by direction (same tier)
#     d  Table 8: the seven combined-model DMRs at FDR < 0.05 (Table 3.7c) (full width)
#   Diff_meth_region_combined_boxplots.png   (separate, like the 17-CpG box plots of stage 04)
#     one box plot per combined-model DMR: covariate-adjusted region methylation, Control vs RA
#
# Each panel is also cut out as its own file (UTILITIES/SCRIPT/panel_cut.R): DMR_combined_<letter>_<what>.png
# and DMR_combined_boxplots_<letter>_<gene>.png, the letter being the one printed in the figure.
# Panels b and c are the combined-model counterpart of panels b and c of the per-sex files
# (07_dmr_hyper_hypo_figure.R does this for the strata only); direction is the sign of dmrff's z.
#
# Reads TABLE/dmrff_combined_{full,significant,summary}.csv (09_dmrff_combined.R) and, for the box plots,
# data/processed/dmrff_combined_dmr_adjusted.rds (16_dmrff_combined_adjusted_methylation.R); nothing else is
# refitted. Gene region and CpG-island context are the manifest annotation columns of the DMR table.
# Command-line arguments (main, boxplots) restrict the run.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "panel_cut.R"))   # cut_panels(), slug()
suppressMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(magick) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
FONT <- "Arial"
stopifnot(grepl("arial", basename(systemfonts::match_fonts(FONT)$path), ignore.case = TRUE))
BASE <- 9.5; TXT <- (BASE - 1.5) / .pt
MARGIN_PX <- 60
INK <- "grey15"
update_geom_defaults("text", list(family = FONT)); update_geom_defaults("text_repel", list(family = FONT))
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))
boxed <- function(p, lab) p + facet_wrap(vars(.strip), labeller = labeller(.strip = function(x) lab)) + geom_blank(data = data.frame(.strip = "x"), inherit.aes = FALSE)
tag <- function(p, l) p + labs(tag = l)

## ---- data -------------------------------------------------------------------------------------------------------------------
full <- fread(file.path(DIR$tab, "dmrff_combined_full.csv")); sig <- fread(file.path(DIR$tab, "dmrff_combined_significant.csv"))
full[, is_dmr := q_bh_alltests < 0.05]
stopifnot(nrow(full) == 1997, nrow(sig) == 7, sum(full$is_dmr) == 7, full$number.tests[1] == 457208)   # the counts of the captions
setorder(sig, p_region)
summ <- fread(file.path(DIR$tab, "dmrff_combined_summary.csv"))
DIRS <- c("Hyper in RA", "Hypo in RA"); DIR_LAB <- c("Hyper in RA" = "Hyper\nin RA", "Hypo in RA" = "Hypo\nin RA")
reg <- full[n_cpgs >= 2 & p_region < 1e-3][, direction := factor(ifelse(z > 0, DIRS[1], DIRS[2]), levels = DIRS)]      # descriptive tier of the summary table, NOT a significance threshold
stopifnot(nrow(reg) == summ$n_tier_p1e3, sum(reg$direction == DIRS[1]) == summ$n_tier_hyper, sum(reg$direction == DIRS[2]) == summ$n_tier_hypo,
          sum(sig$z > 0) == summ$n_hyper, sum(sig$z < 0) == summ$n_hypo)                        # the counts drawn are those of the saved summary
only <- commandArgs(trailingOnly = TRUE); RUN <- function(k) !length(only) || k %in% only

## ---- a) Table 8 ---------------------------------------------------------------------------------------------------------------
join_unique <- function(x) paste(unique(trimws(strsplit(x, ";")[[1]])), collapse = "; ")
cap <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substring(x, 2)))
cgi_lab <- c(island = "Island", shore = "Shore", shelf = "Shelf", opensea = "Open sea")
also <- ifelse(sig$overlaps_female_dmr & sig$overlaps_male_dmr, "Female and male (Table 7)", ifelse(sig$overlaps_female_dmr, "Female (Table 7)", ifelse(sig$overlaps_male_dmr, "Male (Table 7)", "-")))
TABLE_W_PT <- 600; TABLE_PAD_PT <- 9        # first guess, replaced by the width measured on the render (loop at the end)
table_panel <- function() {
  n <- nrow(sig)
  cols <- list(region = c("Region (hg19)", sprintf("%s:%s-%s", sig$chr, fmt(sig$start), fmt(sig$end))), ncpg = c("CpGs", sig$n_cpgs), gene = c("Gene", sub(";.*", "", sig$genes)),
               greg = c("Gene region", vapply(sig$features, join_unique, "")), cgi = c("CpG-island\ncontext", cgi_lab[sig$cgi]),
               z = c("z", sprintf("%.2f", sig$z)), p = c("Region p", sprintf("%.1E", sig$p_region)), bonf = c("Bonferroni p", sprintf("%.3f", sig$p_bonferroni)),
               fdr = c("FDR", sprintf("%.3f", sig$q_bh_alltests)), also = c("Also a sex-stratified\nDMR", also))
  right <- names(cols) %in% c("z", "p", "bonf", "fdr")                                    # numeric columns are right-aligned
  tw <- function(x, sz, bold = FALSE) max(systemfonts::shape_string(unlist(strsplit(x, "\n")), family = FONT, weight = if (bold) "bold" else "normal", size = sz, res = 72)$metrics$width)
  for (sz in seq(11, 6.5, by = -0.5)) {                                                   # the largest font at which the columns keep a gap of at least 12 pt
    w <- vapply(cols, function(v) max(tw(as.character(v[-1]), sz), tw(v[1], sz, TRUE)), 1)
    gap <- (TABLE_W_PT - 2 * TABLE_PAD_PT - sum(w)) / (length(w) - 1)
    if (gap >= 12) break
  }
  stopifnot(gap > 6)
  x0 <- TABLE_PAD_PT + c(0, cumsum(w[-length(w)] + gap))
  ax <- ifelse(right, x0 + w, x0) / TABLE_W_PT; hj <- as.numeric(right)
  long <- rbindlist(lapply(seq_along(cols), function(k) data.table(x = ax[k], hjust = hj[k], y = n:1, lab = as.character(cols[[k]][-1]))))
  head <- data.table(x = ax, hjust = hj, y = n + 1.35, lab = vapply(cols, `[`, "", 1))
  d <- data.table(y = n:1)
  ggplot() +
    geom_rect(data = d[seq(2, n, by = 2)], aes(ymin = y - 0.5, ymax = y + 0.5), xmin = 0, xmax = 1, fill = "grey96") +
    annotate("segment", x = 0, xend = 1, y = n + 0.55, yend = n + 0.55, linewidth = 0.4, colour = "grey35") +
    geom_text(data = long, aes(x = x, y = y, label = lab, hjust = hjust), size = sz / .pt, colour = INK) +
    geom_text(data = head, aes(x = x, y = y, label = lab, hjust = hjust), size = sz / .pt, fontface = "bold", colour = INK, lineheight = 0.9) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0.4, n + 2.2), expand = c(0, 0)) +
    th + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())
}

## ---- b) region-level Manhattan plot (as 10_dmrff_manhattan_composite_figures.R) ------------------------------------------------------------
HG19 <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431, 135534747,
          135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248, 59128983, 63025520, 48129895, 51304566)
OFFSET <- c(0, cumsum(as.numeric(HG19)))[1:22] / 1e6; MB <- HG19 / 1e6; TOTAL <- sum(MB)                         # Mb
MHC <- c(28477797, 33448354) / 1e6
mh <- copy(full)[, chr_num := suppressWarnings(as.integer(sub("^chr", "", chr)))][!is.na(chr_num) & chr_num >= 1 & chr_num <= 22]
mh[, `:=`(x = OFFSET[chr_num] + (start + end) / 2e6, y = -log10(p_region))]
size_of <- function(n) 0.9 + 0.55 * log2(pmax(n, 1))                                                             # point size grows with the number of CpGs (key below uses the same rule)
mh[, `:=`(sz = size_of(n_cpgs), col = ifelse(chr_num %% 2 == 1, "grey35", "steelblue4"))]
thr_b <- -log10(0.05 / mh$number.tests[1]); thr_f <- -log10(max(mh[is_dmr == TRUE, p_region]))
YMAX <- max(mh$y, thr_b) * 1.40
lab <- mh[is_dmr == TRUE][, gene := sub(";.*$", "", genes)][gene != ""]
manhattan <- function() {
  ky <- YMAX * 0.955 - (0:4) * 0.46; kx <- 40; kx2 <- 640                                                    # key in the empty upper left, above the Bonferroni line
  ggplot() +
    annotate("rect", xmin = OFFSET[6] + MHC[1], xmax = OFFSET[6] + MHC[2], ymin = 0, ymax = Inf, fill = "goldenrod1", alpha = 0.25) +
    geom_vline(xintercept = OFFSET[-1], colour = "grey85", linewidth = 0.2) +
    geom_point(data = mh[is_dmr == FALSE], aes(x, y, size = sz, colour = col), alpha = 0.35, stroke = 0) +
    geom_hline(yintercept = thr_b, linetype = 2, colour = "firebrick", linewidth = 0.5) +
    geom_hline(yintercept = thr_f, linetype = 3, colour = "grey25", linewidth = 0.6) +
    geom_point(data = mh[is_dmr == TRUE], aes(x, y, size = sz), colour = "firebrick", stroke = 0) +
    geom_text_repel(data = lab, aes(x, y, label = gene), fontface = "italic", size = TXT * 1.05, seed = 1, max.overlaps = Inf, bg.colour = "white", bg.r = 0.1,
                    segment.colour = "grey50", segment.size = 0.3, min.segment.length = 0, box.padding = 0.5, force = 4, nudge_y = 0.55, direction = "both",
                    xlim = c(960, TOTAL), ylim = c(thr_b + 0.3, YMAX * 0.93), max.iter = 50000) +   # every label above the Bonferroni line and right of the key
    ## key: significance and reference lines (left), region size (right of it)
    geom_point(aes(x = kx + 60, y = ky[1]), colour = "firebrick", size = 3) + annotate("text", x = kx + 150, y = ky[1], label = "DMR (BH q < 0.05)", hjust = 0, size = TXT) +
    geom_point(aes(x = kx + 60, y = ky[2]), colour = "grey35", alpha = 0.5, size = 3) + annotate("text", x = kx + 150, y = ky[2], label = "not significant", hjust = 0, size = TXT) +
    annotate("segment", x = kx, xend = kx + 120, y = ky[3], yend = ky[3], linetype = 2, colour = "firebrick", linewidth = 0.5) + annotate("text", x = kx + 150, y = ky[3], label = "Bonferroni p = 0.05", hjust = 0, size = TXT) +
    annotate("segment", x = kx, xend = kx + 120, y = ky[4], yend = ky[4], linetype = 3, colour = "grey25", linewidth = 0.6) + annotate("text", x = kx + 150, y = ky[4], label = "BH q = 0.05", hjust = 0, size = TXT) +
    annotate("rect", xmin = kx, xmax = kx + 120, ymin = ky[5] - 0.11, ymax = ky[5] + 0.11, fill = "goldenrod1", alpha = 0.5) + annotate("text", x = kx + 150, y = ky[5], label = "extended MHC", hjust = 0, size = TXT) +
    annotate("text", x = kx2, y = ky[1], label = "Region size", hjust = 0, fontface = "bold", size = TXT) +
    geom_point(aes(x = kx2 + 60, y = ky[2:4], size = size_of(c(2, 5, 10))), colour = "grey35") + annotate("text", x = kx2 + 150, y = ky[2:4], label = c("2 CpGs", "5 CpGs", "10 CpGs"), hjust = 0, size = TXT) +
    scale_colour_identity() + scale_size_identity() +
    scale_x_continuous(breaks = OFFSET + MB / 2, labels = 1:22, expand = c(0, 0)) + scale_y_continuous(breaks = 0:8) +
    coord_cartesian(xlim = c(0, TOTAL), ylim = c(0, YMAX), expand = FALSE) +
    labs(x = "Chromosome (hg19, autosomes)", y = expression(-log[10] ~ "(region" ~ italic(p) * ")")) + th + theme(panel.grid.major = element_blank())
}

## ---- b, c) hyper / hypomethylated regions of the combined model (as panels b, c of script 15) -------------------------------------------------
COL_ALL <- "grey45"
cnt <- reg[, .N, by = direction]
count_panel <- ggplot(cnt, aes(direction, N)) + geom_col(width = 0.5, colour = "black", linewidth = 0.3, fill = COL_ALL) +
  geom_text(aes(label = N), vjust = -0.5, size = TXT * 1.1) +
  annotate("text", x = 2.45, y = max(cnt$N) * 0.93, hjust = 1, size = TXT, lineheight = 1.05,
           label = sprintf("DMRs at FDR < 0.05:\n%d hyper, %d hypo", summ$n_hyper, summ$n_hypo)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + scale_x_discrete(labels = DIR_LAB) +
  labs(x = NULL, y = "Number of regions") + th + theme(panel.grid.major.x = element_blank())
whisk <- range(reg[, boxplot.stats(dbeta_all)$stats[c(1, 5)], by = direction]$V1) * 1.1              # whisker range; outliers are not drawn
dbeta_panel <- ggplot(reg, aes(direction, dbeta_all)) + geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  stat_boxplot(geom = "errorbar", width = 0.25, linewidth = 0.4, colour = "grey25") +
  geom_boxplot(width = 0.45, outlier.shape = NA, linewidth = 0.4, alpha = 0.55, fill = COL_ALL, colour = "grey25") +
  scale_x_discrete(labels = DIR_LAB) + coord_cartesian(ylim = whisk) +
  labs(x = NULL, y = expression(Delta * beta ~ "(RA - Control)")) + th + theme(panel.grid.major.x = element_blank())
log(sprintf("tier: %d regions (%d hyper, %d hypo); DMRs: %d hyper, %d hypo", nrow(reg), summ$n_tier_hyper, summ$n_tier_hypo, summ$n_hyper, summ$n_hypo))

## ---- figure machinery: render at the canvas size, equalise the page-edge gaps, cut every panel out --------------------------------------------
ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)), plot.margin = margin(2, 2, 2, 2))
render <- function(fig, w_px, h_px) {
  f <- tempfile(fileext = ".png")
  ggsave(f, fig, width = w_px / FIG$res, height = h_px / FIG$res, dpi = FIG$res, bg = "white", device = ragg::agg_png)
  image_trim(image_read(f))
}
box_edges <- function(im) {
  r <- image_data(image_convert(im, colorspace = "gray"), "gray")
  a <- matrix(as.integer(r[1, , ]), nrow = dim(r)[2]) < 140
  run <- apply(a, 1, function(v) { e <- rle(v); if (any(e$values)) max(e$lengths[e$values]) else 0L })
  x <- which(run > 0.5 * max(run)); c(left = min(x), right = max(x), width = nrow(a))   # box borders are the longest dark vertical runs
}
outdir <- file.path(DIR$fig, "DMR_combined"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
w0 <- FIG$w - 2 * MARGIN_PX; h0 <- FIG$h - 2 * MARGIN_PX
save_figure <- function(build, design, outfile, files, has_table) {
  for (outer in 1:4) {                                           # a full-width table box: its width in points is only known after rendering
    fig <- build(); dw <- w0; dh <- h0
    for (pass in 1:4) {
      im <- render(fig, dw, dh); ii <- image_info(im); e <- box_edges(im)
      gut_l <- e[["left"]] - 1; gut_r <- e[["width"]] - e[["right"]]
      tw <- FIG$w - 2 * MARGIN_PX - (gut_l - gut_r)
      if (abs(ii$width - tw) <= 1 && abs(ii$height - h0) <= 1) break
      dw <- dw + (tw - ii$width); dh <- dh + (h0 - ii$height)
    }
    if (!has_table) break
    box_pt <- (e[["right"]] - e[["left"]] + 1) * 72 / FIG$res
    log(sprintf("table box %.1f pt wide (layout assumed %.1f pt)", box_pt, TABLE_W_PT))
    if (abs(box_pt - TABLE_W_PT) <= 1.5) break
    TABLE_W_PT <<- box_pt
  }
  stopifnot(abs(ii$width - tw) <= 2, abs(ii$height - h0) <= 2)
  off_x <- round((FIG$w - (e[["right"]] - e[["left"]] + 1)) / 2) - e[["left"]] + 1
  off_y <- (FIG$h - ii$height) %/% 2
  out <- image_composite(image_blank(FIG$w, FIG$h, "white"), im, offset = sprintf("+%d+%d", off_x, off_y))
  path <- file.path(outdir, outfile)
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%d passes): %d x %d px; page edge to outermost box: left %d px, right %d px; ink to page edge: top %d, bottom %d px", basename(path), pass, FIG$w, FIG$h,
              off_x + e[["left"]] - 1, FIG$w - (off_x + e[["right"]]), off_y, FIG$h - ii$height - off_y))
  pf <- cut_panels(out, design, files, outdir)
  log(sprintf("wrote %d panels of %s: %s", length(pf), basename(path), paste(sub("\\.png$", "", basename(pf)), collapse = ", ")))
}

## ---- figure 1: Manhattan, hyper / hypo, delta-beta, table ---------------------------------------------------------------------------------------
if (RUN("main")) {
  DESIGN <- "AA\nBC\nDD"
  STRIP <- c(sprintf("Combined model, both sexes pooled (n = 483): %s candidate regions", fmt(nrow(full))), "Regions by direction", "Region \u0394\u03b2 (RA - Control)",
             "Table 8: combined-model differentially methylated regions at FDR < 0.05, both sexes pooled (training fold)")
  build <- function() {
    pn <- Map(function(p, s, l) tag(boxed(p, s), l), list(manhattan(), count_panel, dbeta_panel, table_panel()), STRIP, letters[1:4]); names(pn) <- LETTERS[1:4]
    wrap_plots(pn, design = DESIGN, widths = c(1, 1), heights = c(1.15, 1, 0.75)) +
      plot_annotation(title = "Combined-model differentially methylated regions, both sexes pooled (n = 483, training fold)", theme = ttl_theme)
  }
  save_figure(build, DESIGN, "DMR_combined.png",
              c(A = "DMR_combined_a_manhattan", B = "DMR_combined_b_regions_by_direction", C = "DMR_combined_c_region_delta_beta", D = "DMR_combined_d_table"), TRUE)
  for (old in file.path(outdir, c("DMR_combined_a_table.png", "DMR_combined_b_manhattan.png"))) if (file.exists(old)) file.remove(old)   # superseded panel files of the earlier two-box layout
}

## ---- figure 2: box plots of the combined DMRs, separate because there are many panels in the combined analysis -----------------------------------
if (RUN("boxplots")) {
  cache <- file.path(DIR$proc, "dmrff_combined_dmr_adjusted.rds")
  if (!file.exists(cache)) stop("run 16_dmrff_combined_adjusted_methylation.R first (adjusted region methylation of the combined DMRs)")
  adj <- readRDS(cache); sig[, id := sprintf("%s:%d-%d", chr, start, end)]; stopifnot(setequal(unique(adj$id), sig$id))
  n_grp <- adj[id == sig$id[1], table(group)]
  gm <- fread(file.path(DIR$tab, "dmrff_combined_dmr_adjusted_group_means.csv"))
  sci <- function(p) { e <- floor(log10(p)); sprintf("italic(P) == \"%.1f\" %%*%% 10^%d", p / 10^e, e) }
  COL_GROUP <- c(Control = "#0072B2", RA = "#D55E00")
  box_panel <- function(i) {
    a <- adj[id == sig$id[i]]; a[, group := factor(group, levels = names(COL_GROUP))]
    stopifnot(abs(a[group == "RA", mean(beta_adj)] - gm[id == sig$id[i] & group == "RA", mean_adj_beta]) < 1e-9)          # plotted values reproduce the saved group means
    top <- max(a$beta_adj) + 0.10 * diff(range(a$beta_adj))
    ggplot(a, aes(group, beta_adj, fill = group, colour = group)) +
      geom_point(position = position_jitter(width = 0.17, height = 0, seed = PARAM$seed), size = 0.5, alpha = 0.45, stroke = 0) +
      stat_boxplot(geom = "errorbar", width = 0.25, linewidth = 0.4) + geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.4, alpha = 0.55) +
      annotate("text", x = 1.5, y = top, label = sci(sig$p_region[i]), parse = TRUE, size = TXT, colour = INK) +
      scale_fill_manual(values = COL_GROUP, guide = "none") + scale_colour_manual(values = COL_GROUP, guide = "none") +
      scale_x_discrete(labels = setNames(sprintf("%s\n(n = %d)", names(COL_GROUP), n_grp[names(COL_GROUP)]), names(COL_GROUP))) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) + labs(x = NULL, y = expression("Adjusted " * beta)) + th + theme(panel.grid.major.x = element_blank())
  }
  DESIGN_B <- "ABC\nDEF\nG##"
  genes <- sub(";.*", "", sig$genes)
  build_b <- function() {
    pn <- Map(function(i) tag(boxed(box_panel(i), sprintf("%s (%d CpGs)", genes[i], sig$n_cpgs[i])), letters[i]), seq_len(nrow(sig))); names(pn) <- LETTERS[seq_len(nrow(sig))]
    wrap_plots(pn, design = DESIGN_B, widths = rep(1, 3), heights = rep(1, 3)) +
      plot_annotation(title = "Combined-model differentially methylated regions: covariate-adjusted region methylation (n = 483, both sexes pooled)", theme = ttl_theme)
  }
  save_figure(build_b, DESIGN_B, "Diff_meth_region_combined_boxplots.png",
              setNames(sprintf("DMR_combined_boxplots_%s_%s", letters[seq_len(nrow(sig))], slug(genes)), LETTERS[seq_len(nrow(sig))]), FALSE)
}
cat("DONE\n")
