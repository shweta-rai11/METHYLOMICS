#!/usr/bin/env Rscript
# =============================================================================
# 02c_plot_qc_beta_density.R -- thesis figure: genome-wide beta-value density
# per sample (GSE42861, all 689 arrays), group means, and PCA-flagged outliers.
# Input : data/processed/qc_beta_density_curves.rds (02b_compute_qc_beta_density.R)
#         data/processed/pheno.rds                   (02_load_qc.R)
# Output: 01_DATA_PREPROCESSING/FIGURE/qc_beta_density.{png,pdf}
#
# Design: every sample is drawn as a thin translucent curve coloured by
# disease group (Okabe-Ito blue/orange, the same pair used for Control/RA in
# 04_DIFFERENTIAL_METHYLATION_SVA figures); the two group-mean curves are
# bold; the three PCA-flagged outliers are dashed black and the one that
# deviates genome-wide (GSM1052210) is labelled directly on the plot.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2) })
STAGE_DIR <- file.path(ROOT, "01_DATA_PREPROCESSING")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)

# when sourced from 02_load_qc.R the in-memory QC'd pheno (outlier flag already
# merged) is used; run standalone, it is read from pheno.rds
if (!exists("pheno", inherits = TRUE)) pheno <- readRDS(F$pheno_rds)
pheno <- as.data.table(pheno)
dd    <- readRDS(F$qc_density_rds)
stopifnot(identical(colnames(dd$dens), pheno$gsm))

grp_col <- c(Control = "#0072B2", RA = "#D55E00")
n_grp   <- pheno[, .N, by = group]; n_grp <- setNames(n_grp$N, n_grp$group)

## ---- long table of per-sample curves ---------------------------------------
long <- data.table(beta = rep(dd$grid, times = ncol(dd$dens)),
                   dens = as.vector(dd$dens),
                   gsm  = rep(colnames(dd$dens), each = length(dd$grid)))
long <- merge(long, pheno[, .(gsm, group, outlier)], by = "gsm")
long[, series := ifelse(group == "RA", "RA sample", "Control sample")]
# draw controls first, RA on top, outliers last so dashed curves stay visible
long[, draw_order := fifelse(outlier, 3L, fifelse(group == "RA", 2L, 1L))]
setorder(long, draw_order, gsm, beta)

mean_dt <- long[outlier == FALSE, .(dens = mean(dens)), by = .(group, beta)]
mean_dt[, series := ifelse(group == "RA", "RA mean", "Control mean")]
out_dt  <- long[outlier == TRUE][, series := "PCA outlier"]

## ---- legend keys: one colour scale, per-key linetype/width overrides --------
key_lv  <- c(sprintf("Control sample (n = %d)", n_grp["Control"]),
             sprintf("RA sample (n = %d)",      n_grp["RA"]),
             "Control mean", "RA mean",
             sprintf("PCA outlier (n = %d)", sum(pheno$outlier)))
relabel <- function(x) key_lv[match(x, c("Control sample","RA sample","Control mean","RA mean","PCA outlier"))]
long[,    series := factor(relabel(series), key_lv)]
mean_dt[, series := factor(relabel(series), key_lv)]
out_dt[,  series := factor(relabel(series), key_lv)]
key_col <- setNames(c(grp_col["Control"], grp_col["RA"], grp_col["Control"], grp_col["RA"], "black"), key_lv)

## ---- direct labels ---------------------------------------------------------
# label the genome-wide deviating outlier at the point where it departs most
# from the cohort mean in the intermediate-methylation range (0.3-0.7)
cohort_mean <- long[outlier == FALSE, .(dens = mean(dens)), by = beta]
lab_pts <- rbindlist(lapply(split(out_dt, out_dt$gsm), function(o) {
  o <- merge(o, cohort_mean[, .(beta, ref = dens)], by = "beta")
  o <- o[beta > 0.3 & beta < 0.7][which.max(dens - ref)]
  o[, .(gsm, beta, dens, dev = dens - ref)]
}))
lab_pts <- lab_pts[dev > 0.1]   # only outliers that visibly depart from the cohort
# peak annotations from the RA mean curve
pk <- mean_dt[group == "RA"]
pk_un <- pk[beta < 0.5][which.max(dens)]; pk_me <- pk[beta > 0.5][which.max(dens)]
y_top <- max(long$dens) * 1.06

## ---- plot --------------------------------------------------------------------
p <- ggplot() +
  geom_line(data = long, aes(beta, dens, group = gsm, colour = series),
            linewidth = 0.25, alpha = 0.10) +
  geom_line(data = mean_dt, aes(beta, dens, group = group, colour = series), linewidth = 1.6) +
  geom_line(data = out_dt, aes(beta, dens, group = gsm, colour = series),
            linetype = "22", linewidth = 0.8) +
  annotate("text", x = pk_un$beta, y = y_top, label = "unmethylated peak",
           colour = "grey35", size = 5.2, vjust = 0, hjust = 0.35) +
  annotate("text", x = pk_me$beta, y = y_top, label = "methylated peak",
           colour = "grey35", size = 5.2, vjust = 0, hjust = 0.6) +
  scale_colour_manual(values = key_col, breaks = key_lv, name = NULL) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE,
           override.aes = list(alpha = c(0.55, 0.55, 1, 1, 1),
                               linewidth = c(0.8, 0.8, 1.6, 1.6, 0.8),
                               linetype = c("solid","solid","solid","solid","22")))) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), expand = expansion(mult = 0.01)) +
  scale_y_continuous(breaks = seq(0, 4, 1), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, y_top * 1.08)) +
  labs(x = expression(paste(beta, "-value")), y = "Density") +
  theme_bw(base_size = 22) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.4),
        panel.border = element_rect(colour = "grey40", linewidth = 0.6),
        axis.ticks = element_line(colour = "grey40"),
        legend.position = "top", legend.justification = "left",
        legend.key.width = grid::unit(2.2, "lines"),
        legend.text = element_text(size = 17),
        legend.margin = margin(0, 0, 4, 0),
        plot.margin = margin(10, 24, 10, 10))
if (nrow(lab_pts)) {
  lab_pts[, `:=`(xl = beta - 0.02, yl = dens + 0.55)]
  p <- p +
    geom_segment(data = lab_pts, aes(x = xl, y = yl - 0.08, xend = beta, yend = dens + 0.03),
                 colour = "black", linewidth = 0.5) +
    geom_label(data = lab_pts, aes(xl, yl, label = gsm), colour = "black", fill = "white",
               label.size = 0, size = 5.6, hjust = 0.5, vjust = 0)
}

ggsave(file.path(DIR$fig, "qc_beta_density.png"), p,
       width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
ggsave(file.path(DIR$fig, "qc_beta_density.pdf"), p,
       width = FIG$w / FIG$res, height = FIG$h / FIG$res, device = cairo_pdf)
cat("written", file.path(DIR$fig, "qc_beta_density.{png,pdf}"), "\n")
print(lab_pts)
