#!/usr/bin/env Rscript
# =============================================================================
# 01_dmp_sexstratified.R — sex-stratified differential methylation (RA vs
# Control), fit independently in females and in males, RESTRICTED TO THE
# TRAINING FOLD (~70% of the full smoking-resolved cohort of F n=492, M
# n=197; see 01_DATA_PREPROCESSING Table 2.X.1 for the full-cohort counts
# and Section 2b below for the training-fold restriction and why).
#
# Model: limma moderated t-test on M-values, adjusted for age, smoking
# status, and estimated cell-type composition (02_CELLTYPE_DECONVOLUTION). Test
# statistics are bias/inflation-corrected per model with bacon before BH-FDR.
#
# REFS:
#   Design/lmFit/eBayes/topTable pattern: Maksimovic, Phipson & Oshlack 2016,
#     F1000Research 5:1281.
#   M-values for testing, beta-values for effect size: Du et al. 2010,
#     BMC Bioinformatics 11:587.
#   bacon inflation/bias correction: van Iterson, van Zwet & BIOS Consortium
#     2017, Genome Biology 18:19.
#   Gene annotation: ChAMPdata::probe.features (Morris et al. 2014
#     Bioinformatics 30:428-30; Tian et al. 2017 Bioinformatics 33:3982-4).
# Run after 02_CELLTYPE_DECONVOLUTION/SCRIPT/01_celltype_deconvolution.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(bacon); library(ChAMPdata)
})
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

## This stage's own output folders.
STAGE_DIR <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load ----------------------------------------------------------------
log("loading beta_raw.rds, pheno_celltype.rds, anno450k.rds, gene annotation")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
anno  <- readRDS(F$anno_rds)   # cpg, chr (autosomal only -- XY already dropped in 01_DATA_PREPROCESSING)
stopifnot(identical(colnames(beta), pheno$gsm))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")  # 02_CELLTYPE_DECONVOLUTION output
stopifnot(all(celltypes %in% names(pheno)))

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- data.table(cpg = rownames(pf), gene = pf$gene)
gene_map[gene == "", gene := NA_character_]
gene_map <- gene_map[cpg %in% rownames(beta)]

## ---- 2. drop samples with unresolved smoking status --------------------------
# 2 of 689 samples carry an unresolved smoking-status value (Section 2.X.3 of
# 01_DATA_PREPROCESSING's METHODS), encoded as the literal string "na" (verified by direct
# inspection of pheno_celltype.rds), not an R NA or an empty string. Excluded
# from the modelled dataset rather than given an invented "unknown" factor
# level, since a near-singleton category risks rank deficiency once further
# split by sex; the exclusion count is asserted against 01_DATA_PREPROCESSING's logged
# Results ("two samples") to fail fast if this ever silently changes.
n0 <- nrow(pheno)
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
beta  <- beta[, pheno$gsm]
log(sprintf("dropped %d sample(s) with unresolved smoking status (%d -> %d)", n0 - nrow(pheno), n0, nrow(pheno)))
stopifnot(n0 - nrow(pheno) == 2)

## ---- 2b. restrict to the training fold (leakage fix) -------------------------
# The 70/30 train/internal-test split (02_CELLTYPE_DECONVOLUTION/SCRIPT/02_
# create_traintest_split.R) is applied HERE, before any DMP model is fit, so
# neither the per-sex models below nor the pooled interaction model (Section
# 5b) ever use a test-fold sample's case/control status. This is what makes
# the CpG candidates that eventually reach the diagnostic classifier
# (09_FEATURE_SELECTION, 10_DIAGNOSTIC_CLASSIFICATION) leakage-free -- see
# that split-creation script's header for the full rationale.
n1 <- nrow(pheno)
pheno <- pheno[gsm %in% train_gsms()]
beta  <- beta[, pheno$gsm]
log(sprintf("restricted to training fold: %d -> %d samples", n1, nrow(pheno)))

pheno[, group   := factor(group, levels = c("Control", "RA"))]
pheno[, sex     := factor(sex,   levels = c("F", "M"))]
pheno[, smoking := factor(smoking)]

## ---- 3. cell-type covariate set ----------------------------------------------
# 6 of the 7 estimated fractions (02_CELLTYPE_DECONVOLUTION) are used as covariates;
# the 7th is dropped as an implicit reference category to avoid the
# collinearity inherent in a compositional variable set (Section 2.Y.6),
# chosen programmatically as the largest-mean fraction so the same choice
# applies identically to both sex-stratified models.
ct_means <- sapply(celltypes, function(ct) mean(pheno[[ct]]))
ref_ct   <- names(which.max(ct_means))
adj_ct   <- setdiff(celltypes, ref_ct)
log(sprintf("cell-type covariates: %s used as implicit reference (mean fraction=%.3f); adjusting for: %s",
            ref_ct, ct_means[[ref_ct]], paste(adj_ct, collapse = ", ")))

## ---- 4. beta -> M-values ------------------------------------------------------
# M = log2(beta / (1 - beta)); undefined at exact 0/1, so beta is clipped a
# small epsilon away from the boundary first.
eps <- 1e-6
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
rm(beta_c); gc()

## ---- 5. per-sex limma model + bacon correction --------------------------------
# APPROACH: model.matrix(~ group + age + smoking + <6 of 7 cell fractions>),
# fit independently within each sex stratum; moderated t-test via
# lmFit/eBayes (limma); bacon bias/inflation correction on the resulting
# t-statistics before BH-FDR (van Iterson et al. 2017).
run_stratum <- function(sex_lvl) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  Ms  <- M[, idx]
  Bs  <- beta[, idx]

  design <- model.matrix(as.formula(paste("~ group + age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
  coef_name <- "groupRA"
  stopifnot(coef_name %in% colnames(design))

  fit <- eBayes(lmFit(Ms, design))
  bc  <- bacon(teststatistics = fit$t[, coef_name])
  p_bacon <- as.numeric(bacon::pval(bc, corrected = TRUE))
  lambda  <- as.numeric(bacon::inflation(bc))[1]

  tt <- data.table(
    cpg     = rownames(Ms),
    logFC_M = fit$coefficients[, coef_name],
    dbeta   = rowMeans(Bs[, ph$group == "RA", drop = FALSE]) - rowMeans(Bs[, ph$group == "Control", drop = FALSE]),
    t       = fit$t[, coef_name],
    p_raw   = fit$p.value[, coef_name],
    p_bacon = p_bacon
  )
  tt[, fdr_bacon := p.adjust(p_bacon, method = "BH")]
  setorder(tt, p_bacon)
  log(sprintf("%s stratum: n=%d | bacon inflation lambda=%.3f | FDR<0.05: %d CpGs",
              sex_lvl, length(idx), lambda, sum(tt$fdr_bacon < 0.05)))
  list(tt = tt, lambda = lambda)
}

log("fitting female-stratum model")
res_F <- run_stratum("F")
log("fitting male-stratum model")
res_M <- run_stratum("M")

## ---- 5b. sex x group interaction model (pooled cohort, both sexes) ------------
# A CpG significant in the female-only model but not the male-only model (or
# vice versa) does not by itself demonstrate a sex-differential RA effect --
# with female and male training-fold sizes differing similarly to the
# full-cohort n=491/n=196 (Section 4), the male model may simply lack power
# to detect an effect of the same true magnitude present in both sexes, so
# "significant in one stratum, not the other" can be a sample-size artefact
# rather than biological evidence of sex-differential methylation. This
# model addresses that directly: fit once to the pooled, both-sex,
# training-fold cohort, design ~ group*sex + age + smoking + <the same
# adj_ct fractions used in both stratified models above, since adj_ct
# (Section 3) was already computed once on this same pooled, training-fold-
# restricted `pheno` object before any sex-stratification, so all three
# models in this script share an identical covariate specification and an
# identical, leakage-free sample set). The group:sex coefficient directly
# tests whether the RA-associated methylation change at a CpG differs
# between sexes -- a single, adequately powered test that neither
# individually-underpowered stratified model above can provide on its own.
log(sprintf("fitting sex x group interaction model (pooled training-fold cohort, both sexes, n=%d)", nrow(pheno)))
design_int <- model.matrix(as.formula(paste("~ group * sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
int_coef_name <- "groupRA:sexM"
stopifnot(int_coef_name %in% colnames(design_int))

fit_int <- eBayes(lmFit(M, design_int))
bc_int      <- bacon(teststatistics = fit_int$t[, int_coef_name])
p_bacon_int <- as.numeric(bacon::pval(bc_int, corrected = TRUE))
lambda_int  <- as.numeric(bacon::inflation(bc_int))[1]

tt_int <- data.table(
  cpg     = rownames(M),
  t       = fit_int$t[, int_coef_name],
  p_raw   = fit_int$p.value[, int_coef_name],
  p_bacon = p_bacon_int
)
tt_int[, fdr_bacon := p.adjust(p_bacon, method = "BH")]
setorder(tt_int, p_bacon)
log(sprintf("interaction model: n=%d | bacon inflation lambda=%.3f | FDR<0.05: %d CpGs",
            nrow(pheno), lambda_int, sum(tt_int$fdr_bacon < 0.05)))

## ---- 5c. interaction-significant panel: per-sex Delta-beta + dominant-sex ----
# For each interaction-significant CpG, the per-sex descriptive Delta-beta
# already computed in the two stratified models above (Section 5, not
# re-estimated here) determines which sex the CpG is classified as
# "dominant" for, by comparing |Delta-beta_female| vs |Delta-beta_male|.
# This classification is descriptive only; the CpG's formal significance in
# this panel rests solely on the interaction model's own FDR above.
sig_int <- tt_int[fdr_bacon < 0.05]
sig_int <- merge(sig_int, res_F$tt[, .(cpg, dbeta_female = dbeta)], by = "cpg", all.x = TRUE)
sig_int <- merge(sig_int, res_M$tt[, .(cpg, dbeta_male   = dbeta)], by = "cpg", all.x = TRUE)
sig_int <- merge(sig_int, gene_map, by = "cpg", all.x = TRUE)
sig_int[, dominant_sex      := ifelse(abs(dbeta_female) >= abs(dbeta_male), "F", "M")]
sig_int[, dbeta_dominant    := ifelse(dominant_sex == "F", dbeta_female, dbeta_male)]
sig_int[, direction_dominant := ifelse(dbeta_dominant > 0, "hyper", "hypo")]
setorder(sig_int, p_bacon)
log(sprintf("interaction panel: %d significant CpGs | female-dominant=%d | male-dominant=%d | annotated genes=%d",
            nrow(sig_int), sum(sig_int$dominant_sex == "F"), sum(sig_int$dominant_sex == "M"),
            uniqueN(sig_int$gene, na.rm = TRUE)))
if (nrow(sig_int) > 0) {
  log(sprintf("interaction panel direction by dominant sex: female-dominant hyper=%d/hypo=%d | male-dominant hyper=%d/hypo=%d",
              sum(sig_int$dominant_sex == "F" & sig_int$direction_dominant == "hyper"),
              sum(sig_int$dominant_sex == "F" & sig_int$direction_dominant == "hypo"),
              sum(sig_int$dominant_sex == "M" & sig_int$direction_dominant == "hyper"),
              sum(sig_int$dominant_sex == "M" & sig_int$direction_dominant == "hypo")))
}

volcano_int <- function(sig, full, path) {
  d <- merge(full, gene_map, by = "cpg", all.x = TRUE)
  d <- merge(d, res_F$tt[, .(cpg, dbeta_female = dbeta)], by = "cpg", all.x = TRUE)
  d <- merge(d, res_M$tt[, .(cpg, dbeta_male   = dbeta)], by = "cpg", all.x = TRUE)
  d[, dbeta_dominant := ifelse(abs(dbeta_female) >= abs(dbeta_male), dbeta_female, dbeta_male)]
  png(path, FIG$w, FIG$h, res = FIG$res)
  is_sig <- d$fdr_bacon < 0.05
  plot(d$dbeta_dominant, -log10(d$p_bacon), pch = 16, cex = .4,
       col = ifelse(is_sig, alpha("firebrick", .7), alpha("grey40", .3)),
       xlab = expression(Delta * beta ~ "(dominant sex, RA - Control)"),
       ylab = expression(-log[10] ~ "(bacon-corrected p, interaction term)"))
  if (any(is_sig)) {
    abline(h = -log10(max(d$p_bacon[is_sig])), lty = 2, col = "grey50")
    has_gene <- is_sig & !is.na(d$gene) & d$gene != ""
    text(d$dbeta_dominant[has_gene], -log10(d$p_bacon[has_gene]), labels = d$gene[has_gene], cex = .6, pos = 3)
  }
  legend("topright", c("FDR<0.05", "not significant"), col = c("firebrick", "grey40"), pch = 16, bty = "n", cex = .8)
  dev.off()
}
volcano_int(sig_int, tt_int, file.path(DIR$fig, "volcano_interaction.png"))

## ---- 6. sex-specific gene panels ------------------------------------------------
# Each stratum's own bacon-corrected, genome-wide FDR<0.05 CpGs, mapped to
# their annotated gene, form that sex's panel directly.
build_panel <- function(tt, tag) {
  sig <- tt[fdr_bacon < 0.05]
  sig <- merge(sig, gene_map, by = "cpg", all.x = TRUE)
  sig[, direction := ifelse(dbeta > 0, "hyper", "hypo")]
  setorder(sig, p_bacon)
  log(sprintf("%s panel: %d significant CpGs (%d annotated genes)",
              tag, nrow(sig), uniqueN(sig$gene, na.rm = TRUE)))
  sig
}
panel_F <- build_panel(res_F$tt, "female")
panel_M <- build_panel(res_M$tt, "male")

## ---- 7. figures ------------------------------------------------------------
# Fixed canvas (FIG, config.R), no in-plot titles, per project convention
# (Section 2.X.5). Volcano plots label the gene symbol of every significant,
# gene-annotated CpG directly on the figure.
volcano <- function(tt, path) {
  d <- merge(tt, gene_map, by = "cpg", all.x = TRUE)
  png(path, FIG$w, FIG$h, res = FIG$res)
  sig <- d$fdr_bacon < 0.05
  plot(d$dbeta, -log10(d$p_bacon), pch = 16, cex = .4,
       col = ifelse(sig, alpha("firebrick", .7), alpha("grey40", .3)),
       xlab = expression(Delta * beta ~ "(RA - Control)"),
       ylab = expression(-log[10] ~ "(bacon-corrected p)"))
  if (any(sig)) {
    abline(h = -log10(max(d$p_bacon[sig])), lty = 2, col = "grey50")
    has_gene <- sig & !is.na(d$gene) & d$gene != ""
    text(d$dbeta[has_gene], -log10(d$p_bacon[has_gene]), labels = d$gene[has_gene], cex = .6, pos = 3)
  }
  legend("topright", c("FDR<0.05", "not significant"), col = c("firebrick", "grey40"), pch = 16, bty = "n", cex = .8)
  dev.off()
}
volcano(res_F$tt, file.path(DIR$fig, "volcano_female.png"))
volcano(res_M$tt, file.path(DIR$fig, "volcano_male.png"))

qq_lambda <- function(tt, lambda, path) {
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mfrow = c(1, 2))
  n <- nrow(tt); expct <- -log10(ppoints(n))
  obs_raw <- -log10(sort(tt$p_raw))
  plot(expct, obs_raw, pch = 16, cex = .3, col = alpha("steelblue", .5),
       xlab = expression(-log[10] ~ "expected"), ylab = expression(-log[10] ~ "observed (raw)"))
  abline(0, 1, col = "firebrick")
  obs_bacon <- -log10(sort(tt$p_bacon))
  plot(expct, obs_bacon, pch = 16, cex = .3, col = alpha("steelblue", .5),
       xlab = expression(-log[10] ~ "expected"), ylab = expression(-log[10] ~ "observed (bacon-corrected)"))
  abline(0, 1, col = "firebrick")
  mtext(sprintf("lambda (raw inflation estimate) = %.3f", lambda), side = 3, line = -1.5, outer = TRUE, cex = .8)
  dev.off()
}
qq_lambda(res_F$tt, res_F$lambda, file.path(DIR$fig, "qq_female.png"))
qq_lambda(res_M$tt, res_M$lambda, file.path(DIR$fig, "qq_male.png"))

manhattan <- function(tt, path) {
  mh <- merge(tt, anno, by = "cpg")
  mh[, chr_num := suppressWarnings(as.integer(gsub("chr", "", chr)))]
  mh <- mh[!is.na(chr_num)]
  setorder(mh, chr_num)
  mh[, idx := .I]
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mar = c(6, 4, 1, 1) + 0.1)
  cols <- ifelse(mh$chr_num %% 2 == 0, "steelblue", "grey40")
  plot(mh$idx, -log10(mh$p_bacon), pch = 16, cex = .3, col = alpha(cols, .5),
       xlab = "", ylab = expression(-log[10] ~ "(bacon-corrected p)"), xaxt = "n")
  ax <- mh[, .(mid = mean(idx)), by = chr_num]
  # las=2 (vertical labels): 22 autosome labels at horizontal orientation
  # overlap/obscure each other at readable size; vertical avoids this.
  axis(1, at = ax$mid, labels = ax$chr_num, cex.axis = .75, las = 2)
  mtext("Chromosome (autosomes)", side = 1, line = 4.5)
  abline(h = -log10(0.05 / nrow(mh)), lty = 2, col = "firebrick")
  dev.off()
}
manhattan(res_F$tt, file.path(DIR$fig, "manhattan_female.png"))
manhattan(res_M$tt, file.path(DIR$fig, "manhattan_male.png"))
qq_lambda(tt_int, lambda_int, file.path(DIR$fig, "qq_interaction.png"))

## ---- 8. save ------------------------------------------------------------------
log("saving")
fwrite(res_F$tt, file.path(DIR$tab, "dmp_female_full.csv"))
fwrite(res_M$tt, file.path(DIR$tab, "dmp_male_full.csv"))
fwrite(panel_F,  file.path(DIR$tab, "gene_panel_female.csv"))
fwrite(panel_M,  file.path(DIR$tab, "gene_panel_male.csv"))
fwrite(tt_int,   file.path(DIR$tab, "interaction_dmp_full.csv"))
fwrite(sig_int,  file.path(DIR$tab, "gene_panel_interaction.csv"))
saveRDS(list(female = res_F$tt, male = res_M$tt, interaction = tt_int), F$dmp_rds)
log(sprintf("DONE. female panel: %d CpGs | male panel: %d CpGs | interaction panel: %d CpGs (F-dominant=%d, M-dominant=%d)",
            nrow(panel_F), nrow(panel_M), nrow(sig_int), sum(sig_int$dominant_sex == "F"), sum(sig_int$dominant_sex == "M")))
