#!/usr/bin/env Rscript
# =============================================================================
# 03_dmrff_sexstratified.R -- sex-stratified differentially methylated REGION
# (DMR) analysis with valid region-level inference, run independently in
# females and in males, using dmrff (Suderman et al. 2018) on the
# surrogate-variable-adjusted, bacon-corrected per-CpG statistics from
# 04_DIFFERENTIAL_METHYLATION_SVA.
#
# Why this script exists alongside 01_dmr_sexstratified.R: 01's region-level
# significance call is not a calibrated test, for three reasons.
#   1. It hand-builds a DMRcate CpGannotated object with is.sig = nominal
#      p<0.05. dmrcate() turns the COUNT of is.sig CpGs into its smoothed-FDR
#      cutoff (pcutoff <- sort(fdr)[nsig]), so ~26,000 (female) / ~25,000 (male)
#      nominal seeds put the cutoff at the top ~6% of the smoothed statistic
#      (male cutoff = smoothed FDR 0.071) and ~3,700 regions are carved out per sex.
#   2. Significance is then read from DMRcate's Stouffer column, which combines
#      the regions' per-CpG p-values as if neighbouring CpGs were independent.
#      Re-testing 01's own regions with a statistic that uses the observed CpG
#      correlation (section 5b) leaves about half of its "significant" regions
#      above even nominal p = 0.05.
#   3. BH is applied across the ~3,700 selected regions only, so nothing is paid
#      for having searched 412,492 CpGs to find them. On label-shuffled data
#      (04_dmr_null_calibration.R) 01 reports significant regions in every
#      shuffle; DMRcate's Stouffer / Fisher / HMFDR columns are ranking aids, and
#      its DMR definition is the smoothed FDR seeded from FDR-significant CpGs.
# (01 also BH-adjusts Stouffer a second time: DMRcate 3.x already returns it
# BH-adjusted.) None of this says RA has no regional signal in these strata: the
# nominal seed rate is above 5% in both and many of 01's regions keep a small p
# on re-test. It says 01's count is not a count of individually supportable DMRs.
#
# dmrff instead (i) forms candidate regions from nominal p<0.05 CpGs with the
# same direction of effect within 500 bp, (ii) tests each region, and every
# sub-region, with an inverse-variance-weighted fixed-effects statistic whose
# variance includes the observed correlation between the region's CpGs, and
# (iii) Bonferroni-adjusts over ALL tests performed (every CpG on the array
# plus every sub-region examined). Candidate selection is therefore paid for
# in the multiple-testing burden rather than ignored.
#
# Two significance tiers are reported, both over that same full test count m:
#   Bonferroni p < 0.05  dmrff's own standard (family-wise error).
#   BH q < 0.05          the FDR standard used for single CpGs in 04, computed
#                        as p.adjust(p, "BH", n = m). Only candidate regions
#                        have a reported p; every unreported test can only push
#                        a region's rank up, so ranking among the reported
#                        tests alone gives a q that is never too small.
# 04_dmr_null_calibration.R checks both tiers on label-shuffled data.
#
# Inputs to dmrff, per stratum:
#   estimate, se  bacon-corrected effect and standard error on the M-value
#                 scale. 04 ran bacon on the moderated t, which is the linear
#                 map z = (t - bias) / inflation; bias and inflation are
#                 recovered exactly from the saved (t, p_bacon) pairs and
#                 applied as estimate = logFC - bias * se_raw,
#                 se = inflation * se_raw, so estimate / se reproduces 04's
#                 bacon-corrected statistic CpG for CpG.
#   p.value       04's p_bacon, unchanged.
#   methylation   residuals of the M-values from the stratum's FULL model
#                 (group + age + smoking + cell types + surrogate variables).
#                 For a common design matrix the correlation between two CpGs'
#                 coefficient estimates equals the correlation of their model
#                 residuals, so this is the correlation dmrff's variance needs.
#
# 04 does not save its surrogate variables, so they are re-estimated here with
# n.sv fixed to the number 04 recorded (irw-SVA is deterministic given n.sv),
# and the refitted moderated t is required to match 04's saved t before
# anything else runs.
#
# Sensitivity analysis: DMRcate run as its authors intend, seeding regions
# from genome-wide FDR<0.05 CpGs only (dmrcate() defines a DMR by the smoothed
# FDR; no second test is layered on top).
#
# Writes new files only (TABLE/dmrff_*, FIGURE/dmrff_*); nothing produced by
# 01/02 is overwritten, because 06, 07, 10 and 11 read those files.
#
# REFS:
#   dmrff: Suderman M, et al. 2018, bioRxiv 508556.
#   bacon-corrected effect sizes / standard errors: van Iterson, van Zwet &
#     BIOS Consortium 2017, Genome Biology 18:19.
#   DMRcate: Peters et al. 2015, Epigenetics & Chromatin 8:6.
# Run after 04_DIFFERENTIAL_METHYLATION_SVA/SCRIPT/01_dmp_sva_sexstratified.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(sva); library(matrixStats)
  library(dmrff); library(DMRcate); library(ChAMPdata); library(GenomicRanges)
})
set.seed(PARAM$seed)
# named logmsg, not log: a script-level log() shadows base::log() in anything sourced later
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
options(mc.cores = min(4, PARAM$cores))   # dmrff tests regions with parallel::mclapply

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

MAXGAP   <- 500    # bp between consecutive candidate CpGs (dmrff default)
P_CUTOFF <- 0.05   # nominal p for candidate CpGs (dmrff default)
ALPHA    <- 0.05   # applied to both tiers: Bonferroni-adjusted p, and BH q over all tests

## ---- 1. load; same sample filters as 04 ---------------------------------------
logmsg("loading beta_raw.rds, pheno_celltype.rds, 04's per-CpG statistics, probe positions")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
dmp   <- readRDS(F$dmp_sva_rds)
stopifnot(identical(colnames(beta), pheno$gsm))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
pheno <- pheno[gsm %in% train_gsms()]          # training fold only (leakage fix, as 03/04)
beta  <- beta[, pheno$gsm]
pheno[, group   := factor(group, levels = c("Control", "RA"))]
pheno[, smoking := factor(smoking)]
logmsg(sprintf("training-fold samples: %d female, %d male", sum(pheno$sex == "F"), sum(pheno$sex == "M")))

# reference cell type chosen over both sexes together, exactly as 04 does
ct_means <- sapply(celltypes, function(ct) mean(pheno[[ct]]))
adj_ct   <- setdiff(celltypes, names(which.max(ct_means)))

data("probe.features", package = "ChAMPdata", envir = environment())
pf  <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO, gene = as.character(pf$gene))
pos <- pos[cpg %in% rownames(beta) & !is.na(pos)]

## ---- 2. per-stratum: rebuild 04's model, verify, residualise, run dmrff --------
run_stratum <- function(sex_lvl, tt, n_sv) {
  tag <- if (sex_lvl == "F") "female" else "male"
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  Ms  <- pmin(pmax(beta[, idx], 1e-6), 1 - 1e-6)
  Ms  <- log2(Ms / (1 - Ms))
  gc()

  mod  <- model.matrix(as.formula(paste("~ group + age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
  mod0 <- model.matrix(as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
  topv <- order(matrixStats::rowVars(Ms), decreasing = TRUE)[1:20000]
  logmsg(sprintf("%s: re-estimating 04's %d surrogate variables (irw, n.sv fixed)", tag, n_sv))
  sv <- sva::sva(Ms[topv, ], mod = mod, mod0 = mod0, n.sv = n_sv, method = "irw", B = 5)$sv
  colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
  design <- cbind(mod, sv)

  fit <- lmFit(Ms, design)
  eb  <- eBayes(fit)
  # the refit must BE 04's model, otherwise p_bacon below belongs to a different fit
  t_new <- eb$t[tt$cpg, "groupRA"]
  dmax  <- max(abs(t_new - tt$t))
  logmsg(sprintf("%s: refit vs 04 saved moderated t: max |diff| = %.2e, cor = %.10f", tag, dmax, cor(t_new, tt$t)))
  stopifnot(dmax < 1e-6)

  # residuals from the FULL model (see header)
  res <- Ms - fit$coefficients %*% t(design)
  rm(Ms, fit, eb); gc()

  # bacon's correction of a test statistic is linear: z = (t - bias) / inflation.
  # Recover it from 04's saved (t, p_bacon); |t|>3 keeps the sign of z unambiguous.
  z_abs <- qnorm(tt$p_bacon / 2, lower.tail = FALSE)
  far   <- abs(tt$t) > 3 & is.finite(z_abs)
  lin   <- lm(I(sign(tt$t[far]) * z_abs[far]) ~ tt$t[far])
  infl  <- 1 / unname(coef(lin)[2]); bias <- -unname(coef(lin)[1]) * infl
  logmsg(sprintf("%s: bacon map recovered: bias = %.4f, inflation = %.4f (max residual %.1e)",
                 tag, bias, infl, max(abs(residuals(lin)))))
  stopifnot(max(abs(residuals(lin))) < 1e-6)

  d <- merge(tt, pos, by = "cpg")
  d[, se_raw := logFC_M / t]
  d[, `:=`(estimate = logFC_M - bias * se_raw, se = infl * se_raw)]
  stopifnot(max(abs(2 * pnorm(-abs(d$estimate / d$se)) - d$p_bacon) / pmax(d$p_bacon, 1e-300)) < 1e-4)
  d <- d[base::order(d$chr, d$pos)]   # dmrff's own ordering; keeps its start.idx/end.idx valid as row numbers of d

  logmsg(sprintf("%s: dmrff on %d CpGs (maxgap=%d, p.cutoff=%.2f)", tag, nrow(d), MAXGAP, P_CUTOFF))
  res <- res[d$cpg, , drop = FALSE]; gc()
  out <- dmrff(estimate = d$estimate, se = d$se, p.value = d$p_bacon,
               methylation = res, chr = d$chr, pos = d$pos,
               maxgap = MAXGAP, p.cutoff = P_CUTOFF, verbose = FALSE)

  # 5b (needs the residual matrix, so done here): re-test 01's OWN regions with
  # the correlation-aware statistic. Same regions, same CpGs, same per-CpG
  # statistics; the only change is that neighbouring CpGs are no longer treated
  # as independent. Still generous to 01, because the regions were chosen for
  # being extreme and that selection is not corrected for here. One caveat in
  # the other direction: this statistic tests a shared direction of effect, so a
  # DMRcate region whose CpGs differ in opposite directions scores low on it.
  retest <- NULL
  f01 <- file.path(DIR$tab, sprintf("dmr_%s_full.csv", tag))
  if (file.exists(f01)) {
    r01 <- fread(f01)
    retest <- as.data.table(dmrff.stats(data.frame(chr = as.character(r01$seqnames), start = r01$start, end = r01$end),
                                        estimate = d$estimate, se = d$se, methylation = res,
                                        chr = d$chr, pos = d$pos, verbose = FALSE))
    retest <- cbind(retest[, .(chr, start, end, n_cpgs = n, z, p_dmrff = p.value)],
                    r01[, .(stouffer_01 = Stouffer, dmr_fdr_01 = dmr_fdr, meandiff, overlapping.genes)])
    retest[, `:=`(p_dmrff_bonferroni = pmin(1, p_dmrff * .N), q_dmrff = p.adjust(p_dmrff, "BH"))]
    s01 <- retest[dmr_fdr_01 < 0.05]
    logmsg(sprintf("%s: 01 called %d of %d regions significant; re-tested allowing for CpG correlation, of those %d: %d have p<0.05, %d pass BH q<0.05 across 01's regions, %d pass Bonferroni across 01's regions",
                   tag, nrow(s01), nrow(retest), nrow(s01), sum(s01$p_dmrff < 0.05), sum(s01$q_dmrff < 0.05), sum(s01$p_dmrff_bonferroni < 0.05)))
  }
  rm(res); gc()
  out <- as.data.table(out)
  stopifnot(all(c("start.idx", "end.idx") %in% names(out)), identical(d$pos[out$start.idx], out$start))

  # annotate each region from its constituent CpGs (d is in dmrff's chr/pos order)
  ann <- out[, {
    k <- start.idx:end.idx
    g <- unique(unlist(strsplit(d$gene[k], ";"))); g <- g[!is.na(g) & g != ""]
    .(cpgs = paste(d$cpg[k], collapse = ";"),
      genes = paste(g, collapse = ";"),
      mean_dbeta = mean(d$dbeta[k]),
      max_dbeta = d$dbeta[k][which.max(abs(d$dbeta[k]))],
      min_cpg_p = min(d$p_bacon[k]),
      min_cpg_fdr = min(d$fdr_bacon[k]),
      n_cpg_nominal = sum(d$p_bacon[k] < P_CUTOFF))
  }, by = seq_len(nrow(out))]
  out <- cbind(out, ann[, -"seq_len"])
  out[, sex := sex_lvl]
  out[, q_bh_alltests := p.adjust(p.value, method = "BH", n = number.tests[1])]
  # direction is read from the covariate-adjusted model (estimate); mean_dbeta is the raw,
  # unadjusted RA - Control difference in group means and can disagree with it
  out[, raw_dbeta_same_sign := sign(mean_dbeta) == sign(estimate)]
  setnames(out, c("n", "estimate", "se", "p.value", "p.adjust"),
           c("n_cpgs", "estimate_M", "se_M", "p_region", "p_bonferroni"))
  out[, c("start.idx", "end.idx", "start.orig", "end.orig", "B", "S") := NULL]
  setorder(out, p_region)
  list(regions = out, cpg = d, retest = retest)
}

res_F <- run_stratum("F", dmp$female, dmp$n_sv_female)
res_M <- run_stratum("M", dmp$male,   dmp$n_sv_male)
rm(beta); gc()

## ---- 3. DMR call ----------------------------------------------------------------
# dmrff also returns single CpGs (n_cpgs = 1); a REGION needs at least two.
call_dmrs <- function(x) {
  x <- x[n_cpgs >= 2 & q_bh_alltests < ALPHA]
  x[, tier := ifelse(p_bonferroni < ALPHA, "bonferroni", "fdr")]
  x
}
sig_F <- call_dmrs(res_F$regions)
sig_M <- call_dmrs(res_M$regions)
for (s in list(list("female", res_F$regions, sig_F), list("male", res_M$regions, sig_M)))
  logmsg(sprintf("%s: %d candidate regions (>=2 CpGs), %d tests corrected for, %d DMRs at BH q<%.2f, of which %d at Bonferroni p<%.2f (%d hyper, %d hypo in RA)",
                 s[[1]], sum(s[[2]]$n_cpgs >= 2), s[[2]]$number.tests[1], nrow(s[[3]]), ALPHA,
                 sum(s[[3]]$tier == "bonferroni"), ALPHA, sum(s[[3]]$estimate_M > 0), sum(s[[3]]$estimate_M < 0)))

## ---- 4. cross-sex comparison ------------------------------------------------------
# For each sex's DMRs: is there an overlapping DMR in the other sex, and what does
# the other sex's per-CpG model say about the same CpGs (mean Delta-beta, direction)?
to_gr <- function(x) GRanges(x$chr, IRanges(x$start, x$end))
cross <- function(sig, other_sig, other_cpg) {
  if (nrow(sig) == 0) return(sig)
  ov <- if (nrow(other_sig) > 0) countOverlaps(to_gr(sig), to_gr(other_sig)) > 0 else rep(FALSE, nrow(sig))
  oc <- setkey(copy(other_cpg), cpg)
  ot <- t(sapply(strsplit(sig$cpgs, ";"), function(k) c(mean(oc[k, dbeta]), min(oc[k, p_bacon]))))
  sig[, `:=`(dmr_in_other_sex = ov, other_sex_mean_dbeta = ot[, 1], other_sex_min_cpg_p = ot[, 2])]
  sig[, same_direction_other_sex := sign(other_sex_mean_dbeta) == sign(mean_dbeta)]
  sig
}
sig_F <- cross(sig_F, sig_M, res_M$cpg)
sig_M <- cross(sig_M, sig_F, res_F$cpg)
logmsg(sprintf("cross-sex: %d of %d female DMRs overlap a male DMR; %d of %d male DMRs overlap a female DMR",
               sum(sig_F$dmr_in_other_sex), nrow(sig_F), sum(sig_M$dmr_in_other_sex), nrow(sig_M)))

## ---- 5. sensitivity: DMRcate seeded from genome-wide FDR<0.05 CpGs ----------------
dmrcate_asdesigned <- function(d, tag) {
  n_seed <- sum(d$fdr_bacon < 0.05)
  if (n_seed == 0) {
    logmsg(sprintf("%s: DMRcate (FDR<0.05 seeds): 0 seed CpGs, so 0 DMRs by construction", tag))
    return(data.table())
  }
  gr <- GRanges(d$chr, IRanges(d$pos, d$pos), stat = d$estimate / d$se, rawpval = d$p_bacon,
                diff = d$dbeta, ind.fdr = d$fdr_bacon, is.sig = d$fdr_bacon < 0.05)
  names(gr) <- d$cpg
  r <- tryCatch(suppressMessages(dmrcate(new("CpGannotated", ranges = gr), lambda = 1000, C = 2)), error = function(e) NULL)
  if (is.null(r)) { logmsg(sprintf("%s: DMRcate (FDR<0.05 seeds): no regions", tag)); return(data.table()) }
  co <- tstrsplit(r@coord, "[:-]")
  out <- data.table(chr = co[[1]], start = as.integer(co[[2]]), end = as.integer(co[[3]]), n_cpgs = r@no.cpgs,
                    min_smoothed_fdr = r@min_smoothed_fdr, meandiff = r@meandiff, maxdiff = r@maxdiff)
  logmsg(sprintf("%s: DMRcate (FDR<0.05 seeds, %d seed CpGs): %d DMRs", tag, n_seed, nrow(out)))
  out
}
dc_F <- dmrcate_asdesigned(res_F$cpg, "female")
dc_M <- dmrcate_asdesigned(res_M$cpg, "male")
if (nrow(dc_F) > 0 && nrow(sig_F) > 0) {
  dc_F[, in_dmrff := countOverlaps(to_gr(dc_F), to_gr(sig_F)) > 0]
  logmsg(sprintf("female: %d of %d DMRcate regions overlap a dmrff DMR", sum(dc_F$in_dmrff), nrow(dc_F)))
}

## ---- 6. save -------------------------------------------------------------------------
summ <- rbindlist(lapply(list(list("F", res_F, sig_F, dc_F), list("M", res_M, sig_M, dc_M)), function(s) data.table(
  sex = s[[1]], n_cpgs_tested = nrow(s[[2]]$cpg),
  n_cpgs_nominal = sum(s[[2]]$cpg$p_bacon < P_CUTOFF),
  n_candidate_regions = sum(s[[2]]$regions$n_cpgs >= 2),
  n_tests_bonferroni = s[[2]]$regions$number.tests[1],
  n_dmr = nrow(s[[3]]), n_dmr_bonferroni = sum(s[[3]]$tier == "bonferroni"), n_dmr_hyper = sum(s[[3]]$estimate_M > 0), n_dmr_hypo = sum(s[[3]]$estimate_M < 0),
  n_dmr_cpgs = if (nrow(s[[3]])) sum(s[[3]]$n_cpgs) else 0L,
  n_dmr_overlapping_other_sex = if (nrow(s[[3]])) sum(s[[3]]$dmr_in_other_sex) else 0L,
  n_dmrcate_fdr_seeded = nrow(s[[4]]))))
print(summ)

fwrite(res_F$regions[n_cpgs >= 2], file.path(DIR$tab, "dmrff_female_full.csv"))
fwrite(res_M$regions[n_cpgs >= 2], file.path(DIR$tab, "dmrff_male_full.csv"))
fwrite(sig_F, file.path(DIR$tab, "dmrff_female_significant.csv"))
fwrite(sig_M, file.path(DIR$tab, "dmrff_male_significant.csv"))
fwrite(dc_F,  file.path(DIR$tab, "dmrcate_fdrseeded_female.csv"))
fwrite(dc_M,  file.path(DIR$tab, "dmrcate_fdrseeded_male.csv"))
fwrite(summ,  file.path(DIR$tab, "dmrff_summary.csv"))
if (!is.null(res_F$retest)) fwrite(res_F$retest, file.path(DIR$tab, "dmr01_regions_retested_female.csv"))
if (!is.null(res_M$retest)) fwrite(res_M$retest, file.path(DIR$tab, "dmr01_regions_retested_male.csv"))
saveRDS(list(female = res_F$regions, male = res_M$regions, sig_female = sig_F, sig_male = sig_M,
             params = list(maxgap = MAXGAP, p.cutoff = P_CUTOFF, alpha = ALPHA)),
        file.path(DIR$proc, "dmrff_sexstratified.rds"))
logmsg("DONE.")
