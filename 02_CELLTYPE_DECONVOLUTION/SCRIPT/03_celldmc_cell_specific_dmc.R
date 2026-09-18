#!/usr/bin/env Rscript
# =============================================================================
# 03_celldmc_cell_specific_dmc.R -- cell-type-specific differential
# methylation (CellDMC, Zheng et al. 2018, part of the already-installed
# EpiDISH package used for deconvolution itself, 01_celltype_deconvolution.R)
# on GSE42861, run separately per sex, training fold only.
#
# WHY: the diagnostic-classification stage (10_DIAGNOSTIC_CLASSIFICATION/
# SCRIPT/11_, 42_) found that estimated blood cell-type composition alone
# discriminates RA better than any CpG panel built in this chapter, and that
# residualising a panel on composition collapses its hold-out AUC toward
# chance. That analysis asks "how much of the panel's apparent signal is a
# composition proxy" by REMOVING composition from an already-selected
# panel. CellDMC asks the complementary, more direct question at the
# discovery stage: for EVERY CpG genome-wide, does its RA-methylation
# association differ WITHIN a given estimated cell type, after explicitly
# modelling a per-cell-type methylation x disease interaction (rather than
# adjusting a bulk association for composition as a covariate, which is
# what every earlier stage in this chapter does). A significant CellDMC hit
# is evidence of real cell-type-intrinsic disease methylation, structurally
# immune to the composition-proxy explanation.
#
# METHOD (Zheng SC et al., Genome Biology 2018): weighted least squares of
# methylation on cell-type fraction x disease-status interaction terms,
# one coefficient per estimated cell type, with the SAME EpiDISH RPC
# fractions already computed in 01_celltype_deconvolution.R
# (data/processed/pheno_celltype.rds) as the basis -- no new deconvolution
# is run, this is a different STATISTICAL MODEL applied to the same
# fractions and the same genome-wide beta matrix (data/processed/
# beta_raw.rds) already used throughout this chapter.
#
# LEAKAGE DISCIPLINE: restricted to each sex's TRAINING fold only
# (traintest_split_{sex}.rds), consistent with every other discovery-stage
# script in this chapter (03_DIFFERENTIAL_METHYLATION onward) -- this is a
# new candidate-generating analysis, not a validation of an existing panel,
# so it is bound by the same leakage rule.
#
# Run after 01_celltype_deconvolution.R and 02_create_traintest_split.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(EpiDISH) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION")
DIR$tab <- file.path(STAGE_DIR, "TABLE"); DIR$fig <- file.path(STAGE_DIR, "FIGURE")
# Eosino excluded: >=97.8% of samples in both sexes' training folds have an
# EpiDISH-estimated eosinophil fraction of exactly 0 (confirmed directly:
# 177/178 female RA, 166/167 female Control, 68/71 male RA, 67/67 male
# Control -- every male Control sample), which makes the CellDMC design
# matrix (cell-type main effects + cell-type x disease interactions)
# computationally singular ("not full ranked" error, reproduced before
# writing this exclusion). The other six cell types carry the estimable
# signal; Eosino was already a near-degenerate covariate everywhere else
# in this chapter (Section 2.CC/3.4.2's own text notes it is "occasionally
# up to 0.27" but otherwise ~0).
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro")

beta <- readRDS(F$beta_rds)
pheno_ct <- as.data.table(readRDS(F$pheno_celltype_rds))
keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno_ct <- pheno_ct[keep_smoke]
pheno_ct[, group := factor(group, levels = c("Control", "RA"))]

run_sex <- function(SEX_LVL, SEX_LABEL, split_file) {
  log(sprintf("=== %s ===", SEX_LABEL))
  ph <- droplevels(pheno_ct[sex == SEX_LVL])
  split_dt <- readRDS(split_file)
  ph <- droplevels(ph[split_dt[fold == "train"], on = "gsm"])
  log(sprintf("%s: training fold n=%d (%s)", SEX_LABEL, nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", ")))

  beta_s <- beta[, ph$gsm, drop = FALSE]
  pheno.v <- as.numeric(ph$group == "RA")
  frac.m <- as.matrix(ph[, CELLTYPES, with = FALSE])
  cov.mod <- model.matrix(~ age + smoking, data = ph)[, -1, drop = FALSE]
  log(sprintf("%s: CellDMC on %d probes x %d samples, %d cell types, cov.mod cols: %s",
              SEX_LABEL, nrow(beta_s), ncol(beta_s), ncol(frac.m), paste(colnames(cov.mod), collapse = ", ")))

  t0 <- Sys.time()
  cdmc <- CellDMC(beta.m = beta_s, pheno.v = pheno.v, frac.m = frac.m, cov.mod = cov.mod,
                  adjPMethod = "fdr", adjPThresh = 0.05, mc.cores = PARAM$cores)
  log(sprintf("%s: CellDMC done in %.1f min", SEX_LABEL, as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  dmct <- as.data.table(cdmc$dmct, keep.rownames = "cpg")
  sig_by_ct <- sapply(CELLTYPES, function(ct) sum(dmct[[ct]] != 0))
  n_sig_any <- sum(rowSums(as.matrix(dmct[, ..CELLTYPES]) != 0) > 0)
  log(sprintf("%s: significant cell-type-specific DMCs (FDR<0.05) by cell type: %s | any cell type: %d / %d probes tested",
              SEX_LABEL, paste(sprintf("%s=%d", CELLTYPES, sig_by_ct), collapse = ", "), n_sig_any, nrow(dmct)))

  fwrite(dmct, file.path(DIR$tab, sprintf("celldmc_dmct_%s.csv", SEX_LABEL)))
  for (ct in CELLTYPES) {
    coe <- as.data.table(cdmc$coe[[ct]], keep.rownames = "cpg")
    fwrite(coe, file.path(DIR$tab, sprintf("celldmc_coef_%s_%s.csv", SEX_LABEL, ct)))
  }
  summ <- data.table(sex = SEX_LABEL, celltype = CELLTYPES, n_sig_dmc = sig_by_ct, n_tested = nrow(dmct))
  summ <- rbind(summ, data.table(sex = SEX_LABEL, celltype = "ANY", n_sig_dmc = n_sig_any, n_tested = nrow(dmct)))
  summ
}

all_summ <- rbind(run_sex("F", "female", F$split_female_rds), run_sex("M", "male", F$split_male_rds))
fwrite(all_summ, file.path(DIR$tab, "celldmc_summary.csv"))
print(all_summ)
log("DONE")
