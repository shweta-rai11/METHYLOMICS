#!/usr/bin/env Rscript
# =============================================================================
# 19_process_external_emtab6988_male_fullbeta.R -- re-reads and re-processes
# ONLY the 24 already-identified male E-MTAB-6988 IDAT pairs (basenames from
# emtab6988_external_male_panel.rds$pheno, produced by
# 15_process_external_emtab6988_male.R's chrY sex inference over the full
# 158-sample cohort) and saves the FULL probe-level beta matrix, not just
# the 5 original combined-panel CpGs that 15_...R kept.
#
# WHY THIS IS SEPARATE FROM 15_...R rather than changing it to keep the full
# matrix in the first place: 15_...R needs to process all 158 samples
# because sex is not known until after chrY methylation is computed cohort-
# wide; re-running preprocessNoob() on just the 24 already-known male
# samples here is ~6.5x fewer samples and takes a corresponding fraction of
# the time. Noob is a single-sample, reference-free method (Section 2.GG.2,
# 02_process_internal_gse42861_frozen.R), so processing these 24 samples
# alone gives (numerically identical, not merely similar) beta values to
# processing them as part of the full 158-sample run.
#
# Produced for male panels that need CpGs outside the original 5-CpG
# majority-vote panel (WGCNA module eigengene, DMR composite score and the
# sex-interaction DMP panel). The three one-off scripts that first built
# those panels (20_, 21_ and 22_..._external_male.R) were removed in the
# stage 10 clean-up; every model is now fitted by models/52_panel_eval.R,
# which reads this matrix through UTILITIES/SCRIPT/panel_eval_helpers.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

EXT_DIR  <- file.path(DIR$raw, "emtab6988_external")
IDAT_DIR <- file.path(EXT_DIR, "idat")

ext <- readRDS(file.path(DIR$proc, "emtab6988_external_male_panel.rds"))
male_pheno <- ext$pheno
stopifnot("male_pheno must carry basename (from 15_process_external_emtab6988_male.R's SDRF parse)" = "basename" %in% names(male_pheno))
log(sprintf("re-processing %d already-identified male IDAT pairs (%d families) for the full probe set",
            nrow(male_pheno), uniqueN(male_pheno$family_id)))

targets <- data.frame(Basename = file.path(IDAT_DIR, male_pheno$basename), basename = male_pheno$basename)
stopifnot(all(file.exists(paste0(targets$Basename, "_Grn.idat"))))

log("reading 24 male IDATs into RGChannelSet")
rgset <- read.metharray.exp(targets = targets, force = TRUE)
# read.metharray.exp preserves targets' row order (same convention as
# 15_process_external_emtab6988_male.R); targets and male_pheno share that
# same row order since both derive from the same male_pheno$basename vector.
sampleNames(rgset) <- male_pheno$sample_name

log("preprocessNoob")
mset <- preprocessNoob(rgset)
beta_full <- getBeta(mset)
log(sprintf("full beta matrix: %d probes x %d samples", nrow(beta_full), ncol(beta_full)))
rm(rgset); gc()

stopifnot(identical(colnames(beta_full), male_pheno$sample_name))
saveRDS(list(beta = beta_full, pheno = male_pheno), file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
log("saved emtab6988_external_male_fullbeta.rds")
log("DONE.")
