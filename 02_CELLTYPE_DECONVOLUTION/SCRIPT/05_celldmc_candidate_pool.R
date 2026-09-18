#!/usr/bin/env Rscript
# =============================================================================
# 05_celldmc_candidate_pool.R -- consolidates 04_celldmc_bacon_correction.R's
# per-cell-type bacon-corrected results (celldmc_coef_{sex}_{ct}_bacon.csv)
# into one candidate CpG pool per sex, for Pipeline 4 (09_FEATURE_SELECTION/
# SCRIPT/08_feature_selection_celldmc.R): the "is this CpG cell-type-
# specifically disease-associated" candidate set, in place of Pipeline 1's
# module x DMR pool or Pipeline 2's MR-filtered pool.
#
# A CpG significant (fdr_bacon<0.05) in more than one cell type is kept
# once, annotated with its most significant cell type and p-value (min
# p_bacon across cell types) and the count of cell types it is significant
# in.
#
# FEMALE (86 total significant CpGs across all six cell types): used in
# full, no capping needed.
# MALE (15,211 total, 14,881 of them via the B-cell coefficient alone,
# Section 2.Y.10's flagged-as-needing-validation result): capped to the
# top 1,000 CpGs by min p_bacon, the same cap and the same rationale
# already used for the oversized DMP candidate pool (09_FEATURE_SELECTION/
# SCRIPT/05_feature_selection_dmp.R's header): SVM-RFE's recursive
# elimination is O(p) sequential refits and Boruta's shadow-feature
# comparison scales even worse, so 15,211 raw candidates is not a
# practical input to either selector; 1,000 matches this chapter's own
# established precedent for "a reasonable ensemble-selector candidate
# pool size" without being arbitrarily chosen for this analysis alone.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro")
N_CAP <- 1000

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")

one_sex <- function(sx, cap) {
  best <- rbindlist(lapply(CELLTYPES, function(ct) {
    d <- fread(file.path(DIR$tab, sprintf("celldmc_coef_%s_%s_bacon.csv", sx, ct)))
    d[fdr_bacon < 0.05, .(cpg, p_bacon, fdr_bacon, celltype = ct)]
  }))
  agg <- best[, .(min_p_bacon = min(p_bacon), min_fdr_bacon = min(fdr_bacon), best_celltype = celltype[which.min(p_bacon)], n_celltypes_sig = .N), by = cpg]
  setorder(agg, min_p_bacon)
  n_total <- nrow(agg)
  if (!is.null(cap) && n_total > cap) {
    log(sprintf("%s: %d total significant CpGs, capping to top %d by min p_bacon (SVM-RFE/Boruta feasibility, see header)", sx, n_total, cap))
    agg <- agg[seq_len(cap)]
  } else {
    log(sprintf("%s: %d total significant CpGs, used in full (no cap applied)", sx, n_total))
  }
  gene_of <- ifelse(is.na(pf[agg$cpg, "gene"]) | pf[agg$cpg, "gene"] == "", "", as.character(pf[agg$cpg, "gene"]))
  agg[, gene := gene_of]
  fwrite(agg, file.path(DIR$tab, sprintf("celldmc_candidates_%s.csv", sx)))
  print(table(agg$best_celltype))
  agg
}
`%||%` <- function(a, b) if (is.null(a)) b else a

f <- one_sex("female", cap = NULL)
m <- one_sex("male", cap = N_CAP)
log(sprintf("DONE. female candidate pool: %d CpGs; male candidate pool: %d CpGs", nrow(f), nrow(m)))
