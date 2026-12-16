#!/usr/bin/env Rscript
# =============================================================================
# 16_dmrff_combined_adjusted_methylation.R -- covariate-adjusted methylation of the
# seven combined-model DMRs (09_dmrff_combined.R, both sexes pooled, n = 483), for the
# box plots of 14_dmr_composite_combined_figure.R. It is the pooled counterpart of
# panel D of 07_dmr_hyper_hypo_figure.R (which does this for the nine sex-stratified DMRs):
# for each CpG of a DMR, the M-value minus the fitted contribution of sex, age, smoking,
# cell-type fractions and surrogate variables of the combined model (covariates centred, so
# the level is unchanged), back-transformed to beta and averaged over the region's CpGs.
#
# The surrogate variables of the combined model (04/SCRIPT/07_dmp_sva_combined.R) are not
# stored, so they are re-estimated exactly as 09 does (irw, B = 5, top 20,000 most variable
# CpGs, n.sv fixed to 07's) and the refit is required to reproduce 07's saved moderated t.
#
# Writes data/processed/dmrff_combined_dmr_adjusted.rds (cache read by 14) and
# TABLE/dmrff_combined_dmr_adjusted_group_means.csv. Run after 09.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(limma); library(sva); library(matrixStats) })
set.seed(PARAM$seed)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
DIR$tab <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
T04 <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE")
COEF <- "groupRA"

## ---- pooled training fold, as in 09 -----------------------------------------------------------------
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))][gsm %in% train_gsms()]
pheno[, group := factor(group, levels = c("Control", "RA"))][, sex := factor(sex, levels = c("F", "M"))][, smoking := factor(smoking)]
adj_ct <- setdiff(celltypes, names(which.max(sapply(celltypes, function(ct) mean(pheno[[ct]])))))
M <- pmin(pmax(beta[, pheno$gsm], 1e-6), 1 - 1e-6); M <- log2(M / (1 - M)); rm(beta); gc()

mod  <- model.matrix(as.formula(paste("~ group + sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
mod0 <- model.matrix(as.formula(paste("~ sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
n_sv <- fread(file.path(T04, "dmp_combined_calibration_stats.csv"))$n_sv
logmsg(sprintf("n = %d (%d F, %d M); re-estimating %d surrogate variables (irw, n.sv fixed)", nrow(pheno), sum(pheno$sex == "F"), sum(pheno$sex == "M"), n_sv))
topv <- order(matrixStats::rowVars(M), decreasing = TRUE)[1:20000]
sv <- sva::sva(M[topv, ], mod = mod, mod0 = mod0, n.sv = n_sv, method = "irw", B = 5)$sv
colnames(sv) <- paste0("SV", seq_len(ncol(sv)))

## the refit must reproduce the saved moderated t of the combined model
saved <- fread(file.path(T04, "dmp_combined_full.csv"))[, .(cpg, t)]
fit <- lmFit(M, cbind(mod, sv)); eb <- eBayes(fit)
dmax <- max(abs(eb$t[saved$cpg, COEF] - saved$t))
logmsg(sprintf("refit vs saved moderated t: max |diff| = %.2e", dmax)); stopifnot(dmax < 1e-6)
rm(fit, eb); gc()

## ---- adjusted methylation of each combined DMR --------------------------------------------------------
dmr <- fread(file.path(DIR$tab, "dmrff_combined_significant.csv")); setorder(dmr, p_region)
stopifnot(nrow(dmr) == 7)
dmr[, id := sprintf("%s:%d-%d", chr, start, end)]
Z <- scale(cbind(mod0[, -1, drop = FALSE], sv), center = TRUE, scale = FALSE)          # nuisance terms, centred
X <- cbind(1, groupRA = mod[, COEF], Z)
adj <- rbindlist(lapply(seq_len(nrow(dmr)), function(i) {
  k <- strsplit(dmr$cpgs[i], ";")[[1]]; stopifnot(all(k %in% rownames(M)))
  Mk <- M[k, , drop = FALSE]
  B  <- t(qr.solve(X, t(Mk)))                                                          # CpG x coefficient
  Ma <- Mk - B[, -(1:2), drop = FALSE] %*% t(Z)                                        # remove nuisance, keep level and group
  data.table(id = dmr$id[i], gene = sub(";.*", "", dmr$genes[i]), gsm = pheno$gsm, sex = as.character(pheno$sex), group = as.character(pheno$group),
             beta_adj = colMeans(2^Ma / (1 + 2^Ma)))
}))
## direction check: RA minus Control of the adjusted region methylation has the sign of the region's z
chk <- merge(adj[, .(d = mean(beta_adj[group == "RA"]) - mean(beta_adj[group == "Control"])), by = id], dmr[, .(id, z)], by = "id")
print(chk); stopifnot(all(sign(chk$d) == sign(chk$z)))

saveRDS(adj, file.path(DIR$proc, "dmrff_combined_dmr_adjusted.rds"))
fwrite(adj[, .(n = .N, mean_adj_beta = mean(beta_adj), sd = sd(beta_adj)), by = .(id, gene, group)], file.path(DIR$tab, "dmrff_combined_dmr_adjusted_group_means.csv"))
logmsg("wrote data/processed/dmrff_combined_dmr_adjusted.rds and TABLE/dmrff_combined_dmr_adjusted_group_means.csv")
cat("DONE\n")
