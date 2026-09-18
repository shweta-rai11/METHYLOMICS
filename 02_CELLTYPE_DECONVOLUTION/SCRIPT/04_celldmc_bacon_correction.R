#!/usr/bin/env Rscript
# =============================================================================
# 04_celldmc_bacon_correction.R -- bacon bias/inflation correction (van
# Iterson et al. 2017) applied to 03_celldmc_cell_specific_dmc.R's raw
# per-cell-type t-statistics, exactly as 03_DIFFERENTIAL_METHYLATION/
# SCRIPT/01_dmp_sexstratified.R already does for the bulk (non-cell-type-
# specific) DMP model in this chapter.
#
# WHY THIS IS NEEDED (checked directly, not assumed): computing each cell
# type's genomic inflation factor from 03_'s raw p-values (median chi-sq /
# expected median under the null) gives lambda = 3.00 (female Neutro), 1.86
# (female B), 1.79 (female CD8T/NK), 1.42 (female CD4T), 1.11 (female
# Mono); 4.73 (male Neutro), 2.27 (male Mono), and approximately 1 for the
# other three male cell types. Lambda substantially above 1 means the raw
# FDR-significant counts reported by 03_ (e.g. 31,263 female / 56,862 male
# "significant" Neutro DMCs) are inflated by uncorrected test-statistic
# bias, not evidence of that many real cell-type-specific effects -- the
# same phenomenon this chapter's bulk DMP model corrects for with bacon,
# applied here per cell type instead of once genome-wide.
#
# PURELY ADDITIVE: reads 03_'s already-computed celldmc_coef_{sex}_{ct}.csv
# files (no CellDMC refit), writes new _bacon-suffixed files; 03_'s own
# outputs are untouched.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(bacon) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "02_CELLTYPE_DECONVOLUTION"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro")

all_summ <- list()
for (sx in c("female", "male")) {
  dmct_list <- list()
  for (ct in CELLTYPES) {
    coe <- fread(file.path(DIR$tab, sprintf("celldmc_coef_%s_%s.csv", sx, ct)))
    bc <- bacon(teststatistics = coe$t)
    coe[, `:=`(p_bacon = as.numeric(bacon::pval(bc, corrected = TRUE)), lambda = as.numeric(bacon::inflation(bc))[1])]
    coe[, fdr_bacon := p.adjust(p_bacon, method = "BH")]
    fwrite(coe, file.path(DIR$tab, sprintf("celldmc_coef_%s_%s_bacon.csv", sx, ct)))
    n_sig <- sum(coe$fdr_bacon < 0.05, na.rm = TRUE)
    log(sprintf("%s %-6s: raw lambda=%.2f, bacon-corrected significant CpGs (FDR<0.05) = %d (was %d before correction)",
                sx, ct, coe$lambda[1], n_sig, sum(coe$adjP < 0.05, na.rm = TRUE)))
    dmct_list[[ct]] <- data.table(cpg = coe$cpg, sig = coe$fdr_bacon < 0.05)
    all_summ[[length(all_summ) + 1]] <- data.table(sex = sx, celltype = ct, lambda_raw = coe$lambda[1], n_sig_raw = sum(coe$adjP < 0.05, na.rm = TRUE), n_sig_bacon = n_sig, n_tested = nrow(coe))
  }
  any_sig <- Reduce(`|`, lapply(dmct_list, `[[`, "sig"))
  log(sprintf("%s: any-cell-type significant DMCs after bacon correction: %d / %d probes", sx, sum(any_sig), length(any_sig)))
  all_summ[[length(all_summ) + 1]] <- data.table(sex = sx, celltype = "ANY", lambda_raw = NA_real_, n_sig_raw = NA_integer_, n_sig_bacon = sum(any_sig), n_tested = length(any_sig))
}
summ <- rbindlist(all_summ)
fwrite(summ, file.path(DIR$tab, "celldmc_summary_bacon.csv"))
print(summ)
log("DONE")
