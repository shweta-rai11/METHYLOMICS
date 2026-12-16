#!/usr/bin/env Rscript
# =============================================================================
# 02b_compute_qc_beta_density.R -- per-sample genome-wide beta density curves
# for the QC density figure, computed on the FULL pre-filter probe matrix
# (all 485,577 probes parsed from the GSE42861 series matrix), exactly as
# 02_load_qc.R does. Saves the small curve matrix (grid x sample) so the
# figure (panel g of COHORT.png, 03_combine_cohort_figures.R) can be drawn
# without re-parsing the 2.7 GB series matrix.
# Output: data/processed/qc_beta_density_curves.rds
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages(library(data.table))
setDTthreads(PARAM$cores); set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

pheno <- readRDS(F$pheno_rds)
log("fread beta matrix (large)")
dt <- fread(cmd = paste0("gzcat '", F$series_gz, "'"),
            skip = "\"ID_REF\"", header = TRUE, fill = TRUE,
            na.strings = c("NA","null",""), showProgress = FALSE)
dt <- dt[!startsWith(get(names(dt)[1]), "!")]
setnames(dt, 1, "cpg")
stopifnot(identical(colnames(dt)[-1], pheno$gsm))
beta <- as.matrix(dt[, -1]); rownames(beta) <- dt$cpg; rm(dt); gc()
stopifnot(is.numeric(beta))
log(sprintf("raw matrix: %d probes x %d samples", nrow(beta), ncol(beta)))

# one shared bandwidth for every sample (see 02_load_qc.R for rationale)
bw_common <- bw.nrd0(beta[sample(length(beta), min(2e6, length(beta)))])
rng <- range(beta, na.rm = TRUE); pad <- 3 * bw_common
grid <- seq(rng[1] - pad, rng[2] + pad, length.out = 512)
log(sprintf("bandwidth = %.4f; computing %d densities", bw_common, ncol(beta)))
dens_mat <- apply(beta, 2, function(x) { x <- x[!is.na(x)]
  density(x, bw = bw_common, from = grid[1], to = grid[length(grid)], n = length(grid))$y })
colnames(dens_mat) <- colnames(beta)
saveRDS(list(grid = grid, dens = dens_mat, bw = bw_common,
             n_probes = nrow(beta), n_samples = ncol(beta)),
        F$qc_density_rds)
log("saved ", F$qc_density_rds)
