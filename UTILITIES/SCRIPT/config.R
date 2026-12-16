#!/usr/bin/env Rscript
# =============================================================================
# config.R -- shared configuration for the GSE42861 sex-stratified methylomics
# pipeline (thesis Chapter 3). Every stage script sources this file first.
#
# Repository layout: one folder per analysis, numbered to match the chapter's
# methodology subsections 3.3.1-3.3.10 (same convention as the transcriptomics
# sibling repository).
#   NN_TOPIC/SCRIPT/        numbered stage scripts, run in order
#   NN_TOPIC/FIGURE/        figures written by that stage only
#   NN_TOPIC/TABLE/         tables written by that stage only
#   NN_TOPIC/METHODS_*.md   methods / provenance note for that stage
#   UTILITIES/SCRIPT/       this file
#   data/raw, data/processed   inputs and .rds intermediates (not tracked)
#   results/logs, results/figures   run logs; workflow diagram
#
# ROOT resolution: run every script from the repository root (the Makefile
# does this and also exports METH_ROOT), or export METH_ROOT=<repository root>.
# =============================================================================

ROOT <- Sys.getenv("METH_ROOT", unset = getwd())
if (!file.exists(file.path(ROOT, "UTILITIES", "SCRIPT", "config.R")))
  stop("config.R: '", ROOT, "' is not the repository root. ",
       "Run from the repository root or set METH_ROOT.")

## Cross-stage resources only. Each stage sets DIR$fig / DIR$tab itself
## (STAGE_DIR <- file.path(ROOT, "NN_TOPIC"), then FIGURE/ and TABLE/ under
## it) so that no stage's outputs are pooled with another stage's.
DIR <- list(
  raw   = file.path(ROOT, "data", "raw"),
  proc  = file.path(ROOT, "data", "processed"),
  log   = file.path(ROOT, "results", "logs"),
  godmc = file.path(ROOT, "data", "raw", "godmc")   # user-supplied GoDMC cis-mQTL flat files (08_MENDELIAN_RANDOMISATION input)
)
for (d in DIR) dir.create(d, showWarnings = FALSE, recursive = TRUE)

## Feature selection has one folder per selector design. fs_tab(file) returns the path of a feature-selection
## table from its file name, so a reader need not know which design wrote it:
##   name contains "celldmc"  -> 09c  LASSO + forest + SVM-RFE + Boruta on the CellDMC pool (Pipeline 4)
##   name contains "_lbr"     -> 09b  LASSO + Boruta + RFE (RFE with a random-forest wrapper)
##   everything else          -> 09a  LASSO + forest + SVM-RFE (MR, no-MHC, DMP, module x DMR and combined pools)
FS_DIR <- c(lrs     = file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE"),
            lbr     = file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE"),
            celldmc = file.path(ROOT, "09c_FEATURE_SELECTION_CELLDMC"))
fs_folder <- function(file) unname(FS_DIR[ifelse(grepl("celldmc", file), "celldmc", ifelse(grepl("_lbr", file), "lbr", "lrs"))])
fs_tab    <- function(file) file.path(fs_folder(file), "TABLE", file)

F <- list(
  series_gz          = file.path(DIR$raw,  "GSE42861_series_matrix.txt.gz"),
  anno_full_rds      = file.path(DIR$proc, "anno450k_full.rds"),
  beta_rds           = file.path(DIR$proc, "beta_raw.rds"),
  pheno_rds          = file.path(DIR$proc, "pheno.rds"),
  qc_density_rds     = file.path(DIR$proc, "qc_beta_density_curves.rds"), # 01_DATA_PREPROCESSING/SCRIPT/02b: per-sample genome-wide beta density curves (grid x sample) -> panel g of COHORT.png (01_DATA_PREPROCESSING/SCRIPT/03_combine_cohort_figures.R)
  anno_rds           = file.path(DIR$proc, "anno450k.rds"),
  pheno_celltype_rds = file.path(DIR$proc, "pheno_celltype.rds"),        # 02_CELLTYPE_DECONVOLUTION output -> 03/04 input
  dmp_rds            = file.path(DIR$proc, "dmp_sexstratified.rds"),     # 03_DIFFERENTIAL_METHYLATION output
  dmp_sva_rds        = file.path(DIR$proc, "dmp_sva_sexstratified.rds"), # 04_DIFFERENTIAL_METHYLATION_SVA output
  resid_female_rds   = file.path(DIR$proc, "resid_female_sva.rds"),      # 04 output -> 06_WGCNA input
  resid_male_rds     = file.path(DIR$proc, "resid_male_sva.rds"),        # 04 output -> 06_WGCNA input
  dmr_rds            = file.path(DIR$proc, "dmr_sexstratified.rds"),     # 05_DIFFERENTIALLY_METHYLATED_REGIONS output
  wgcna_rds          = file.path(DIR$proc, "wgcna_sexstratified.rds"),   # 06_WGCNA output
  cpg_pos_rds        = file.path(DIR$proc, "cpg_positions_450k.rds"),    # 08_MENDELIAN_RANDOMISATION output: CHR/MAPINFO/gene for all 450K probes
  mr_instruments_rds = file.path(DIR$proc, "mr_instruments_raw.rds"),    # 09 output: pre-harmonisation cis-mQTL instruments
  mr_harmonised_rds  = file.path(DIR$proc, "mr_harmonised.rds"),         # 09 output -> 03_mr_female.R / 04_mr_male.R input
  mr_screen_harmonised_rds = file.path(DIR$proc, "mr_screen_harmonised.rds"),   # 08 output: harmonised cis-mQTL instruments for ALL module x DMR candidate CpGs (MR screen) -> 03_mr_screen.R / 04_mr_coloc.R
  mr_outcome_meta_rds = file.path(DIR$proc, "mr_outcome_meta.rds"),      # 09 output: resolved RA GWAS id/ncase/ncontrol -> 05_mr_coloc.R input
  ra_gwas_tsv_gz     = file.path(DIR$raw, "ishigaki_ra_gwas", "GCST90132223_buildGRCh37.tsv.gz"),  # Ishigaki et al. 2022 European RA GWAS (GWAS Catalog), MR outcome input
  split_female_rds   = file.path(DIR$proc, "traintest_split_female.rds"),  # 02_CELLTYPE_DECONVOLUTION/SCRIPT/02_create_traintest_split.R: gsm/fold ("train"/"test"), created immediately after cell-type deconvolution (before 03_DIFFERENTIAL_METHYLATION even runs) and reused unchanged through 09_FEATURE_SELECTION and every 10_DIAGNOSTIC_CLASSIFICATION stage, so no stage that informs the final CpG panel ever sees a test-fold sample's disease status
  split_male_rds     = file.path(DIR$proc, "traintest_split_male.rds")    # male equivalent, same script
)

PARAM <- list(
  seed  = 42,
  cores = max(1, parallel::detectCores() - 1)
)

# Fixed canvas for every figure produced across this project. Every png()
# and ggsave() call, single-panel or multi-panel, must use this same size so
# all figures in the thesis chapter are visually consistent. Figures carry no
# in-plot title -- captions are written separately, not rendered on the canvas.
FIG <- list(
  w   = 3000,   # px
  h   = 2850,   # px
  res = 300     # dpi (10in x 9.5in at 300 dpi)
)

# On macOS R defaults to the quartz bitmap device, which ignores res= when
# writing PNG metadata (files report 72 dpi even though they are rendered at
# FIG$res). The cairo device writes the pHYs chunk, so every png() call below
# yields a file that reports 300 dpi without any per-script change.
if (capabilities("cairo")) options(bitmapType = "cairo")

# GSM ids in the training fold (both sexes combined), used from
# 03_DIFFERENTIAL_METHYLATION onward by every stage that touches individual-
# level data (DMP, WGCNA) to restrict to the split created in
# 02_CELLTYPE_DECONVOLUTION/SCRIPT/02_create_traintest_split.R. This is what
# keeps the candidate CpG pool that eventually reaches the diagnostic
# classifier (10_DIAGNOSTIC_CLASSIFICATION) free of internal-test-fold
# information: no stage upstream of it may see a test-fold sample's disease
# status. Uses base indexing (not data.table `[`) so it works before any
# script's own library(data.table) call.
train_gsms <- function() {
  if (!file.exists(F$split_female_rds) || !file.exists(F$split_male_rds))
    stop("train/test split not found -- run 02_CELLTYPE_DECONVOLUTION/SCRIPT/02_create_traintest_split.R first")
  sf <- readRDS(F$split_female_rds); sm <- readRDS(F$split_male_rds)
  c(sf$gsm[sf$fold == "train"], sm$gsm[sm$fold == "train"])
}

message("config loaded. ROOT = ", ROOT)
