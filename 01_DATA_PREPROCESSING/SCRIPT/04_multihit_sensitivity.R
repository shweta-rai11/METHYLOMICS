#!/usr/bin/env Rscript
# =============================================================================
# 04_multihit_sensitivity.R -- does the 11-probe multi-hit discrepancy matter?
#
# BACKGROUND. data/processed/beta_raw.rds (2026-08-01, 412,492 probes) was built when the multi-mapping
# filter of 02_load_qc.R (Nordlund et al. 2013 list, ChAMPdata multi.hit) matched on row names instead of
# the TargetID column and so removed nothing. The filter is fixed in the script (a re-run gives 412,481
# probes), but the pipeline was NOT re-run: every reported number is on the 412,492-probe matrix. 9,330 of the
# 9,341 listed probes were already removed by the Zhou et al. (2017) exclusion list; 11 were not.
#
# THIS SCRIPT asks what those 11 probes could have changed, without re-running the pipeline:
#   1. which 11 they are (multi.hit TargetID present in the analysed genome-wide tables) and where they lie;
#   2. the Benjamini-Hochberg call of every genome-wide DMP model (03 and 04) recomputed with the 11 rows
#      removed: number of CpGs at FDR < 0.05 as run and without them, number of calls that flip, smallest
#      FDR of a CpG that is not significant, and the largest change in FDR of a significant CpG;
#   3. whether any of the 11 lies inside a region of any dmrff or DMRcate region table (all candidate
#      regions, and how many of those are significant by the table's own rule);
#   4. which result tables contain any of the 11 (genome-wide tables only, or also a reported CpG list).
#
# LIMIT. Steps 2-3 remove the 11 from the multiple-testing denominator only. They do not re-estimate the
# limma empirical-Bayes prior, the bacon inflation estimate or the surrogate variables, all of which use
# the whole matrix; the 11 probes are 0.003% of it, so the change is expected to be negligible next to the
# distance of any CpG from the FDR threshold (see closest_nonsig_fdr), but only a full re-run would show
# it exactly.
#
# Reads only tables and cpg_positions_450k.rds (built by 08_MENDELIAN_RANDOMISATION/SCRIPT/02_mr_instrument_prep.R);
# loads no methylation matrix and refits nothing.
# Usage (repository root, or METH_ROOT set):  Rscript 01_DATA_PREPROCESSING/SCRIPT/04_multihit_sensitivity.R
# Writes TABLE/multihit_sensitivity_fdr_calls.csv (one row per DMP model and one per region table)
#        TABLE/multihit_probes.csv                (one row per probe)
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ChAMP) })
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")   # not log(): would shadow base::log

STAGE_DIR <- file.path(ROOT, "01_DATA_PREPROCESSING")
DIR$tab <- file.path(STAGE_DIR, "TABLE"); dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)
FDR_CUT <- 0.05

## ---- 1. the 11 probes -------------------------------------------------------
data("multi.hit", package = "ChAMPdata", envir = environment())
multihit <- as.character(get("multi.hit")$TargetID)
pos <- readRDS(file.path(DIR$proc, "cpg_positions_450k.rds"))          # cpg, chr, pos, gene

DMP <- c(  # genome-wide DMP tables: label = stage/model; every one has cpg and p_bacon
  "03 female, no SV"          = "03_DIFFERENTIAL_METHYLATION/TABLE/dmp_female_full.csv",
  "03 male, no SV"            = "03_DIFFERENTIAL_METHYLATION/TABLE/dmp_male_full.csv",
  "03 interaction, no SV"     = "03_DIFFERENTIAL_METHYLATION/TABLE/interaction_dmp_full.csv",
  "04 female, SV"             = "04_DIFFERENTIAL_METHYLATION_SVA/TABLE/dmp_female_full.csv",
  "04 male, SV"               = "04_DIFFERENTIAL_METHYLATION_SVA/TABLE/dmp_male_full.csv",
  "04 combined, SV"           = "04_DIFFERENTIAL_METHYLATION_SVA/TABLE/dmp_combined_full.csv",
  "04 interaction, SV"        = "04_DIFFERENTIAL_METHYLATION_SVA/TABLE/dmp_interaction_sva_full.csv")
analysed <- fread(file.path(ROOT, DMP[[1]]), select = "cpg")$cpg
mh <- intersect(analysed, multihit)
stopifnot(length(analysed) == 412492, length(mh) == 11)
say(sprintf("analysed probes: %d; multi-hit probes still in the matrix: %d", length(analysed), length(mh)))

## ---- 2. BH calls of the genome-wide DMP models with and without the 11 ------------
rows <- list(); min_fdr <- setNames(rep(NA_real_, length(mh)), mh)
for (nm in names(DMP)) {
  d <- fread(file.path(ROOT, DMP[[nm]]), select = c("cpg", "p_bacon"))
  drop <- d$cpg %in% mh
  q_all <- p.adjust(d$p_bacon, "BH")
  q_new <- rep(NA_real_, nrow(d)); q_new[!drop] <- p.adjust(d$p_bacon[!drop], "BH")
  sig_all <- q_all < FDR_CUT; sig_new <- q_new < FDR_CUT
  min_fdr <- pmin(min_fdr, setNames(q_all[match(mh, d$cpg)], mh), na.rm = TRUE)
  rows[[nm]] <- data.table(
    analysis = nm, level = "CpG", n_tested = nrow(d), n_removed = sum(drop),
    n_significant_as_run = sum(sig_all), n_significant_without_11 = sum(sig_new, na.rm = TRUE),
    n_calls_flipped = sum(sig_all[!drop] != sig_new[!drop]),
    closest_nonsig_fdr = min(q_all[!sig_all]),
    max_abs_fdr_change_of_significant = if (any(sig_all)) max(abs(q_all[sig_all] - q_new[sig_all])) else NA_real_,
    min_fdr_among_the_11 = min(q_all[drop]))
  say(sprintf("%-22s sig %d -> %d, flipped %d", nm, sum(sig_all), sum(sig_new, na.rm = TRUE), rows[[nm]]$n_calls_flipped))
}

## ---- 3. overlap with region tables (every candidate region, not only significant ones) -------
pm <- pos[cpg %in% mh]
REG <- c(  # label = file; chr/start/end columns (DMRcate: seqnames)
  "05 dmrff female"             = "dmrff_female_full.csv",
  "05 dmrff male"               = "dmrff_male_full.csv",
  "05 dmrff combined"           = "dmrff_combined_full.csv",
  "05 dmrff interaction, SV"    = "dmrff_interaction_SVA_full.csv",
  "05 dmrff interaction, no SV" = "dmrff_interaction_noSV_full.csv",
  "05 DMRcate female"           = "dmr_female_full.csv",
  "05 DMRcate male"             = "dmr_male_full.csv")
reg_hits <- integer(length(mh)); names(reg_hits) <- mh
for (nm in names(REG)) {
  r <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", REG[[nm]]))
  if ("seqnames" %in% names(r)) setnames(r, "seqnames", "chr")
  sig <- if ("dmr_fdr" %in% names(r)) r$dmr_fdr < FDR_CUT else r$q_bh_alltests < FDR_CUT   # each table's own significance rule
  r[, sig := sig]
  ov <- r[pm, on = .(chr, start <= pos, end >= pos), nomatch = 0, .(cpg = i.cpg, sig)]
  reg_hits[ov$cpg] <- reg_hits[ov$cpg] + 1L
  rows[[nm]] <- data.table(analysis = nm, level = "region", n_tested = nrow(r), n_removed = nrow(ov),
                           n_significant_as_run = sum(sig), n_significant_regions_containing_any = sum(ov$sig))
  say(sprintf("%-28s regions containing any of the 11: %d of %d (significant: %d of %d)", nm, nrow(ov), nrow(r), sum(ov$sig), sum(sig)))
}

## ---- 4. which result tables contain any of the 11 --------------------------------
tabs <- list.files(ROOT, pattern = "\\.csv$", recursive = TRUE, full.names = FALSE)
tabs <- tabs[grepl("^[0-9]{2}[abc]?_[^/]+/TABLE/", tabs) & !grepl("^01_DATA_PREPROCESSING/TABLE/multihit_", tabs)]
found <- rbindlist(lapply(tabs, function(f) {
  x <- readLines(file.path(ROOT, f), warn = FALSE)
  hit <- mh[vapply(mh, function(p) any(grepl(p, x, fixed = TRUE)), logical(1))]
  if (length(hit)) data.table(file = f, n_lines = length(x), cpg = hit)
}))
found[, genome_wide := n_lines > 100000]
say(sprintf("tables containing any of the 11: %d (genome-wide: %d, reported lists: %d)",
            uniqueN(found$file), uniqueN(found[genome_wide == TRUE, file]), uniqueN(found[genome_wide == FALSE, file])))
if (any(!found$genome_wide)) print(found[genome_wide == FALSE])

## ---- outputs -----------------------------------------------------------------
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(DIR$tab, "multihit_sensitivity_fdr_calls.csv"))
probes <- pos[cpg %in% mh][, `:=`(min_fdr_across_7_dmp_models = round(min_fdr[cpg], 4),
                                  n_region_tables_containing = reg_hits[cpg])]
probes[, n_reported_tables_containing := vapply(cpg, function(p) uniqueN(found[cpg == p & genome_wide == FALSE, file]), integer(1))]
fwrite(probes, file.path(DIR$tab, "multihit_probes.csv"))
say("wrote TABLE/multihit_sensitivity_fdr_calls.csv and TABLE/multihit_probes.csv")
