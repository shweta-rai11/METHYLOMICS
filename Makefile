# Makefile -- runs the sex-stratified methylomics pipeline (thesis Chapter 3)
# phase by phase from the repository root. Each phase depends on the previous
# one, so `make features` first runs everything upstream that is missing.
#
# Pipeline order (consistent with the transcriptomics chapter: MR screens the
# candidate CpGs BEFORE feature selection; selectors = LASSO / RF / SVM-RFE):
#   make setup        one-time: install packages, download GSE42861, build the probe annotation
#   make preprocess   01  parse the series matrix, sample and probe QC, cohort/sex composition figure
#   make celltype     02  EpiDISH blood cell-type deconvolution; per-sex 70/30 train/internal-test split
#                         (created here, immediately after deconvolution, so no downstream stage
#                         ever selects candidates using a sample that later becomes test-fold data)
#   make dmp          03  sex-stratified DMPs without SVA + sex x group interaction model
#   make dmp_sva      04  sex-stratified DMPs with surrogate variables; residuals for WGCNA;
#                         preprocessing-effect summary figure (04/SCRIPT/02). The DMP-SVA
#                         composite summary figure (04/SCRIPT/03) is deferred to `make causal`,
#                         since it needs cpg_positions_450k.rds, a stage-08 output.
#   make dmr          05  DMRcate differentially methylated regions (01-02, read by 06/07/10/11);
#                         dmrff regions with calibrated region-level inference + figures (03, 05)
#   make dmr_null     05  permutation null for both DMR procedures (04; slow, not part of `all`)
#   make network      06  WGCNA modules (+ consolidation), hub CpGs, cross-sex module preservation;
#                         pooled network + transcriptomics-format figure set (03-06)
#   make convergence  07  top module x DMR overlap per sex -> candidate CpGs
#   make causal       08  GoDMC cis-mQTL MR screen of all candidates (per-sex FDR -> FS_input),
#                         colocalisation, cross-ancestry MR; DMP-SVA composite summary figure
#                         (04/SCRIPT/03, run here -- see dmp_sva note above)
#   make features     09  LASSO / RF / SVM-RFE panels (+ no-MHC), Venn, nested CV, on the
#                         per-sex train/internal-test split created back in `make celltype`
#   make classify     10  six-algorithm classifiers (nested CV, internal test, GSE111942, E-MTAB-6988)
#                         for the core CpG sets, then their figures and tables; the LASSO + Boruta + RFE
#                         models (p11-p15) run separately once 09b exists
#   make enrichment   11  probe-bias-aware GO/KEGG enrichment of every reported CpG set
#   make all          preprocess .. enrichment, in order
#   make check        report which inputs and key outputs exist; runs nothing
#
# User-supplied downloads needed by `make causal` (see check):
#   data/raw/godmc/{assoc_meta_all.csv.gz,snps.csv.gz}              GoDMC cis-mQTL flat files
#   data/raw/ishigaki_ra_gwas/GCST90132223_buildGRCh37.tsv.gz       RA GWAS summary statistics
#   OPENGWAS_JWT in ~/.Renviron                                     only for 05_mr_crossancestry.R
# =============================================================================

SHELL   := /bin/bash
RSCRIPT := Rscript
export METH_ROOT := $(CURDIR)

PREP  := 01_DATA_PREPROCESSING/SCRIPT
CELL  := 02_CELLTYPE_DECONVOLUTION/SCRIPT
DMP   := 03_DIFFERENTIAL_METHYLATION/SCRIPT
SVA   := 04_DIFFERENTIAL_METHYLATION_SVA/SCRIPT
DMR   := 05_DIFFERENTIALLY_METHYLATED_REGIONS/SCRIPT
NET   := 06_WGCNA/SCRIPT
CONV  := 07_MODULE_DMR_CONVERGENCE/SCRIPT
MR    := 08_MENDELIAN_RANDOMISATION/SCRIPT
FEAT  := 09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/SCRIPT
CLS   := 10_DIAGNOSTIC_CLASSIFICATION/SCRIPT
ENR   := 11_FUNCTIONAL_ENRICHMENT/SCRIPT

.PHONY: all setup preprocess celltype dmp dmp_sva dmr dmr_null network convergence causal features classify enrichment multihit_check check

all: enrichment

setup:
	$(RSCRIPT) $(PREP)/01_setup_env.R

preprocess:
	$(RSCRIPT) $(PREP)/02_load_qc.R
	@test -f data/processed/beta_raw.rds || (echo "preprocess did not produce data/processed/beta_raw.rds" && exit 1)
	$(RSCRIPT) $(PREP)/03_combine_cohort_figures.R

celltype: preprocess
	$(RSCRIPT) $(CELL)/01_celltype_deconvolution.R
	@test -f data/processed/pheno_celltype.rds || (echo "celltype did not produce pheno_celltype.rds" && exit 1)
	$(RSCRIPT) $(CELL)/02_create_traintest_split.R
	@test -f data/processed/traintest_split_female.rds || (echo "celltype did not produce traintest_split_female.rds" && exit 1)
	$(RSCRIPT) $(CELL)/06_celltype_sex_group_tests.R

dmp: celltype
	$(RSCRIPT) $(DMP)/01_dmp_sexstratified.R
	@test -f 03_DIFFERENTIAL_METHYLATION/TABLE/gene_panel_interaction.csv || (echo "dmp did not produce gene_panel_interaction.csv" && exit 1)

dmp_sva: dmp
	$(RSCRIPT) $(SVA)/01_dmp_sva_sexstratified.R
	@test -f data/processed/resid_female_sva.rds || (echo "dmp_sva did not produce resid_female_sva.rds" && exit 1)
	$(RSCRIPT) $(SVA)/02_preprocessing_effect_figure.R
	$(RSCRIPT) $(SVA)/04_dmp_manhattan_figures.R
	$(RSCRIPT) $(SVA)/05_qq_before_after_sva.R
	# combined (both-sex, sex as covariate) SVA model: reporting only, feeds the
	# combined composite figure (03) and top-probe table (06) run under `causal`
	$(RSCRIPT) $(SVA)/07_dmp_sva_combined.R
	# SVA-adjusted sex x group interaction model: reporting only, compared with
	# the no-SV interaction model of the `dmp` target (which it does not replace)
	$(RSCRIPT) $(SVA)/09_dmp_sva_interaction.R

dmr: dmp_sva
	$(RSCRIPT) $(DMR)/01_dmr_sexstratified.R
	@test -f 05_DIFFERENTIALLY_METHYLATED_REGIONS/TABLE/biomarker_panel_female.csv || (echo "dmr did not produce biomarker_panel_female.csv" && exit 1)
	$(RSCRIPT) $(DMR)/02_dmr_manhattan_figures.R
	$(RSCRIPT) $(DMR)/03_dmrff_sexstratified.R
	@test -f 05_DIFFERENTIALLY_METHYLATED_REGIONS/TABLE/dmrff_summary.csv || (echo "dmr did not produce dmrff_summary.csv" && exit 1)
	$(RSCRIPT) $(DMR)/05_dmrff_manhattan_figures.R
	$(RSCRIPT) $(DMR)/06_dmr_composite_figure.R
	$(RSCRIPT) $(DMR)/07_dmr_hyper_hypo_figure.R
	$(RSCRIPT) $(DMR)/13_dmr_composite_MF_figure.R
	$(RSCRIPT) $(DMR)/16_dmrff_combined_adjusted_methylation.R
	$(RSCRIPT) $(DMR)/14_dmr_composite_combined_figure.R
	$(RSCRIPT) $(DMR)/15_dmr_composite_by_sex_figures.R
	# region-level sex x group interaction (needs 04/SCRIPT/09's outputs; ~17 min)
	$(RSCRIPT) $(DMR)/08_dmrff_sex_interaction.R

# label-shuffled null for 01's and 03's DMR calls; ~5 min per permutation pair, so kept out of `all`
dmr_null:
	$(RSCRIPT) $(DMR)/04_dmr_null_calibration.R 10

network: dmr
	$(RSCRIPT) $(NET)/01_wgcna_sexstratified.R
	$(RSCRIPT) $(NET)/02_module_preservation_hubs.R
	$(RSCRIPT) $(NET)/03_wgcna_pooled_network.R
	$(RSCRIPT) $(NET)/04_wgcna_pooled_module_trait_strata.R
	$(RSCRIPT) $(NET)/05_wgcna_pooled_disease_module_venn.R
	$(RSCRIPT) $(NET)/06_wgcna_pooled_composites.R
	$(RSCRIPT) $(NET)/07_wgcna_dendro_heatmap_composite.R
	@test -f 06_WGCNA/TABLE/module_trait_female_merged10.csv || (echo "network did not produce module_trait_female_merged10.csv" && exit 1)
	@test -f 06_WGCNA/FIGURE/fig_wgcna_hubs_correlation_composite.png || (echo "network did not produce fig_wgcna_hubs_correlation_composite.png" && exit 1)

convergence: network
	$(RSCRIPT) $(CONV)/01_venn_module_vs_dmr_female.R
	$(RSCRIPT) $(CONV)/02_venn_module_vs_dmr_male.R
	# the file is named after the top module of each sex (blue in females, darkgrey in males in the analysed run), so test by pattern
	@ls 07_MODULE_DMR_CONVERGENCE/TABLE/*_module_x_dmr_common_probes_female.csv >/dev/null 2>&1 || (echo "convergence did not produce <module>_module_x_dmr_common_probes_female.csv" && exit 1)
	@ls 07_MODULE_DMR_CONVERGENCE/TABLE/*_module_x_dmr_common_probes_male.csv >/dev/null 2>&1 || (echo "convergence did not produce <module>_module_x_dmr_common_probes_male.csv" && exit 1)

# MR screen of all candidates -> FS_input_{female,male}.csv; coloc + cross-ancestry on the prioritised set
causal: convergence
	bash $(MR)/01_extract_godmc_subset.sh
	$(RSCRIPT) $(MR)/02_mr_instrument_prep.R
	$(RSCRIPT) $(MR)/03_mr_screen.R
	$(RSCRIPT) $(MR)/04_mr_coloc.R
	$(RSCRIPT) $(MR)/05_mr_crossancestry.R
	@test -f 08_MENDELIAN_RANDOMISATION/TABLE/FS_input_female.csv || (echo "causal did not produce FS_input_female.csv" && exit 1)
	# 04_DIFFERENTIAL_METHYLATION_SVA/SCRIPT/03, 06 and 08 live in stage 4 by content
	# (they summarise the DMP-SVA results) but read cpg_positions_450k.rds, which
	# 02_mr_instrument_prep.R (above) builds -- so they can only run here, after
	# that file exists, not back in the dmp_sva target.
	$(RSCRIPT) $(SVA)/03_dmp_summary_composite_figure.R
	$(RSCRIPT) $(SVA)/06_dmp_top_probe_tables.R
	$(RSCRIPT) $(SVA)/08_dmp_probe_boxplots.R
	$(RSCRIPT) $(SVA)/11_dmp_model_composite_figures.R
	$(RSCRIPT) $(SVA)/10_interaction_region_direction_figure.R
	$(RSCRIPT) $(SVA)/12_interaction_composite_figure.R

features: causal
	$(RSCRIPT) $(FEAT)/01_feature_selection.R
	$(RSCRIPT) $(FEAT)/04_feature_selection_noMHC.R
	$(RSCRIPT) $(FEAT)/02_diagnostic_panels_and_venn.R
	$(RSCRIPT) $(FEAT)/03_nested_cv.R
	@test -f 09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/TABLE/ensemble_votes_male.csv || (echo "features did not produce ensemble_votes_male.csv" && exit 1)

# Diagnostic classification, three steps (see 10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/README.md):
#   data_prep      training and external cohorts as beta matrices (02 before 03; 15 before 26, 19, 33)
#   models         one runner for every model (52_run_all.sh; "core" = p1, p5, p7, p9, p10)
#   figures_tables figures and tables from the saved model results
# The LASSO + Boruta + RFE models (p11-p15, "lbr") need 09b first and are not part of this target.
classify: features
	$(RSCRIPT) $(CLS)/data_prep/02_process_internal_gse42861_frozen.R
	$(RSCRIPT) $(CLS)/data_prep/03_celltype_adjust_internal.R
	$(RSCRIPT) $(CLS)/data_prep/32_process_external_gse111942_fullbeta.R
	$(RSCRIPT) $(CLS)/data_prep/15_process_external_emtab6988_male.R
	$(RSCRIPT) $(CLS)/data_prep/26_process_external_emtab6988_female.R
	$(RSCRIPT) $(CLS)/data_prep/19_process_external_emtab6988_male_fullbeta.R
	$(RSCRIPT) $(CLS)/data_prep/33_process_external_emtab6988_female_fullbeta.R
	bash $(CLS)/models/52_run_all.sh core
	$(RSCRIPT) $(CLS)/figures_tables/55_feature_selection_composites.R
	$(RSCRIPT) $(CLS)/figures_tables/53_diagnostic_composites.R 5 7 9 10
	$(RSCRIPT) $(CLS)/figures_tables/56_three_figure_sets_tables.R
	$(RSCRIPT) $(CLS)/figures_tables/57_consensus_panel_table.R
	@test -f 10_DIAGNOSTIC_CLASSIFICATION/TABLE/diag_auc_p10_female.csv || (echo "classify did not produce diag_auc_p10_female.csv" && exit 1)

# what the 11 multi-hit probes left in the analysed matrix could have changed (see 01_DATA_PREPROCESSING/SCRIPT/04_multihit_sensitivity.R);
# reads tables of stages 03-05 and cpg_positions_450k.rds (stage 08), refits nothing; not part of `all`
multihit_check: causal
	$(RSCRIPT) $(PREP)/04_multihit_sensitivity.R

enrichment: classify
	$(RSCRIPT) $(ENR)/01_gometh_enrichment.R
	@test -f 11_FUNCTIONAL_ENRICHMENT/TABLE/enrichment_summary.csv || (echo "enrichment did not produce enrichment_summary.csv" && exit 1)

CHECK_FILES := \
  data/raw/GSE42861_series_matrix.txt.gz \
  data/raw/godmc/assoc_meta_all.csv.gz \
  data/raw/godmc/snps.csv.gz \
  data/raw/ishigaki_ra_gwas/GCST90132223_buildGRCh37.tsv.gz \
  data/raw/gse111942_external/GSE111942_RAW.tar \
  data/processed/beta_raw.rds \
  data/processed/pheno_celltype.rds \
  data/processed/traintest_split_female.rds \
  03_DIFFERENTIAL_METHYLATION/TABLE/gene_panel_interaction.csv \
  data/processed/resid_female_sva.rds \
  05_DIFFERENTIALLY_METHYLATED_REGIONS/TABLE/biomarker_panel_female.csv \
  06_WGCNA/TABLE/module_trait_female_merged10.csv \
  06_WGCNA/TABLE/wgcna_module_preservation_cross_sex.csv \
  08_MENDELIAN_RANDOMISATION/TABLE/FS_input_female.csv \
  08_MENDELIAN_RANDOMISATION/TABLE/coloc_results.csv \
  09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/TABLE/ensemble_votes_male.csv \
  09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/TABLE/nested_cv_summary.csv \
  10_DIAGNOSTIC_CLASSIFICATION/TABLE/diag_auc_p10_female.csv \
  10_DIAGNOSTIC_CLASSIFICATION/TABLE/diag_auc_p9_pooled.csv \
  11_FUNCTIONAL_ENRICHMENT/TABLE/enrichment_summary.csv

check:
	@for f in $(CHECK_FILES); do \
	  if [ -f "$$f" ]; then echo "OK       $$f"; else echo "MISSING  $$f"; fi; \
	done
	@for s in female male; do \
	  f=$$(ls 07_MODULE_DMR_CONVERGENCE/TABLE/*_module_x_dmr_common_probes_$$s.csv 2>/dev/null | head -1); \
	  if [ -n "$$f" ]; then echo "OK       $$f"; else echo "MISSING  07_MODULE_DMR_CONVERGENCE/TABLE/<top module>_module_x_dmr_common_probes_$$s.csv"; fi; \
	done
