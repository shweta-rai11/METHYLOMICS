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
#   make dmr          05  DMRcate differentially methylated regions
#   make network      06  WGCNA modules (+ consolidation), hub CpGs, cross-sex module preservation;
#                         pooled network + transcriptomics-format figure set (03-06)
#   make convergence  07  top module x DMR overlap per sex -> candidate CpGs
#   make causal       08  GoDMC cis-mQTL MR screen of all candidates (per-sex FDR -> FS_input),
#                         colocalisation, cross-ancestry MR; DMP-SVA composite summary figure
#                         (04/SCRIPT/03, run here -- see dmp_sva note above)
#   make features     09  LASSO / RF / SVM-RFE panels (+ no-MHC), Venn, nested CV, on the
#                         per-sex train/internal-test split created back in `make celltype`
#   make classify     10  six-algorithm classifiers, internal + external validation,
#                         clinical utility (nomogram/DCA), incremental value beyond cell composition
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
FEAT  := 09_FEATURE_SELECTION/SCRIPT
CLS   := 10_DIAGNOSTIC_CLASSIFICATION/SCRIPT
ENR   := 11_FUNCTIONAL_ENRICHMENT/SCRIPT

.PHONY: all setup preprocess celltype dmp dmp_sva dmr network convergence causal features classify enrichment check

all: enrichment

setup:
	$(RSCRIPT) $(PREP)/01_setup_env.R

preprocess:
	$(RSCRIPT) $(PREP)/02_load_qc.R
	@test -f data/processed/beta_raw.rds || (echo "preprocess did not produce data/processed/beta_raw.rds" && exit 1)
	$(RSCRIPT) $(PREP)/02d_qc_pca_figure.R
	$(RSCRIPT) $(PREP)/03_cohort_sex_composition_combined.R

celltype: preprocess
	$(RSCRIPT) $(CELL)/01_celltype_deconvolution.R
	@test -f data/processed/pheno_celltype.rds || (echo "celltype did not produce pheno_celltype.rds" && exit 1)
	$(RSCRIPT) $(CELL)/02_create_traintest_split.R
	@test -f data/processed/traintest_split_female.rds || (echo "celltype did not produce traintest_split_female.rds" && exit 1)

dmp: celltype
	$(RSCRIPT) $(DMP)/01_dmp_sexstratified.R
	@test -f 03_DIFFERENTIAL_METHYLATION/TABLE/gene_panel_interaction.csv || (echo "dmp did not produce gene_panel_interaction.csv" && exit 1)

dmp_sva: dmp
	$(RSCRIPT) $(SVA)/01_dmp_sva_sexstratified.R
	@test -f data/processed/resid_female_sva.rds || (echo "dmp_sva did not produce resid_female_sva.rds" && exit 1)
	$(RSCRIPT) $(SVA)/02_preprocessing_effect_figure.R
	$(RSCRIPT) $(SVA)/04_dmp_manhattan_figures.R

dmr: dmp_sva
	$(RSCRIPT) $(DMR)/01_dmr_sexstratified.R
	@test -f 05_DIFFERENTIALLY_METHYLATED_REGIONS/TABLE/biomarker_panel_female.csv || (echo "dmr did not produce biomarker_panel_female.csv" && exit 1)
	$(RSCRIPT) $(DMR)/02_dmr_manhattan_figures.R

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
	@test -f 07_MODULE_DMR_CONVERGENCE/TABLE/cyan_module_x_dmr_common_probes_male.csv || (echo "convergence did not produce cyan_module_x_dmr_common_probes_male.csv" && exit 1)

# MR screen of all candidates -> FS_input_{female,male}.csv; coloc + cross-ancestry on the prioritised set
causal: convergence
	bash $(MR)/01_extract_godmc_subset.sh
	$(RSCRIPT) $(MR)/02_mr_instrument_prep.R
	$(RSCRIPT) $(MR)/03_mr_screen.R
	$(RSCRIPT) $(MR)/04_mr_coloc.R
	$(RSCRIPT) $(MR)/05_mr_crossancestry.R
	@test -f 08_MENDELIAN_RANDOMISATION/TABLE/FS_input_female.csv || (echo "causal did not produce FS_input_female.csv" && exit 1)
	# 04_DIFFERENTIAL_METHYLATION_SVA/SCRIPT/03 lives in stage 4 by content (it
	# summarises the DMP-SVA results) but reads cpg_positions_450k.rds, which
	# 02_mr_instrument_prep.R (above) builds -- so it can only run here, after
	# that file exists, not back in the dmp_sva target.
	$(RSCRIPT) $(SVA)/03_dmp_summary_composite_figure.R

features: causal
	$(RSCRIPT) $(FEAT)/01_feature_selection.R
	$(RSCRIPT) $(FEAT)/04_feature_selection_noMHC.R
	$(RSCRIPT) $(FEAT)/02_diagnostic_panels_and_venn.R
	$(RSCRIPT) $(FEAT)/03_nested_cv.R
	@test -f 09_FEATURE_SELECTION/TABLE/ensemble_votes_male.csv || (echo "features did not produce ensemble_votes_male.csv" && exit 1)

# Run order matters: the granulocyte adjustment of the frozen internal panel
# (03) must precede every classifier fit (04-10); 11 uses the unadjusted frozen data.
classify: features
	$(RSCRIPT) $(CLS)/01_process_external_gse111942.R
	$(RSCRIPT) $(CLS)/02_process_internal_gse42861_frozen.R
	$(RSCRIPT) $(CLS)/03_celltype_adjust_internal.R
	$(RSCRIPT) $(CLS)/04_diagnostic_panel_female.R
	$(RSCRIPT) $(CLS)/05_diagnostic_panel_male.R
	$(RSCRIPT) $(CLS)/06_diagnostic_perprobe_female.R
	$(RSCRIPT) $(CLS)/07_diagnostic_perprobe_male.R
	$(RSCRIPT) $(CLS)/08_filtered_qualifying_roc.R
	$(RSCRIPT) $(CLS)/09_external_male_gse121192_exploratory.R
	$(RSCRIPT) $(CLS)/10_clinical_utility.R
	$(RSCRIPT) $(CLS)/11_incremental_value_celltype.R
	@test -f 10_DIAGNOSTIC_CLASSIFICATION/TABLE/diagnostic_panel_auc_female.csv || (echo "classify did not produce diagnostic_panel_auc_female.csv" && exit 1)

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
  07_MODULE_DMR_CONVERGENCE/TABLE/cyan_module_x_dmr_common_probes_male.csv \
  08_MENDELIAN_RANDOMISATION/TABLE/FS_input_female.csv \
  08_MENDELIAN_RANDOMISATION/TABLE/coloc_results.csv \
  09_FEATURE_SELECTION/TABLE/ensemble_votes_male.csv \
  09_FEATURE_SELECTION/TABLE/nested_cv_summary.csv \
  10_DIAGNOSTIC_CLASSIFICATION/TABLE/diagnostic_panel_auc_female.csv \
  10_DIAGNOSTIC_CLASSIFICATION/TABLE/clinical_utility_summary_female.csv \
  11_FUNCTIONAL_ENRICHMENT/TABLE/enrichment_summary.csv

check:
	@for f in $(CHECK_FILES); do \
	  if [ -f "$$f" ]; then echo "OK       $$f"; else echo "MISSING  $$f"; fi; \
	done
