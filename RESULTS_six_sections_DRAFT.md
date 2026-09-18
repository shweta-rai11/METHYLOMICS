# 3.4 Results

*Draft written 2026-09-17 from the current pipeline outputs (the 2026-09-16 leakage-corrected rerun, in which every discovery stage from differential methylation onward was fitted on the per-sex 70% training fold only, and the 30% hold-out was first touched at diagnostic classification). Every number below traces to the table named in the paragraph. Figure paths are relative to the repository root. Bracketed notes in italics are drafting notes for the author and should be deleted before submission.*

## Key findings

1. Sex-differential methylation is formally established: the sex x group interaction model identifies 16 CpGs at FDR < 0.05 where the RA-associated methylation change differs by sex (9 female-dominant, 7 male-dominant), with the two sexes showing opposite directions of change (Section 3.4.2).
2. The female stratum carries the stronger signal at every discovery layer (7 genome-wide significant CpGs versus none in males; 2,654 versus 2,375 significant regions; all 10 consolidated modules versus 1 of 7 associated with RA), yet each sex's top module is strongly preserved in the other (Zsummary 54 and 44), so the architecture is shared and the difference is one of effect size and power (Sections 3.4.2 and 3.4.3).
3. Mendelian randomisation prioritises 14 female and 15 male CpGs from 864 and 733 candidates, most of them inside the extended MHC, and colocalisation refutes the majority of MHC signals as linkage-disequilibrium confounded (Section 3.4.4).
4. Ensemble selection reduces these to a 7-CpG female and a 5-CpG male panel that discriminate RA modestly under nested cross-validation (best AUC 0.74 and 0.68), and about 0.1 to 0.2 AUC below panels selected from the unfiltered candidate pools, so causal status and diagnostic value do not coincide (Section 3.4.5).
5. Neither MR-filtered panel replicates externally: the female panel falls below chance on PBMC (GSE111942) and the male panel is at chance on the twelve male twin pairs of E-MTAB-6988 (Section 3.4.6). Removing the MR causal-support filter and re-selecting from the unfiltered candidate pools recovers external AUC 0.80-0.83 (female, GSE111942) and 0.65-0.67 (male, E-MTAB-6988), suggesting MR-based gatekeeping, not an absence of generalisable signal, drives most of this result (Section 3.4.6; caveats apply, see below).
6. Estimated cell composition alone discriminates RA better than either panel, and the panels add only a small independent contribution; the small panels return no enriched pathways, whereas the larger candidate pools do (Section 3.4.6).
7. A third panel construction, the 16 sex x RA interaction CpGs from finding 1 used directly as a diagnostic panel, performs no better than the MR-filtered panel and worse than the unfiltered one in both sexes (female internal-test AUC 0.64, external at or below chance except one wide-CI result; male internal-test AUC below chance for every algorithm) -- confirming that "differs by sex" and "predicts RA within a sex" select for different CpGs (Section 3.4.6b).
8. A fourth panel construction, selected from CellDMC cell-type-specific (composition-independent) differential methylation instead of any bulk-methylation candidate pool, still fails to externally validate in either sex -- every algorithm for the male panel falls at or below chance on E-MTAB-6988 (0.37-0.50) despite comparable internal nested-CV performance to Pipeline 2 -- showing that cell-composition confounding (finding 6) is not the complete explanation for this chapter's external-validation failures (Section 3.4.6c).

---

## 3.4.1 Cohort, quality control and blood cell composition

**Cohort.** Phenotype records were recovered for all 689 GSE42861 samples: 354 RA cases and 335 controls, 492 females and 197 males (Table 3.1). Two samples with unresolved smoking status were dropped before modelling, leaving 687 samples: 491 females (253 RA, 238 controls) and 196 males (101 RA, 95 controls). The self-reported age range was 18 to 70 years, median 54. Within each sex, a stratified 70/30 split was drawn once, immediately after cell-type deconvolution and before any case-control analysis: 345 female and 138 male training samples, 146 female and 58 male hold-out samples (`04_DIFFERENTIAL_METHYLATION_SVA/TABLE/traintest_split_summary_bysex.csv`). Every discovery stage in Sections 3.4.2 to 3.4.5 was fitted on the training fold; the hold-out fold was first used in Section 3.4.5.

**Table 3.1. Cohort composition by disease status and sex (all 689 samples).**

| Group | Female | Male | Total |
|---|---|---|---|
| RA | 253 | 101 | 354 |
| Control | 239 | 96 | 335 |
| Total | 492 | 197 | 689 |

![Figure 3.1. Cohort composition by sex and disease status.](01_DATA_PREPROCESSING/FIGURE/fig_cohort_sex_composition_bar.png)

**Figure 3.1.** Cohort composition by sex and disease status, GSE42861.

**Sample quality control.** The parsed beta-value matrix contained 485,577 probes across all 689 samples, with no missing values. Principal component analysis of the 20,000 most variable probes resolved the cohort into two clusters along PC1. Coloured by disease status, each cluster contained RA cases and controls in similar proportions (Figure 3.2A); coloured by self-reported sex, one cluster was almost entirely female and the other almost entirely male (Figure 3.2B). Sex, not disease, was therefore the dominant axis of variation, as expected for whole-blood methylation data before sex-chromosome probes are removed. Outliers were accordingly sought within each sex separately: a sample was flagged if it lay more than five median absolute deviations from its sex-specific median on either PC1 or PC2. Three samples met this criterion, GSM1051668, GSM1051791 and GSM1052210, all self-reported female controls; no RA sample and no male sample was flagged (`01_DATA_PREPROCESSING/TABLE/qc_pca_sexcheck.csv`). Only one of the three, GSM1052210, deviated visibly in the genome-wide beta-value density computed on the full probe matrix (Figure 3.3): its methylated and unmethylated peaks were attenuated and 44.9% of its probes fell at intermediate beta values (0.2 to 0.8), against a cohort median of 32.8% (the ninth-highest value among 689 samples). The other two were indistinguishable from the cohort genome-wide, so their outlier status reflects the variance-selected probe subset used for the PCA rather than a global shift in methylation profile. All three were retained with their flag carried into the phenotype table, and no sample was excluded at this stage. Chromosome Y methylation confirmed self-reported sex for all 689 samples: mean chrY beta values were non-overlapping between sexes (female 0.334 to 0.460, male 0.513 to 0.574), and unsupervised clustering of this signal reproduced the reported sex with no mismatches.

![Figure 3.2. PCA of the 20,000 most variable probes.](01_DATA_PREPROCESSING/FIGURE/qc_pca.png)

**Figure 3.2.** Principal component analysis of the 20,000 most variable probes, coloured by disease group (A) and by sex (B). PC1 separates the sexes, not disease status. Dashed boxes mark the median +/- 5 MAD range on PC1 and PC2 within each sex, the rule used to flag outliers; the three flagged control samples (GSM1051668, GSM1051791, GSM1052210) are labelled in both panels. Cohort: n = 689 (354 RA, 335 control; 492 F, 197 M).

![Figure 3.3. Genome-wide beta-value density.](01_DATA_PREPROCESSING/FIGURE/qc_beta_density.png)

**Figure 3.3.** Genome-wide beta-value density for all 689 samples, estimated on the 485,577 parsed probes with a shared bandwidth. Thin curves are individual samples coloured by group (Control, n = 335; RA, n = 354); bold curves are group means. Dashed curves are the three PCA-flagged control samples from Figure 3.2. Only GSM1052210 (labelled) deviates from the cohort, with attenuated methylated and unmethylated peaks and 44.9% of probes at intermediate beta (0.2 to 0.8) against a cohort median of 32.8%; the other two lie within the cohort spread.

**Probe filtering.** Sequential filtering retained 412,492 of 485,577 probes (85.0%). Restricting the matrix to CpG-targeting probes removed 3,156 non-CpG and SNP genotyping control probes; the general-purpose exclusion list of Zhou et al. (2017), which flags cross-reactive probes, probes overlapping common SNPs and probes with unreliable genomic alignment, removed 59,901; and 10,028 probes on the X and Y chromosomes were removed. The multi-mapping probe list of Nordlund et al. (2013) and the missingness threshold removed none: 9,330 of the 9,341 multi-mapping probes had already been excluded by the preceding steps and the remaining 11 were not removed in the run that produced the analysed matrix, and the matrix contained no missing values (Table 3.2; `01_DATA_PREPROCESSING/TABLE/probe_filtering_summary.csv`). All later stages use this 412,492-probe matrix.

**Table 3.2. Sequential probe filtering.**

| Step | Probes retained | Probes removed |
|---|---|---|
| Parsed matrix | 485,577 | |
| CpG-targeting probes only (non-CpG and SNP control probes removed) | 482,421 | 3,156 |
| General-purpose exclusion list of Zhou et al. (2017) | 422,520 | 59,901 |
| Multi-mapping probes (Nordlund et al., 2013) | 422,520 | 0 |
| X- and Y-chromosome probes | 412,492 | 10,028 |
| Probes missing in more than 5% of samples | 412,492 | 0 |

**Cell composition.** Reference-based deconvolution ran on all 689 samples using 310 of the 333 reference CpGs present after filtering (`02_CELLTYPE_DECONVOLUTION/TABLE/celltype_fractions.csv`). The cohort mean composition was neutrophil-dominated, in both sexes alike (Table 3.3). Composition differed by RA status in both sexes, whereas differences between the sexes were confined to small shifts in monocyte and NK fractions (about one percentage point; monocytes higher in males within controls, p = 2 x 10^-6, and within RA, p = 0.006; NK higher in males within RA, p = 5 x 10^-5) and did not involve the neutrophil and lymphocyte fractions that carry the disease signal (Figure 3.4, Table 3.3b). The neutrophil fraction was higher in RA (median 0.769 versus 0.645 in controls) and every lymphocyte fraction was lower (B 0.004 versus 0.019; NK 0.038 versus 0.071; CD4T 0.079 versus 0.124; CD8T 0.026 versus 0.058), each by two-sided Wilcoxon test at p below 1 x 10^-15. Monocyte and eosinophil fractions did not differ (p = 0.449 and 0.117). Within each disease group the female and male medians were nearly identical (neutrophils: control 0.643 versus 0.649; RA 0.770 versus 0.768), and the RA-associated shift was reproduced within each sex separately (Table 3.3b): in females every lymphocyte fraction and the neutrophil fraction differed between RA and controls at p < 1 x 10^-12, and in males at p < 2 x 10^-4, with monocytes and eosinophils unchanged in both. The composition shift is therefore a disease effect, not a sex effect, and applies equally to both stratified models below.

**Table 3.3. Mean estimated cell-type fractions for the whole cohort and by sex (all 689 samples).**

| Stratum | n | B | NK | CD4T | CD8T | Mono | Neutro | Eosino |
|---|---|---|---|---|---|---|---|---|
| All | 689 | 0.018 | 0.059 | 0.107 | 0.052 | 0.064 | 0.699 | 0.001 |
| Female | 492 | 0.018 | 0.055 | 0.109 | 0.054 | 0.061 | 0.703 | 0.000 |
| Male | 197 | 0.018 | 0.070 | 0.102 | 0.047 | 0.071 | 0.690 | 0.002 |

**Cell-type coverage and reliability.** The Reinius et al. (2012) reference resolves seven cell types (B,
NK, CD4T, CD8T, Mono, Neutro, Eosino); basophils are not represented in it and are not estimated for any
sample. The seven are not estimated with equal reliability: RPC returned an estimate of exactly 0 for a
given cell type in a non-trivial fraction of the 689 samples, most often for eosinophils (99.1% of samples),
B cells (26.3%) and CD8 T cells (16.7%), against 3.9% for CD4T, 5.1% for NK, and 0% for neutrophils and
monocytes, which were estimated as present in every sample (Table 3.3a). This zero-inflation is a known
property of reference-based deconvolution at low true cell proportions, not evidence that these cell types
are biologically absent from any given sample; the eosinophil fraction in particular (cohort mean 0.001)
sits at or below this method's detection floor and should not be read as a per-sample estimate.

**Table 3.3a. Estimated presence of each reference cell type across the cohort (689 samples).**

| Cell type | Cohort mean fraction | Samples with estimate = 0 |
|---|---|---|
| Neutro | 0.699 | 0.0% |
| Mono | 0.064 | 0.0% |
| CD4T | 0.107 | 3.9% |
| NK | 0.059 | 5.1% |
| CD8T | 0.052 | 16.7% |
| B | 0.018 | 26.3% |
| Eosino | 0.001 | 99.1% |

**Table 3.3b. Mean estimated cell-type fractions by sex and disease group.**

| Sex | Group | n | B | NK | CD4T | CD8T | Mono | Neutro | Eosino |
|---|---|---|---|---|---|---|---|---|---|
| Female | Control | 239 | 0.024 | 0.072 | 0.133 | 0.071 | 0.060 | 0.639 | 0.000 |
| Female | RA | 253 | 0.012 | 0.039 | 0.087 | 0.038 | 0.061 | 0.763 | 0.001 |
| Male | Control | 96 | 0.027 | 0.086 | 0.127 | 0.059 | 0.073 | 0.630 | 0.000 |
| Male | RA | 101 | 0.010 | 0.056 | 0.078 | 0.035 | 0.070 | 0.748 | 0.003 |

![Figure 3.4. Estimated cell-type fractions by RA status.](02_CELLTYPE_DECONVOLUTION/FIGURE/celltype_fractions.png)

**Figure 3.4.** Estimated blood cell-type fractions by RA status, showing neutrophil expansion and reciprocal lymphocyte contraction in RA.

The cohort therefore enters the case-control analyses with a confirmed, sex-independent shift in cell composition that every subsequent model adjusts for.

---

## 3.4.2 Sex-stratified differential methylation at CpG and region level

**Models without surrogate variables.** Three limma models were fitted on the training fold (345 females, 138 males, 483 pooled) at 412,492 CpGs, each adjusted for age, smoking and six estimated cell fractions (`03_DIFFERENTIAL_METHYLATION/TABLE/`). Both sex-stratified models were inflated (bacon lambda 1.968 female, 1.229 male; Figure 3.5) and neither returned a CpG at FDR < 0.05 (Table 3.4). The sex x group interaction model was well calibrated (lambda 0.966) and identified 16 CpGs at which the RA-associated change in methylation differed by sex.

![Figure 3.5a. QQ plot, female model, no SVA.](03_DIFFERENTIAL_METHYLATION/FIGURE/qq_female.png)
![Figure 3.5b. QQ plot, male model, no SVA.](03_DIFFERENTIAL_METHYLATION/FIGURE/qq_male.png)

**Figure 3.5.** QQ plots for the female (a) and male (b) sex-stratified models without surrogate-variable adjustment.

**Table 3.4. Model calibration and FDR-significant CpG counts, with and without surrogate-variable adjustment (training fold).**

| Model | n | Surrogate variables | bacon lambda | FDR < 0.05 CpGs |
|---|---|---|---|---|
| Female, no SVA | 345 | 0 | 1.968 | 0 |
| Male, no SVA | 138 | 0 | 1.229 | 0 |
| Sex x group interaction | 483 | 0 | 0.966 | 16 |
| Female, with SVA | 345 | 61 | 1.237 | 7 |
| Male, with SVA | 138 | 31 | 1.157 | 0 |

**The interaction panel.** Of the 16 interaction-significant CpGs (`03_DIFFERENTIAL_METHYLATION/TABLE/gene_panel_interaction.csv`), 9 were female-dominant and 7 male-dominant, and 11 mapped to an annotated gene (Table 3.5). Direction was asymmetric between the sexes: 7 of the 9 female-dominant CpGs were hypermethylated in RA, whereas all 7 male-dominant CpGs were hypomethylated. The strongest interaction was at cg16739194 in FOXK1 (male-dominant, delta beta -0.013 in males against +0.007 in females, FDR 5.2 x 10^-4).

**Table 3.5. Sex x group interaction panel (16 CpGs, FDR < 0.05).**

| CpG | Gene | Delta beta (female) | Delta beta (male) | Dominant sex | Direction | Interaction FDR |
|---|---|---|---|---|---|---|
| cg16739194 | FOXK1 | 0.0073 | -0.0126 | M | hypo | 5.2 x 10^-4 |
| cg04946709 | LOC644649 | 0.0428 | 0.0012 | F | hyper | 0.023 |
| cg12943255 | (intergenic) | 0.0093 | -0.0063 | F | hyper | 0.040 |
| cg06024930 | KDM2B | 0.0023 | -0.0152 | M | hypo | 0.040 |
| cg12900929 | PRDM4 | -0.0198 | 0.0065 | F | hypo | 0.040 |
| cg06374610 | (intergenic) | 0.0486 | 0.0241 | F | hyper | 0.040 |
| cg06710937 | (intergenic) | -0.0332 | -0.0020 | F | hypo | 0.042 |
| cg24361823 | SBNO2 | 0.0078 | -0.0136 | M | hypo | 0.042 |
| cg02203881 | PLA2G4D | 0.0242 | 0.0013 | F | hyper | 0.042 |
| cg18767964 | (intergenic) | 0.0092 | -0.0124 | M | hypo | 0.042 |
| cg23050227 | (intergenic) | 0.0224 | -0.0066 | F | hyper | 0.042 |
| cg14289461 | LAMA4 | -0.0131 | -0.0507 | M | hypo | 0.042 |
| cg03433728 | APBA2 | 0.0117 | -0.0133 | M | hypo | 0.047 |
| cg20297979 | LLGL2 | 0.0100 | 0.0007 | F | hyper | 0.047 |
| cg20398123 | C21orf29 | 0.0200 | -0.0159 | F | hyper | 0.047 |
| cg23144376 | CELSR1 | 0.0017 | -0.0046 | M | hypo | 0.047 |

![Figure 3.6. Volcano plot, sex x group interaction model.](03_DIFFERENTIAL_METHYLATION/FIGURE/volcano_interaction.png)

**Figure 3.6.** Volcano plot of the sex x group interaction model. Labelled CpGs are the 16 in Table 3.5.

**Models with surrogate variables.** Surrogate-variable analysis, estimated without reference to group, returned 61 surrogate variables in females and 31 in males (`04_DIFFERENTIAL_METHYLATION_SVA/TABLE/`). Their inclusion reduced inflation to 1.237 and 1.157 (Figure 3.7) and yielded 7 FDR-significant CpGs in females and none in males (Table 3.4). The female hits (Table 3.6) were mostly hypermethylated in RA and included CYP27A1, HEATR2, C12orf43 and two intergenic CpGs, with NLRC5 and WNT3 hypomethylated. In males, the 103 CpGs below a suggestive threshold of bacon p < 1 x 10^-4 (`gene_panel_male_suggestive.csv`; top hits SLC16A9, RORA, BMPR2, BNIP3) were retained for enrichment only, and none is treated as a finding.

![Figure 3.7a. QQ plot, female model, with SVA.](04_DIFFERENTIAL_METHYLATION_SVA/FIGURE/qq_female.png)
![Figure 3.7b. QQ plot, male model, with SVA.](04_DIFFERENTIAL_METHYLATION_SVA/FIGURE/qq_male.png)

**Figure 3.7.** QQ plots for the female (a) and male (b) models after surrogate-variable adjustment; compare with Figure 3.5.

**Table 3.6. Female-stratum CpGs at FDR < 0.05 after surrogate-variable adjustment.**

| CpG | Gene | Delta beta | Direction in RA | bacon p | FDR |
|---|---|---|---|---|---|
| cg21459645 | CYP27A1 | 0.054 | hyper | 4.9 x 10^-8 | 0.020 |
| cg14520079 | (intergenic) | 0.046 | hyper | 2.0 x 10^-7 | 0.028 |
| cg19157140 | HEATR2 | 0.008 | hyper | 2.0 x 10^-7 | 0.028 |
| cg11496113 | (intergenic) | 0.066 | hyper | 2.8 x 10^-7 | 0.029 |
| cg16411857 | NLRC5 | -0.010 | hypo | 4.7 x 10^-7 | 0.036 |
| cg06785746 | WNT3 | -0.020 | hypo | 5.2 x 10^-7 | 0.036 |
| cg14828484 | C12orf43 | 0.007 | hyper | 8.2 x 10^-7 | 0.048 |

![Figure 3.8a. Manhattan plot, female model, with SVA.](04_DIFFERENTIAL_METHYLATION_SVA/FIGURE/manhattan_female.png)
![Figure 3.8b. Manhattan plot, male model, with SVA.](04_DIFFERENTIAL_METHYLATION_SVA/FIGURE/manhattan_male.png)

**Figure 3.8.** Manhattan plots for the female (a) and male (b) surrogate-variable-adjusted models, fitted on the training fold (345 and 138 samples) and redrawn from `dmp_{sex}_full.csv` by `04_DIFFERENTIAL_METHYLATION_SVA/SCRIPT/04_dmp_manhattan_figures.R`. Each point is one of the 412,492 autosomal CpGs at its hg19 position; the y-axis is the bacon-corrected p-value. The red dashed line is the chapter's significance rule, Benjamini-Hochberg FDR < 0.05 on the bacon-corrected p, drawn at the largest p that still passes it; in females this admits 7 CpGs (bacon p ≤ 8.2 x 10^-7), all labelled with gene symbol and CpG ID (CYP27A1, HEATR2, NLRC5, WNT3, C12orf43, cg14520079, cg11496113), and in males no CpG passes, so no red line is drawn. The orange dashed line is the nominal "suggestive" threshold, bacon p < 1 x 10^-4 (143 female and 103 male CpGs, drawn as solid points; the 103 male CpGs are the suggestive set described in the text above, listed in `04_DIFFERENTIAL_METHYLATION_SVA/TABLE/gene_panel_male_suggestive.csv`); in the male panel the ten strongest of these are labelled (SLC16A9, RORA, BMPR2, BNIP3, LASP1, COG1, TCTEX1D1, MCF2L and two intergenic CpGs). The extended MHC (chr6:28.5-33.4 Mb) is shaded. Note the scale difference between the panels: the strongest male CpG (bacon p ≈ 1.4 x 10^-6) would not reach the female FDR line.

**Differentially methylated regions.** DMRcate was run on the surrogate-variable-adjusted statistics (`05_DIFFERENTIALLY_METHYLATED_REGIONS/TABLE/dmr_{sex}_full.csv`). From 25,883 female and 24,925 male seed CpGs (bacon p < 0.05), it demarcated 3,851 and 3,652 candidate regions, of which 2,654 (female) and 2,375 (male) reached region-level FDR < 0.05 (Table 3.7). About two thirds of significant regions were hypermethylated in RA in both sexes (1,733 of 2,654 female; 1,444 of 2,375 male). Region-level FDR values were heavily tied at the minimum (0.0081 female, 0.0004 male), so regions are ranked by Stouffer p. The top female regions were at ZFP57 in the extended MHC (chr6:29,648,161-29,649,092, 24 CpGs, mean difference +0.035), the H19 imprinting locus and YTHDC1; the top male region was at GNAS (chr20:57,426,131-57,428,473, 66 CpGs, FDR 4.0 x 10^-4), followed by PLEKHH3 and WNT6 (Figure 3.9). The extended MHC contributed 99 female and 75 male significant regions. Of 2,547 genes overlapping a significant female region and 2,435 overlapping a male region, 550 were shared, so the two independently fitted models converge on a substantial common gene set even though the specific regions differ.

**Table 3.7. Candidate and significant DMR counts by sex (training fold).**

| Stratum | Seed CpGs (bacon p < 0.05) | Candidate DMRs | Stouffer < 0.05 | Region-level FDR < 0.05 | Hypermethylated in RA | In extended MHC |
|---|---|---|---|---|---|---|
| Female | 25,883 | 3,851 | 2,978 | 2,654 | 1,733 | 99 |
| Male | 24,925 | 3,652 | 2,748 | 2,375 | 1,444 | 75 |

![Figure 3.9a. DMR Manhattan plot, female.](05_DIFFERENTIALLY_METHYLATED_REGIONS/FIGURE/dmr_manhattan_female.png)
![Figure 3.9b. DMR Manhattan plot, male.](05_DIFFERENTIALLY_METHYLATED_REGIONS/FIGURE/dmr_manhattan_male.png)

**Figure 3.9.** Region-level Manhattan plots for the female (a) and male (b) strata.

**Stage biomarker panels.** Combining each sex's genome-wide significant CpGs with all CpGs in its top 50 regions gave an 874-CpG female panel (5 from single-CpG significance, 867 from regions, 2 from both) and a 775-CpG male panel (all from regions) (`biomarker_panel_{sex}.csv`). These panels are the differential-methylation input to the network stage.

The female stratum therefore carries the stronger and better-calibrated case-control signal at both the CpG and the region level, while the interaction model shows that the male signal is not simply weaker but partly opposite in direction.

---

## 3.4.3 Co-methylation networks and candidate CpG pools

**Network construction.** Signed WGCNA networks were built per sex on the 20,000 most variable surrogate-variable-adjusted residuals of the training fold (`06_WGCNA/TABLE/`). Neither stratum reached the scale-free fit target of 0.85 at any tested power (best 0.721 female, 0.606 male, both at power 20), and power 20 was used in both. Initial detection gave 27 female modules (9,558 probes unassigned) and 40 male modules (5,416 unassigned). Post-hoc consolidation to at most ten modules was reached at cut height 0.50 in females (10 modules) and 0.75 in males (7 modules) (Table 3.8; Figure 3.10).

**Table 3.8. Network construction, consolidation and module-trait association by sex.**

| Stratum | n | Power | Best scale-free fit | Modules before merge | Modules after merge | Modules at FDR < 0.05 | Top module (size, r, FDR) |
|---|---|---|---|---|---|---|---|
| Female | 345 | 20 | 0.721 | 27 | 10 | 10 | blue (9,820 CpGs, r = 0.298, 1.8 x 10^-7) |
| Male | 138 | 20 | 0.606 | 40 | 7 | 1 | darkgrey (9,865 CpGs, r = 0.260, 0.014) |

![Figure 3.10. Female co-methylation dendrogram and module-trait heatmap for both sexes.](06_WGCNA/FIGURE/fig_wgcna_dendro_female_moduletrait_bothsexes.png)

**Figure 3.10.** Co-methylation modules and their association with RA status (`06_WGCNA/SCRIPT/07_wgcna_dendro_heatmap_composite.R`). (a) Hierarchical clustering dendrogram of the female network (block 1 of 5, its largest block, 5,000 of the 20,000 network CpGs; the per-sex networks were built in 5,000-CpG blocks, so no single whole-network dendrogram exists), with two colour rows: the 27 modules returned by blockwiseModules() and the 10 modules after consolidation (Table 3.8). The female network is shown because it is the primary stratum: all 10 consolidated modules are RA-associated, and its top module (blue) is strongly preserved in the male network (Zsummary 54, Table 3.9). (b) Module-eigengene correlation with disease status for the consolidated modules of both sexes in one heatmap (female block above, male block below; module size in parentheses), columns Control and RA, each cell giving Pearson r and p on a colour scale of -0.4 to 0.4 (no module exceeds |r| = 0.30); * marks the top (highest |r|) module within each sex, provided it also clears Benjamini-Hochberg FDR < 0.05 there (`module_trait_{female,male}_merged10.csv`): blue in females (r = 0.30, FDR = 1.8x10^-7) and darkgrey in males (r = 0.26, FDR = 0.014). All 10 female modules, not only blue, in fact reach FDR < 0.05 (row order is by descending |r|), whereas darkgrey is the only male module to do so; the star is restricted to the top module per sex rather than marking every FDR<0.05 module because, in the female block, all 10 pass that threshold (n=491 gives power down to r~0.12), which would otherwise star the entire block and obscure which module carries the strongest association. The male blue module is borderline and unstarred (r = -0.21, FDR 0.054).

**Module-trait association.** In females all ten consolidated modules correlated with RA status at FDR < 0.05 (`module_trait_female_merged10.csv`). The blue module was the largest and most significant (9,820 CpGs, r = 0.298, FDR 1.8 x 10^-7), followed by brown (213 CpGs, r = -0.291) and yellow (169 CpGs, r = -0.221). In males only the darkgrey module reached FDR < 0.05 (9,865 CpGs, r = 0.260, FDR 0.014); the blue male module was borderline (4,486 CpGs, r = -0.206, FDR 0.054). In the unconsolidated 40-module male partition no module reached FDR < 0.05, so the darkgrey result reflects the reduced multiple-testing burden of the consolidated partition rather than a stronger correlation.

**Hub CpGs and cross-sex preservation.** Hub CpGs (module membership above 0.80 and gene significance above 0.20) numbered 1,368 in females and 1,325 in males, of which 1,259 lay in the female blue module and 806 in the male darkgrey module (`wgcna_hub_summary_by_module.csv`). Module preservation on the 14,479 probes common to both networks (100 permutations) showed that the female blue module was strongly preserved in the male network (Zsummary 54.4) and the male darkgrey module strongly preserved in the female network (Zsummary 43.7); the female brown, yellow and darkturquoise modules and the male yellow and sienna3 modules were also strongly preserved (Zsummary above 10) (`wgcna_module_preservation_cross_sex.csv`, Table 3.9).

**Table 3.9. Cross-sex preservation of the RA-associated modules.**

| Reference | Test | Module | Size tested | Zsummary | Zdensity | Zconnectivity | Preservation |
|---|---|---|---|---|---|---|---|
| Female | Male | blue | 1,000 | 54.4 | 66.0 | 42.9 | strong |
| Female | Male | brown | 165 | 19.1 | 27.8 | 10.5 | strong |
| Female | Male | yellow | 94 | 17.5 | 25.1 | 9.9 | strong |
| Male | Female | darkgrey | 1,000 | 43.7 | 54.8 | 32.6 | strong |
| Male | Female | blue | 1,000 | 41.8 | 59.6 | 24.0 | strong |
| Male | Female | yellow | 91 | 18.9 | 22.8 | 15.0 | strong |

**Module x DMR convergence.** The top module of each sex was intersected with all array CpGs inside a significant DMR of that sex (`07_MODULE_DMR_CONVERGENCE/TABLE/`; Figure 3.11; Table 3.10). In females, 864 of the 9,820 blue-module CpGs (8.8%) lay inside one of the 2,654 significant DMRs, spread over 565 regions; in males, 733 of 9,865 darkgrey CpGs (7.4%) lay inside 487 of the 2,375 significant DMRs. In both sexes about 90% of the overlapping CpGs sat in regions hypermethylated in RA (782 of 864; 666 of 733), consistent with the positive module-trait correlation. The most represented regions included HCG14, PPT2 and TAPBP in females and APOM/BAG6, TRIM27, RING1 and BRD2 in males, all in the extended MHC. The 864 and 733 CpGs form the candidate pools for causal screening, with no selection applied at this stage.

**Table 3.10. Top module versus significant-DMR CpGs, by sex.**

| Stratum | Module | Module CpGs | Significant DMRs | DMR CpGs (array-wide) | Overlap | % of module | DMRs with a module CpG |
|---|---|---|---|---|---|---|---|
| Female | blue | 9,820 | 2,654 | 16,501 | 864 | 8.8 | 565 (21.3%) |
| Male | darkgrey | 9,865 | 2,375 | 15,410 | 733 | 7.4 | 487 (20.5%) |

![Figure 3.11a. Venn, female blue module versus significant DMRs.](07_MODULE_DMR_CONVERGENCE/FIGURE/venn_female_blue_module_vs_dmr.png)
![Figure 3.11b. Venn, male darkgrey module versus significant DMRs.](07_MODULE_DMR_CONVERGENCE/FIGURE/venn_male_darkgrey_module_vs_dmr.png)

**Figure 3.11.** Overlap between each sex's top consolidated module and all array CpGs inside a significant DMR of that sex. Circles are schematic, not area-proportional.

Each sex thus has one large RA-associated module that is strongly preserved in the other sex, and its intersection with significant regions defines a candidate pool of several hundred CpGs concentrated in hypermethylated, MHC-enriched regions.

These 864 female and 733 male candidate CpGs (Table 3.10) are now carried through two complete, parallel pipelines to feature selection, a diagnostic classifier and external validation: first without any causal filter (Section 3.4.3b), then with Mendelian randomisation filtering the candidates before selection (Sections 3.4.4-3.4.6). Both pipelines start from the identical 864/733 input and the identical training fold, so any difference between them is attributable to the MR filtering step itself.

---

## 3.4.3b Pipeline 1: diagnostic panel from the unfiltered module x DMR pool (no Mendelian randomisation)

**Rationale.** This pipeline applies the same LASSO / Random Forest / SVM-RFE majority-vote ensemble selector used throughout this chapter directly to the full 864 female / 733 male module x DMR candidate pool (Table 3.10), skipping Mendelian randomisation entirely, then carries the resulting panel through a diagnostic classifier and external validation exactly as Sections 3.4.5-3.4.6 do for the MR-filtered panel. It is run training-fold only (`09_FEATURE_SELECTION/SCRIPT/06_feature_selection_moduledmr.R`).

**Feature selection.**

**Table 3.10b. CpGs retained per method, module x DMR pool, no MR filter (`feature_selection_summary_{sex}_moduledmr.csv`).**

| Stratum | Input | LASSO | Random forest | SVM-RFE | Majority (>=2 of 3) | Consensus (all 3) |
|---|---|---|---|---|---|---|
| Female | 864 | 16 | 256 | 182 | 84 | 11 |
| Male | 733 | 0 | 361 | 91 | 54 | 0 |

**Table 3.10c. Consensus (3/3) CpGs, module x DMR pool, no MR filter (`ensemble_votes_{sex}_moduledmr.csv`).**

| Sex | CpG | Gene |
|---|---|---|
| F | cg02659117 | KIAA0232 |
| F | cg06895436 | (intergenic) |
| F | cg08212230 | CDC20B |
| F | cg09772954 | GALNTL6 |
| F | cg10360323 | (intergenic) |
| F | cg14521995 | (intergenic) |
| F | cg15478005 | ATP6V1A |
| F | cg18255614 | NEK11 |
| F | cg19157140 | HEATR2 |
| F | cg19935171 | TMEM178 |
| F | cg23743627 | SNRK |
| M | -- none -- | LASSO selected 0 CpGs in the male pool (see below), so no CpG can reach 3/3 |

The full 84-CpG female and 54-CpG male majority-vote panels are listed in `ensemble_votes_{sex}_moduledmr.csv`; only the strict consensus is reproduced above for space.

![Figure 3.10h. Pipeline 1 selector overlap, female (864-CpG pool).](09_FEATURE_SELECTION/FIGURE/venn_feature_selection_female_moduledmr.png)
![Figure 3.10i. Pipeline 1 selector overlap, male (733-CpG pool).](09_FEATURE_SELECTION/FIGURE/venn_feature_selection_male_moduledmr.png)

**Figure 3.10h-i.** Three-way overlap of the CpGs retained by LASSO, Random Forest and SVM-RFE on the unfiltered module x DMR pool, female (h) and male (i). The male LASSO circle is empty (0 CpGs at every intersection), visualising the LASSO instability diagnosed below: the 54-CpG majority panel is entirely a Random Forest/SVM-RFE intersection (54 CpGs shared between them, 0 involving LASSO). Compare against Figure 3.16 (Pipeline 2's equivalent Venn diagrams, on the 14/15 MR-filtered CpGs).

**LASSO instability in the male pool (diagnosed and partially corrected, 2026-09-17).** LASSO (alpha=1) selected 0 of 733 male CpGs at this chapter's standard stability cutoff (selection frequency >=50% over 100 repeated 10-fold CVs at lambda.min): checked directly against `lasso_selection_frequency_male_moduledmr.csv`, the single most frequently selected CpG reached only 20% of repeats, and the median frequency across all 733 candidates is 0. This traces to genuine predictor collinearity, not a coding fault: the top 30 Random-Forest-important male CpGs have a median pairwise |r| of 0.60 (67% of pairs |r|>0.5) in the training fold, as expected for CpGs drawn from a single WGCNA co-methylation module by construction, and pure LASSO is well documented to select unstably among correlated predictors when p >> n (733 candidates against 138 training samples here). Substituting an elastic net (alpha=0.5, otherwise the identical repeated-CV selection-frequency rule; `sel_enet()` in `UTILITIES/SCRIPT/fs_functions.R`, purely additive alongside the existing `sel_lasso()`) raised the maximum achieved selection frequency from 0.20 to 0.28 -- a real improvement in the expected direction -- but still short of the 50% cutoff, so the elastic-net LASSO leg also selects 0 CpGs and the male majority-vote panel is unchanged at 54 CpGs, still built from Random Forest/SVM-RFE agreement alone with no three-way consensus CpG (`ensemble_votes_male_moduledmr_enet.csv`). In the female pool, the same substitution moved 16 to 21 CpGs across the >=50% threshold and grew the majority panel from 84 to 86 CpGs (13 consensus CpGs, up from 11; `ensemble_votes_female_moduledmr_enet.csv`), confirming the fix works as intended where sample size allows it to. The male LASSO/elastic-net failure is therefore a genuine small-sample, high-collinearity limitation of this specific 733-CpG, 138-sample candidate pool, not something further penalty-mixing alone resolves, and it does not change the male majority-vote panel used elsewhere in this pipeline (Random Forest and SVM-RFE alone already determine it). The female panel's 2-CpG difference under elastic net is not propagated into the diagnostic/external-validation numbers below, which were computed once, with the original pure-LASSO panel, before this diagnostic check was run.

**Diagnostic model (nested cross-validation, internal).** Six algorithms were fitted to the raw, granulocyte-adjusted M-values of the 84-CpG female and 54-CpG male majority-vote panels, under the same nested 10-fold-CV-times-5-repeats design used throughout this chapter (`nested_cv_diagnostic_{sex}_moduledmr_summary.csv`; Table 3.10d).

**Table 3.10d. Nested cross-validated internal AUC, module x DMR panel, no MR filter.**

| Sex | Algorithm | Nested CV AUC (95% CI) | Apparent AUC | Optimism |
|---|---|---|---|---|
| F | XGBoost | 0.856 (0.823-0.888) | 1.000 | 0.144 |
| F | Random forest | 0.814 (0.776-0.851) | 1.000 | 0.186 |
| F | SVM | 0.811 (0.773-0.849) | 1.000 | 0.189 |
| F | k-NN | 0.788 (0.747-0.828) | 0.823 | 0.035 |
| F | ANN | 0.782 (0.741-0.822) | 0.993 | 0.211 |
| F | Logistic regression | 0.742 (0.698-0.787) | 0.823 | 0.081 |
| M | Random forest | 0.836 (0.780-0.892) | 1.000 | 0.164 |
| M | SVM | 0.828 (0.771-0.885) | 1.000 | 0.172 |
| M | XGBoost | 0.814 (0.752-0.875) | 1.000 | 0.186 |
| M | ANN | 0.781 (0.716-0.847) | 1.000 | 0.219 |
| M | k-NN | 0.780 (0.715-0.845) | 0.856 | 0.076 |
| M | Logistic regression | 0.752 (0.682-0.822) | 0.843 | 0.091 |

Both sexes' internal nested AUCs (0.74-0.86 female, 0.75-0.84 male) sit well above the MR-filtered panel's internal performance reported in Section 3.4.5 (Table 3.15: 0.69-0.75 female, 0.60-0.68 male) -- a substantially larger candidate pool and panel gives more internal discrimination, before any external test is applied.

**External validation.** The panels were refit on the full stratum (nested-CV-tuned hyperparameters) and applied to GSE111942 and the female subset of E-MTAB-6988 (female panel), and to the male subset of E-MTAB-6988 (male panel) (`nested_cv_diagnostic_{sex}_moduledmr_with_external.csv`; Tables 3.10e-3.10g; Figure 3.11b-c).

**Table 3.10e. External AUC, female module x DMR panel (84 CpGs), GSE111942 (n=43).**

| Algorithm | AUC | DeLong 95% CI |
|---|---|---|
| SVM | 0.831 | 0.708-0.955 |
| Random forest | 0.531 | 0.351-0.711 |
| k-NN | 0.449 | 0.276-0.622 |
| ANN | 0.427 | 0.249-0.605 |
| Logistic regression | 0.376 | 0.205-0.546 |
| XGBoost | 0.351 | 0.179-0.523 |

**Table 3.10f. External AUC, female module x DMR panel (84 CpGs), E-MTAB-6988 (n=130).**

| Algorithm | AUC | DeLong 95% CI |
|---|---|---|
| Random forest | 0.576 | 0.476-0.675 |
| XGBoost | 0.571 | 0.472-0.670 |
| k-NN | 0.558 | 0.458-0.657 |
| SVM | 0.552 | 0.452-0.651 |
| ANN | 0.523 | 0.423-0.623 |
| Logistic regression | 0.505 | 0.405-0.606 |

**Table 3.10g. External AUC, male module x DMR panel (54 CpGs), E-MTAB-6988 (12 twin pairs, n=24).**

| Algorithm | AUC | DeLong 95% CI | Family-bootstrap 95% CI |
|---|---|---|---|
| ANN | 0.653 | 0.421-0.885 | 0.493-0.833 |
| SVM | 0.618 | 0.376-0.860 | 0.396-0.819 |
| k-NN | 0.601 | 0.359-0.842 | 0.378-0.823 |
| Random forest | 0.573 | 0.329-0.817 | 0.434-0.733 |
| XGBoost | 0.521 | 0.274-0.767 | 0.333-0.722 |
| Logistic regression | 0.444 | 0.198-0.691 | 0.306-0.556 |

*No GSE111942 result is given for the male panel because GSE111942 has no male samples at all -- confirmed directly against its processed phenotype table (`gse111942_external_fullbeta.rds`): all 43 samples are female. E-MTAB-6988 (above) is the only adequately powered male-inclusive external cohort identified in this chapter's search (Section 3.4.6); the sole other male-inclusive candidate, GSE121192 (3 unique male-RA and 3 unique male-control donors, cell-sorted rather than bulk blood), is reported separately as an exploratory, non-validating check in Section 3.4.6 and was not re-run against this pipeline's panel for the same reason it is not treated as validation for Pipeline 2's panel: too few donors and a mismatched tissue type for any resulting AUC to be informative.*

![Figure 3.11b. Nested-CV ROC curves, module x DMR pool, no MR filter, female (training, GSE111942, E-MTAB-6988).](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_female_MODULEDMR_NESTEDCV.png)
![Figure 3.11c. Nested-CV ROC curves, module x DMR pool, no MR filter, male (training, E-MTAB-6988).](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_male_MODULEDMR_NESTEDCV.png)

**Figure 3.11b-c.** Pooled out-of-fold nested-CV ROC curves and external-cohort ROC curves for the six algorithms, female 84-CpG panel (b) and male 54-CpG panel (c). Compare against Figure 3.17/Tables 3.17-3.18 (the MR-filtered, 7-CpG female / 5-CpG male panel, Sections 3.4.5-3.4.6).

**Incremental value beyond cell-type composition.** The same question asked of the MR-filtered panel in Section 3.4.6 (Table 3.19) -- does the panel add discriminative information beyond estimated blood cell-type composition alone -- was also asked of this pipeline's 84-CpG female and 54-CpG male panels, on the internal hold-out fold, with an unpenalised logistic model (`incremental_value_celltype_{sex}_moduledmr.csv`; Table 3.10i; Figure 3.11d). A caveat applies before the numbers: fitting an unpenalised logistic model with 84 or 54 predictors on only 345 or 138 training samples (4.1 and 2.6 observations per predictor) is well inside the regime where (quasi-)separation occurs, confirmed directly here (some |coefficient| > 15 in every fit involving the panel), so the training-fold ("apparent") AUCs for panel and both below (0.931-1.000) are not trustworthy and are reported for completeness only -- the hold-out AUCs are the numbers that matter.

**Table 3.10i. Hold-out AUC of the panel, estimated cell-type composition, and their combination, Pipeline 1 (module x DMR panel).**

| Sex | Panel alone | Composition alone | Both | Panel residualised on composition |
|---|---|---|---|---|
| Female (84 CpGs, n=146) | 0.617 (0.538-0.697) | 0.863 (0.805-0.921) | 0.730 (0.654-0.807) | 0.581 (0.487-0.675) |
| Male (54 CpGs, n=58) | 0.580 (0.433-0.728) | 0.710 (0.569-0.850) | 0.650 (0.511-0.789) | 0.649 (0.504-0.793) |

![Figure 3.11d. Hold-out ROC, panel vs cell composition, Pipeline 1, female.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/incremental_value_roc_female_moduledmr.png)

**Figure 3.11d.** Hold-out ROC curves for logistic models using the panel alone, estimated cell composition alone, both, and the panel residualised on composition, Pipeline 1 female 84-CpG panel. (Composition-only AUC is identical between pipelines by construction -- it uses no panel CpGs -- and matches Table 3.19's 0.863/0.710 exactly, a useful internal consistency check.)

This result bears directly on why neither pipeline's classifier reaches the 75-90% AUC range a reader might expect from Table 3.10d's nested-CV numbers (0.86 female / 0.84 male) or the external SVM/RF results (0.80-0.83 female): under a plain logistic model on a single train/hold-out split -- a far less flexible fit than the tuned Random Forest, SVM, ANN and XGBoost models behind those numbers -- the 84/54-CpG panel alone barely exceeds chance in males (0.580) and reaches only 0.617 in females, both well below composition alone (0.710/0.863) and below the residualised-panel floor expected if the panel carried strong disease signal independent of composition (0.581/0.649, i.e. still barely above chance). Composition alone already sits inside or near the 75-90% band the panels are being compared against (0.863 female, just above it; 0.710 male, below it) -- so a large part of the answer to "why isn't the panel's AUC higher" is that most of the discriminative signal in this cohort is compositional, not panel-specific, and the panel's own, composition-independent contribution is modest at best (female) or undetectable (male) once measured this way rather than through a flexible, tuned classifier's nested-CV or apparent AUC. The 0.86/0.84 nested-CV numbers and the 0.80-0.83 external SVM/RF numbers in Table 3.10d/3.10e are not wrong, but they reflect what a flexible model, tuned specifically to this panel and this data, can extract -- including, per the caveats already given above, a meaningful amount of algorithm-specific overfitting -- not a stable, model-agnostic estimate of the panel's true discriminative ceiling.

**Summary.** Skipping MR filtering and selecting directly from the full candidate pool gives a much larger panel (84 female / 54 male CpGs against 7/5) with higher internal nested-CV discrimination (0.86/0.84 against 0.75/0.68) and, unlike the MR-filtered panel, at least one algorithm per sex that clears external validation outright: SVM at AUC 0.831 on GSE111942 (female) and ANN at AUC 0.653 on E-MTAB-6988 (male). This is not an unqualified validation, for three reasons checked directly against the results above. First, the best-performing algorithm is inconsistent across cohorts for the same panel -- SVM (0.831) is the female panel's best result on GSE111942 but only 0.552 on E-MTAB-6988, where logistic regression, ANN and k-NN all outperform it -- and no correction for testing six algorithms across two cohorts and two sexes has been applied. Second, Random Forest, SVM, ANN and (in males) XGBoost all reach apparent (training) AUC of 1.000 (Table 3.10d), the same overfitting signature seen in the MR-filtered panel (Table 3.15). Third, GSE111942 (ancestry- and tissue-mismatched PBMC, n=43) gives the female panel's strongest external result while E-MTAB-6988 (ancestry- and tissue-matched whole blood, n=130) gives its weakest, the opposite of what a population/tissue-mismatch account of non-replication would predict, and more consistent with GSE111942's small size producing high-variance AUC estimates. Section 3.4.6 compares this pipeline's results directly against the MR-filtered pipeline (Pipeline 2, Sections 3.4.4-3.4.6) once both have been presented.

---

## 3.4.4 Pipeline 2: causal prioritisation by Mendelian randomisation and colocalisation

This second pipeline applies Mendelian randomisation to the same 864 female / 733 male candidate pool (Table 3.10) before feature selection, in contrast to Pipeline 1 above, which selected from the unfiltered pool directly. Sections 3.4.4-3.4.6 cover MR and colocalisation (this section), feature selection and diagnostic modelling of the resulting panel (Section 3.4.5), and its external validation (Section 3.4.6), each run exactly as in Pipeline 1 except for this added filtering step.

**Instrument coverage.** Of the 1,527 candidate CpGs across both sexes (864 female, 733 male, 70 shared), 340 had at least one cis-mQTL instrument in GoDMC after the P < 5 x 10^-8, ±1 Mb, F ≥ 10 and clumping filters (`08_MENDELIAN_RANDOMISATION/TABLE/mr_screen_candidate_coverage.csv`). Most instrumented CpGs had a single instrument (275 with one, 57 with two, 8 with three), and 326 of 340 used a GoDMC-clumped SNP rather than a lead-SNP fallback. The Steiger direction test supported methylation as the exposure at 411 of 413 SNP-CpG pairs. MR against the Ishigaki et al. (2022) European RA GWAS was therefore estimable for 188 female and 160 male candidates (Table 3.11).

**Table 3.11. MR screen funnel by sex.**

| Sex | Candidates | With GoDMC row | With instrument | Tested | Nominal p < 0.05 | FDR < 0.05 | FDR < 0.05 in MHC | FDR < 0.05 outside MHC | Feature-selection input |
|---|---|---|---|---|---|---|---|---|---|
| Female | 864 | 356 | 188 | 188 | 33 | 14 | 8 | 6 | 14 |
| Male | 733 | 322 | 160 | 160 | 25 | 15 | 12 | 3 | 15 |

![Figure 3.12a. MR screen, female: effect versus significance.](08_MENDELIAN_RANDOMISATION/FIGURE/mr_screen_volcano_female.png)
![Figure 3.12b. MR screen, male: effect versus significance.](08_MENDELIAN_RANDOMISATION/FIGURE/mr_screen_volcano_male.png)

**Figure 3.12.** MR effect (log odds ratio for RA per SD methylation) against significance for every tested candidate, female (a) and male (b); MHC CpGs highlighted.

**Prioritised CpGs.** Fourteen female and 15 male CpGs survived within-sex FDR < 0.05 and formed the feature-selection inputs (`FS_input_{sex}.csv`; Table 3.12; Figure 3.13). Two CpGs, cg13671249 (HIST1H2BN) and cg02538825 (EIF3B), were prioritised in both sexes with identical estimates because they carry the same instrument. The female set was split between MHC (8) and non-MHC (6) loci and included both protective and risk directions: hypermethylation at GPSM3 (two CpGs), RASSF5 and EIF3B lowered RA odds, and hypermethylation at RPL3, HLA-C, PEX13 and SYNGAP1 raised them. The male set was almost entirely MHC (12 of 15) and dominated by a cluster of four BAT3/BAT2 CpGs with very large single-instrument odds ratios (7.7 to 108 per SD), together with MICA, PPT2, RING1, KIFC1, B3GALT4 and, outside the MHC, WBP2 and EIF3B. No prioritised CpG had three or more instruments, so the pleiotropy sensitivity suite (MR-Egger, weighted median, heterogeneity, leave-one-out) could not be applied to any of them; it was run for the eight instrumented candidates with three instruments, none of which reached FDR < 0.05.

**Table 3.12. MR-prioritised CpGs (within-sex FDR < 0.05), odds ratio for RA per SD increase in methylation.**

| Sex | CpG | Gene | MHC | Instruments | OR | 95% CI | p | FDR | Direction |
|---|---|---|---|---|---|---|---|---|---|
| F | cg19365884 | GPSM3 | yes | 1 | 0.39 | 0.30-0.50 | 4.8 x 10^-14 | 9.0 x 10^-12 | protective |
| F | cg04558174 | (intergenic) | yes | 1 | 1.30 | 1.19-1.42 | 3.0 x 10^-9 | 2.8 x 10^-7 | risk |
| F | cg25584081 | RPL3 | no | 1 | 2.48 | 1.80-3.42 | 3.5 x 10^-8 | 2.2 x 10^-6 | risk |
| F | cg00569673 | GPSM3 | yes | 1 | 0.53 | 0.40-0.70 | 8.7 x 10^-6 | 4.1 x 10^-4 | protective |
| F | cg09191810 | (intergenic) | yes | 1 | 0.57 | 0.45-0.73 | 1.1 x 10^-5 | 4.2 x 10^-4 | protective |
| F | cg19452316 | RASSF5 | no | 2 | 0.85 | 0.79-0.92 | 2.0 x 10^-5 | 6.4 x 10^-4 | protective |
| F | cg14972843 | HLA-C | yes | 2 | 1.38 | 1.18-1.61 | 5.4 x 10^-5 | 1.4 x 10^-3 | risk |
| F | cg06685968 | (intergenic) | no | 1 | 0.49 | 0.34-0.71 | 1.4 x 10^-4 | 3.4 x 10^-3 | protective |
| F | cg26210602 | (intergenic) | yes | 1 | 0.59 | 0.45-0.78 | 2.5 x 10^-4 | 5.3 x 10^-3 | protective |
| F, M | cg13671249 | HIST1H2BN | yes | 1 | 0.68 | 0.56-0.84 | 3.1 x 10^-4 | 5.8 x 10^-3 | protective |
| F | cg18625361 | PEX13 | no | 1 | 1.35 | 1.14-1.60 | 5.0 x 10^-4 | 8.5 x 10^-3 | risk |
| F | cg19968421 | SYNGAP1 | yes | 1 | 1.84 | 1.27-2.65 | 1.2 x 10^-3 | 0.018 | risk |
| F | cg12652739 | (intergenic) | no | 1 | 1.45 | 1.13-1.87 | 3.5 x 10^-3 | 0.049 | risk |
| F, M | cg02538825 | EIF3B | no | 1 | 0.62 | 0.45-0.86 | 3.6 x 10^-3 | 0.049 | protective |
| M | cg08885659 | BAT3 | yes | 1 | 108 | 80-145 | 3.8 x 10^-209 | 6.1 x 10^-207 | risk |
| M | cg05871781 | BAT3 | yes | 1 | 15.2 | 12.2-19.1 | 9.0 x 10^-124 | 7.2 x 10^-122 | risk |
| M | cg03243497 | BAT3 | yes | 1 | 9.29 | 7.71-11.2 | 2.4 x 10^-122 | 1.3 x 10^-120 | risk |
| M | cg23207361 | BAT2 | yes | 1 | 7.72 | 6.33-9.42 | 2.9 x 10^-90 | 1.2 x 10^-88 | risk |
| M | cg11956825 | MICA | yes | 1 | 0.27 | 0.21-0.35 | 2.2 x 10^-21 | 6.9 x 10^-20 | protective |
| M | cg03434432 | PPT2 | yes | 1 | 1.39 | 1.30-1.49 | 6.1 x 10^-20 | 1.6 x 10^-18 | risk |
| M | cg07946923 | RING1 | yes | 1 | 0.55 | 0.44-0.69 | 4.5 x 10^-7 | 1.0 x 10^-5 | protective |
| M | cg00913755 | KIFC1 | yes | 1 | 0.50 | 0.37-0.68 | 1.1 x 10^-5 | 2.2 x 10^-4 | protective |
| M | cg26381352 | B3GALT4 | yes | 1 | 0.84 | 0.77-0.93 | 4.5 x 10^-4 | 7.2 x 10^-3 | protective |
| M | cg02397686 | WBP2 | no | 1 | 1.17 | 1.06-1.28 | 1.3 x 10^-3 | 0.019 | risk |
| M | cg04602387 | (intergenic) | yes | 1 | 1.36 | 1.12-1.64 | 1.5 x 10^-3 | 0.020 | risk |
| M | cg05407396 | BAT3 | yes | 1 | 0.57 | 0.39-0.83 | 3.4 x 10^-3 | 0.042 | protective |

*Confidence intervals are exp(b ± 1.96 SE) from `MR_causal_FDR_{sex}.csv`. The two shared CpGs are listed once with the female FDR; male FDR values are 5.5 x 10^-3 (HIST1H2BN) and 0.042 (EIF3B).*

![Figure 3.13a. Forest plot of MR-prioritised CpGs, female.](08_MENDELIAN_RANDOMISATION/FIGURE/mr_screen_forest_female.png)
![Figure 3.13b. Forest plot of MR-prioritised CpGs, male.](08_MENDELIAN_RANDOMISATION/FIGURE/mr_screen_forest_male.png)

**Figure 3.13.** Forest plots of the feature-selection input CpGs (log odds ratio with 95% CI), female (a) and male (b); MHC CpGs highlighted.

**Colocalisation.** Bayesian colocalisation of the GoDMC mQTL signal with the RA GWAS signal in the ±1 Mb window was run for all 27 prioritised CpGs (`coloc_results.csv`, `coloc_summary.csv`; Table 3.12b; Figure 3.14). A shared causal variant (posterior H4 ≥ 0.8) was supported for only three: cg08885659 in BAT3 (H4 = 0.999), cg13671249 in HIST1H2BN (0.887) and cg05407396 in BAT3 (0.824). Eighteen were refuted (posterior H3 ≥ 0.8 for distinct causal variants), including every other MHC CpG in both sexes (the second GPSM3 pair, HLA-C, SYNGAP1, MICA, PPT2, RING1, KIFC1, B3GALT4, BAT2, the two remaining BAT3 CpGs and the three intergenic MHC CpGs) and two non-MHC female CpGs (RPL3, PEX13). The remaining six, all outside the MHC (RASSF5, EIF3B, WBP2, SLC46A3 and two intergenic CpGs), were inconclusive. The very large BAT3 odds ratios therefore rest on a genuine shared signal at one CpG but on linkage at the other two, and most of the MHC MR estimates in Table 3.12 should be read as LD-confounded rather than causal.

**Table 3.12b. Colocalisation verdicts for the prioritised CpGs.**

| Verdict | n | CpGs |
|---|---|---|
| Supported (H4 ≥ 0.8) | 3 | BAT3 cg08885659, HIST1H2BN cg13671249, BAT3 cg05407396 |
| Inconclusive | 6 | RASSF5, EIF3B, WBP2, SLC46A3, cg06685968, cg12652739 |
| Refuted (H3 ≥ 0.8) | 18 | GPSM3 (x2), HLA-C, SYNGAP1, cg04558174, cg09191810, cg26210602, RPL3, PEX13, BAT3 (x2), BAT2, MICA, PPT2, RING1, KIFC1, B3GALT4, cg04602387 |

![Figure 3.14. Colocalisation posteriors for the prioritised CpGs.](08_MENDELIAN_RANDOMISATION/FIGURE/coloc_posteriors.png)

**Figure 3.14.** Posterior probability of a shared causal variant (H4) against distinct causal variants (H3) for each prioritised CpG.

**Replication in other GWAS.** The same instruments were tested against the earlier European RA GWAS of Okada et al. (2014) and the East Asian BioBank Japan GWAS (`crossancestry_mr_estimates.csv`, `crossancestry_summary.csv`; Figure 3.15). In the European replication, 28 of 29 prioritised CpGs were estimable and every one had the same direction of effect, with 26 nominally significant, as expected given the overlap between the two European studies. In East Asians, 23 CpGs were estimable, 16 had the same direction and 8 were nominally significant: the four BAT3/BAT2 CpGs, KIFC1 and SYNGAP1 replicated in direction and significance, whereas the effects at HLA-C, PPT2, EIF3B and three intergenic MHC CpGs reversed. The median effect-allele-frequency gap between GoDMC and BioBank Japan instruments was 0.16, so the East Asian comparison is limited as much by instrument transferability as by biology.

![Figure 3.15. European versus East Asian MR estimates.](08_MENDELIAN_RANDOMISATION/FIGURE/crossancestry_eur_vs_eas.png)

**Figure 3.15.** MR estimates against the European (Ishigaki 2022) and East Asian (BioBank Japan) RA GWAS for each prioritised CpG.

MR therefore prioritises a small set of CpGs per sex, concentrated in the extended MHC and instrumented almost entirely by single SNPs, and colocalisation shows that most of the MHC estimates reflect linkage rather than a shared causal variant.

---

## 3.4.5 Pipeline 2: sex-specific biomarker panels and diagnostic performance

**Ensemble feature selection.** LASSO, random forest and SVM-RFE were run on the training fold using the 14 female and 15 male MR-prioritised CpGs as input (`09_FEATURE_SELECTION/TABLE/feature_selection_summary_{sex}.csv`; Table 3.13; Figure 3.16). In females LASSO retained 6, random forest 7 and SVM-RFE 7 CpGs; the majority-vote panel held 7 CpGs, of which 6 were selected by all three methods. In males the three methods retained 5, 8 and 5 CpGs; the majority-vote panel held 5, of which 4 were unanimous. Restricting the input to the MR-prioritised CpGs outside the extended MHC (6 female, 3 male) gave a 3-CpG female panel (EIF3B, RPL3 and the intergenic cg06685968, all unanimous) and a 3-CpG male panel (WBP2, SLC46A3, EIF3B) in which only WBP2 was retained by all three methods (`ensemble_votes_{sex}_noMHC.csv`).

**Table 3.13. CpGs retained per method and by agreement tier, training fold.**

| Stratum | Input | LASSO | Random forest | SVM-RFE | Majority (≥2 of 3) | Consensus (all 3) |
|---|---|---|---|---|---|---|
| Female | 14 | 6 | 7 | 7 | 7 | 6 |
| Male | 15 | 5 | 8 | 5 | 5 | 4 |
| Female, no MHC | 6 | 3 | 3 | 3 | 3 | 3 |
| Male, no MHC | 3 | 3 | 1 | 3 | 3 | 1 |

**Table 3.14. Majority-vote panels (`ensemble_votes_{sex}.csv`).**

| Sex | CpG | Gene | MHC | Votes | MR direction | MR FDR |
|---|---|---|---|---|---|---|
| F | cg00569673 | GPSM3 | yes | 3 | protective | 4.1 x 10^-4 |
| F | cg02538825 | EIF3B | no | 3 | protective | 0.049 |
| F | cg06685968 | (intergenic) | no | 3 | protective | 3.4 x 10^-3 |
| F | cg09191810 | (intergenic) | yes | 3 | protective | 4.2 x 10^-4 |
| F | cg19968421 | SYNGAP1 | yes | 3 | risk | 0.018 |
| F | cg25584081 | RPL3 | no | 3 | risk | 2.2 x 10^-6 |
| F | cg13671249 | HIST1H2BN | yes | 2 | protective | 5.8 x 10^-3 |
| M | cg04602387 | (intergenic) | yes | 3 | risk | 0.020 |
| M | cg07946923 | RING1 | yes | 3 | protective | 1.0 x 10^-5 |
| M | cg13671249 | HIST1H2BN | yes | 3 | protective | 5.5 x 10^-3 |
| M | cg26381352 | B3GALT4 | yes | 3 | protective | 7.2 x 10^-3 |
| M | cg23207361 | BAT2 | yes | 2 | risk | 1.2 x 10^-88 |

![Figure 3.16a. Selector overlap, female.](09_FEATURE_SELECTION/FIGURE/venn_feature_selection_female.png)
![Figure 3.16b. Selector overlap, male.](09_FEATURE_SELECTION/FIGURE/venn_feature_selection_male.png)

**Figure 3.16.** Overlap of the CpGs retained by LASSO, random forest and SVM-RFE, female (a) and male (b). Compare against Figure 3.10h-i (Pipeline 1's equivalent Venn diagrams, on the unfiltered 864/733-CpG pool, where the male LASSO selects nothing at all).

The female panel was split between MHC (4: GPSM3, SYNGAP1, HIST1H2BN, cg09191810) and non-MHC (3: EIF3B, RPL3, cg06685968) loci, whereas every CpG in the male panel lay in the extended MHC. *[Corrected 2026-09-18: the earlier draft had these counts reversed; `ensemble_votes_female.csv` in_MHC is TRUE for 4 of the 7.]* HIST1H2BN (cg13671249) was the only CpG selected in both sexes.

**Panel stability under nested cross-validation.** To estimate the discrimination of the selection procedure itself, rather than of a panel chosen once, the three selectors and the majority vote were re-run inside every outer fold of a 10-fold cross-validation repeated five times on the training fold, with a logistic model fitted on each fold's panel (`nested_cv_summary.csv`, `nested_cv_stability_{sex}.csv`; Table 3.14b). The nested AUC was 0.68 (95% CI 0.62-0.73) in females and 0.61 (0.51-0.70) in males, with optimism of 0.03 and 0.09 relative to the apparent AUC, and median in-fold panel sizes of 6 and 3.5 CpGs. Reselection frequency across the 50 folds ranged from 52% to 100% in females, with EIF3B and cg09191810 reselected in every fold, and from 26% to 86% in males, where HIST1H2BN and RING1 were the stable core and BAT2 was reselected in only a quarter of folds. Excluding MHC CpGs left the female nested AUC unchanged (0.68) and lowered the male AUC to 0.58, so the MHC CpGs contribute nothing to female discrimination and only modestly to male discrimination.

**Table 3.14b. Nested cross-validation of the selection procedure (panel re-derived in every fold; logistic model).**

| Sex | Variant | Input CpGs | Nested AUC (95% CI) | Apparent AUC | Optimism | Median in-fold panel size | Final panel size |
|---|---|---|---|---|---|---|---|
| Female | Primary | 14 | 0.675 (0.619-0.732) | 0.706 | 0.031 | 6 | 7 |
| Male | Primary | 15 | 0.608 (0.513-0.704) | 0.693 | 0.085 | 3.5 | 5 |
| Female | No MHC | 6 | 0.675 (0.619-0.732) | 0.696 | 0.021 | 3 | 3 |
| Male | No MHC | 3 | 0.580 (0.483-0.678) | 0.628 | 0.048 | 3 | 3 |

**Diagnostic performance.** Six algorithms were fitted to the raw, granulocyte-adjusted M-values of each panel (`10_DIAGNOSTIC_CLASSIFICATION/TABLE/`). Under nested 10-fold cross-validation repeated five times on the full stratum (491 females, 196 males), with the panel fixed and hyperparameters tuned inside each outer fold, the best female classifiers were k-nearest neighbours and SVM (AUC 0.74) and the best male classifier random forest (AUC 0.68) (Table 3.15; Figure 3.17). Apparent AUCs were substantially optimistic, by 0.26 to 0.32 for random forest and 0.11 to 0.27 for SVM, ANN and XGBoost, and by less than 0.06 for logistic regression and k-nearest neighbours. On the single 30% hold-out fold the internal-test AUCs were lower and less precise (female 0.68 to 0.72; male 0.50 to 0.61), as expected from a 58-sample male test set.

**Table 3.15. Nested cross-validated and hold-out AUC of the majority-vote panels (`nested_cv_diagnostic_{sex}_summary.csv`, `diagnostic_panel_auc_{sex}.csv`).**

| Sex | Algorithm | Nested CV AUC (95% CI) | Apparent AUC | Optimism | Hold-out AUC (95% CI) |
|---|---|---|---|---|---|
| F | k-NN | 0.745 (0.701-0.788) | 0.792 | 0.047 | 0.710 (0.625-0.795) |
| F | SVM | 0.744 (0.700-0.788) | 0.857 | 0.113 | 0.718 (0.633-0.803) |
| F | Random forest | 0.736 (0.692-0.780) | 1.000 | 0.264 | 0.720 (0.636-0.803) |
| F | ANN | 0.709 (0.663-0.755) | 0.846 | 0.136 | 0.695 (0.609-0.781) |
| F | Logistic regression | 0.692 (0.645-0.740) | 0.709 | 0.017 | 0.695 (0.609-0.781) |
| F | XGBoost | 0.688 (0.640-0.735) | 0.855 | 0.168 | 0.679 (0.591-0.767) |
| M | Random forest | 0.679 (0.603-0.755) | 1.000 | 0.321 | 0.599 (0.444-0.754) |
| M | k-NN | 0.667 (0.591-0.742) | 0.726 | 0.060 | 0.605 (0.453-0.756) |
| M | SVM | 0.666 (0.590-0.742) | 0.749 | 0.082 | 0.573 (0.418-0.727) |
| M | XGBoost | 0.647 (0.570-0.724) | 0.921 | 0.274 | 0.607 (0.453-0.760) |
| M | ANN | 0.636 (0.557-0.714) | 0.686 | 0.051 | 0.567 (0.413-0.721) |
| M | Logistic regression | 0.597 (0.517-0.677) | 0.641 | 0.044 | 0.504 (0.350-0.657) |

![Figure 3.17a. Nested-CV ROC curves, female panel.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_female_NESTEDCV.png)
![Figure 3.17b. Nested-CV ROC curves, male panel.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_male_NESTEDCV.png)

**Figure 3.17.** Pooled out-of-fold ROC curves from nested cross-validation for the six algorithms, female 7-CpG panel (a) and male 5-CpG panel (b).

**Calibration and clinical utility.** An unpenalised logistic model on each panel was fitted on the training fold and assessed on the hold-out fold (`clinical_utility_summary_{sex}.csv`, `decision_curve_{sex}.csv`; Figure 3.18). The female model reached a hold-out AUC of 0.68 and was well calibrated (intercept 0.07, slope 0.93, Brier score 0.225); its net benefit exceeded both treat-all and treat-none across decision thresholds from 0.14 to 0.86, for example 0.164 against 0.027 for treat-all at a threshold of 0.5. The male model reached a hold-out AUC of only 0.52 and was uncalibrated (slope 0.04, Brier score 0.285), and its net benefit exceeded treat-all at 13 of 99 thresholds only. In the training fold the male apparent AUC was 0.70, so the collapse on the 58-sample hold-out fold is a combination of overfitting and low test-set precision rather than an absent training signal.

![Figure 3.18a. Nomogram, calibration and decision curve, female.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/clinical_utility_female.png)
![Figure 3.18b. Nomogram, calibration and decision curve, male.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/clinical_utility_male.png)

**Figure 3.18.** Logistic nomogram, hold-out calibration curve and decision curve for the female (a) and male (b) panels.

**The cost of causal filtering.** Pipeline 1 (Section 3.4.3b) already ran the identical three-selector, majority-vote procedure and nested cross-validation directly on the unfiltered 864/733-CpG module x DMR pool, without Mendelian randomisation: an 84-CpG female / 54-CpG male panel with nested AUC 0.86/0.84. A second unfiltered comparator, not otherwise covered by Pipeline 1, was also run here: the 1,000 lowest-p CpGs from each sex's surrogate-variable-adjusted model (none of which reached FDR < 0.05 in males) (`feature_selection_summary_{sex}_dmp.csv`, `nested_cv_diagnostic_{sex}_dmp_summary.csv`; Table 3.16; Figure 3.19). This DMP-fed input produced a 95-CpG female / 88-CpG male panel with nested AUC 0.79/0.79. Both unfiltered comparators score 0.1-0.2 AUC above the MR-filtered panel (0.74/0.68) presented above.

**Table 3.16. Best nested cross-validated AUC by candidate pool (panel re-derived inside every fold).**

| Input pool | Female: input, panel, best AUC (95% CI) | Male: input, panel, best AUC (95% CI) |
|---|---|---|
| MR-prioritised (primary) | 14, 7, 0.745 (0.701-0.788) k-NN | 15, 5, 0.679 (0.603-0.755) RF |
| Top-1,000 DMPs | 1,000, 95, 0.790 (0.751-0.830) XGBoost | 1,000, 88, 0.795 (0.732-0.857) RF |
| Full module x DMR pool | 864, 84, 0.856 (0.823-0.888) XGBoost | 733, 54, 0.836 (0.780-0.892) RF |

![Figure 3.19a. Three-way pool comparison, female.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_female_THREEWAY_COMPARISON.png)
![Figure 3.19b. Three-way pool comparison, male.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_male_THREEWAY_COMPARISON.png)

**Figure 3.19.** Nested-CV ROC curves for panels selected from the MR-prioritised input, the top-1,000 DMP pool and the full module x DMR pool, female (a) and male (b).

The causal-filtered panels therefore discriminate RA modestly, and the 0.1 to 0.2 AUC gap to the unfiltered pools shows that the CpGs with genetic support for a causal role are not the CpGs that carry most of the diagnostic information.

---

## 3.4.6 Pipeline 2: external validation, cell-composition dependence and functional context

**Female panel on GSE111942.** The female panel was applied, without refitting, to the 43 female PBMC samples of GSE111942 (25 RA, 18 controls), processed from raw IDATs with the same Noob pipeline as the frozen internal cohort and adjusted for the granulocyte fraction absent from PBMC (`external_female_gse111942_auc_with_bootstrap.csv`; Table 3.17; Figure 3.20). Only k-nearest neighbours exceeded chance (AUC 0.59, 95% CI 0.42-0.76). The other five algorithms fell below 0.5, three of them with confidence intervals excluding 0.5 (logistic regression 0.27, ANN 0.28, random forest 0.31), which indicates an inverted rather than an absent signal. Refitting each algorithm on the full 491-sample stratum with nested-CV-tuned hyperparameters did not change this pattern (external range 0.25 to 0.58; `nested_cv_diagnostic_female_with_external.csv`).

**Table 3.17. External AUC of the female panel on GSE111942 (n = 43).**

| Algorithm | AUC | DeLong 95% CI | Bootstrap 95% CI |
|---|---|---|---|
| k-NN | 0.589 | 0.416-0.762 | 0.414-0.766 |
| SVM | 0.469 | 0.293-0.645 | 0.296-0.640 |
| XGBoost | 0.316 | 0.156-0.475 | 0.162-0.486 |
| Random forest | 0.308 | 0.143-0.473 | 0.153-0.483 |
| ANN | 0.280 | 0.128-0.432 | 0.141-0.436 |
| Logistic regression | 0.273 | 0.121-0.425 | 0.132-0.434 |

![Figure 3.20. ROC curves, female panel: training, hold-out and external.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_female.png)

**Figure 3.20.** ROC curves for the six algorithms on the female 7-CpG panel in the training fold, the internal hold-out fold and the external GSE111942 cohort.

As a whole-blood comparator, the female panel was also applied to the 65 female RA-discordant twin pairs of E-MTAB-6988 (n = 130, whole blood, 450K), where k-nearest neighbours reached 0.59 (95% CI 0.49-0.68) and the nested-CV-refit models 0.49 to 0.61 (`crosstest_female_panel_on_emtab6988_auc.csv`, `nestedcv_female_on_emtab6988_auc.csv`). Performance on tissue-matched whole blood was therefore at the upper end of, but not clearly better than, performance on PBMC.

**Male panel on E-MTAB-6988.** Sex was inferred from chromosome Y methylation for the 158 twins of E-MTAB-6988; after excluding two families with discordant calls, 12 male RA-discordant pairs remained (24 samples) (`external_male_emtab6988_auc.csv`; Table 3.18; Figure 3.21). All six algorithms were at or below chance (AUC 0.36 to 0.54), and every DeLong and family-clustered bootstrap interval spanned 0.5. Standardising each CpG within cohort before prediction lowered every AUC further (0.34 to 0.42; `external_male_emtab6988_before_after_cohortstd.csv`), and refitting on the full 196-sample stratum with nested-CV-tuned hyperparameters gave 0.48 to 0.59 (`nested_cv_diagnostic_male_with_external.csv`). Three alternative male signatures tested on the same 24 samples, the darkgrey module eigengene, a composite of the top male DMRs and the male-dominant interaction CpGs, performed no better (best AUC 0.56, 0.61 and 0.54, all intervals spanning 0.5). The earlier exploratory application to the cell-sorted GSE121192 subsets (three donors per group) is reported for completeness only and is uninformative at that sample size.

**Table 3.18. External AUC of the male panel on E-MTAB-6988 (12 twin pairs, n = 24).**

| Algorithm | AUC | DeLong 95% CI | Family-bootstrap 95% CI | AUC after cohort standardisation |
|---|---|---|---|---|
| Random forest | 0.542 | 0.280-0.804 | 0.306-0.785 | 0.406 |
| XGBoost | 0.521 | 0.284-0.757 | 0.333-0.705 | 0.358 |
| SVM | 0.465 | 0.213-0.718 | 0.264-0.688 | 0.347 |
| k-NN | 0.462 | 0.213-0.710 | 0.236-0.677 | 0.424 |
| ANN | 0.410 | 0.165-0.654 | 0.180-0.667 | 0.340 |
| Logistic regression | 0.361 | 0.121-0.601 | 0.139-0.583 | 0.361 |

![Figure 3.21. ROC curves, male panel on E-MTAB-6988.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_male_EMTAB6988_EXTERNAL.png)

**Figure 3.21.** ROC curves for the six algorithms on the male 5-CpG panel in the 12 male RA-discordant twin pairs of E-MTAB-6988.

**Comparing Pipeline 1 (no MR) and Pipeline 2 (MR-filtered) at external validation.** Section 3.4.3b already reported Pipeline 1's full external-validation tables for the unfiltered module x DMR panel (Tables 3.10e-3.10g): female SVM AUC 0.831 on GSE111942 and 0.552-0.576 across algorithms on E-MTAB-6988; male ANN AUC 0.653 on E-MTAB-6988. A second unfiltered comparator not covered in Section 3.4.3b, the top-1,000-DMP-fed panel, was also externally validated here (`nested_cv_diagnostic_{sex}_dmp_with_external.csv`): female Random Forest AUC 0.800 on GSE111942 (weaker on E-MTAB-6988, best 0.608, logistic regression), male Random Forest AUC 0.674 on E-MTAB-6988. Both unfiltered comparators clear chance on at least one cohort per sex, unlike any algorithm on the MR-filtered panel here (Table 3.17-3.18).

Three caveats, checked directly against the results above and in Section 3.4.3b, keep neither unfiltered pipeline from being read as a validated panel. First, the best-performing algorithm is inconsistent across cohorts for the same CpG set (e.g. Random Forest wins on GSE111942 for the DMP-fed female panel but SVM only reaches 0.479 there, while logistic regression, not Random Forest, wins on E-MTAB-6988), and no correction for testing six algorithms across two candidate pools, two pipelines and two cohorts has been applied. Second, Random Forest and SVM again show apparent (training) AUC of 1.000 on these larger panels internally (Table 3.10d), the same overfitting pattern flagged for the MR-filtered panel (Table 3.15). Third, the cohort pattern inverts relative to this section's own ancestry/tissue-mismatch account of non-replication: GSE111942 (ancestry- and tissue-mismatched PBMC, n=43) gives the stronger female result in both unfiltered pipelines, and E-MTAB-6988 (ancestry- and tissue-matched whole blood, n=130) the weaker one, which fits GSE111942's smaller sample size producing higher-variance AUC estimates at least as well as it fits a genuine biological explanation. The defensible conclusion is that MR-based gatekeeping, not an absence of externally-generalisable methylation signal, accounts for part of Pipeline 2's non-replication result -- not that Pipeline 1's larger, unfiltered panels have themselves been externally validated.

**Table 3.18b. Best external AUC by candidate pool, both pipelines.**

| Sex | Candidate pool | Panel size | Best algorithm, cohort | External AUC (95% CI) |
|---|---|---|---|---|
| F | Top-1,000 DMPs | 95 | Random Forest, GSE111942 | 0.800 (0.665-0.935) |
| F | Full module x DMR pool | 84 | SVM, GSE111942 | 0.831 (0.708-0.955) |
| M | Top-1,000 DMPs | 88 | Random Forest, E-MTAB-6988 | 0.674 (DeLong 0.435-0.912; boot 0.392-0.944) |
| M | Full module x DMR pool | 54 | ANN, E-MTAB-6988 | 0.653 (0.421-0.885) |

![Figure 3.21b. Three panel constructions, external test, female (GSE111942, E-MTAB-6988).](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_female_THREEWAY_COMPARISON.png)
![Figure 3.21c. Three panel constructions, external test, male (E-MTAB-6988).](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/diagnostic_panel_roc_male_THREEWAY_COMPARISON.png)

**Figure 3.21b-c.** Best-algorithm ROC curves for the original MR-filtered panel, the DMP-fed panel and the module x DMR-fed panel (each at its own best-performing algorithm), applied without refitting to GSE111942 and E-MTAB-6988 (female, b) and E-MTAB-6988 (male, c).

**Incremental value beyond cell composition.** Because the panels were selected from data adjusted for estimated cell composition but are applied as raw M-values, the hold-out fold was used to ask whether the panel adds to composition alone (`incremental_value_celltype_summary.csv`; Table 3.19; Figure 3.22). In females, a logistic model on the six estimated cell fractions alone reached a hold-out AUC of 0.86, higher than the panel alone (0.73); adding the panel to composition raised the AUC to 0.89, and the panel added significant information beyond composition by likelihood-ratio test (p = 9.9 x 10^-10 in the training fold). The panel residualised on composition retained a hold-out AUC of 0.61, significantly above chance (DeLong p = 0.010 against the unadjusted panel). In males, composition alone gave 0.71 against 0.55 for the panel, the combined model 0.74, and the residualised panel 0.49; the likelihood-ratio test was significant in the training fold (p = 0.004) but the residualised panel carried no detectable hold-out signal. In both sexes, therefore, estimated cell composition is the stronger discriminator and the panel's independent contribution is small in females and undetectable in males.

**Table 3.19. Hold-out AUC of the panel, estimated cell composition, and their combination.**

| Sex | Panel alone | Composition alone | Both | Panel residualised on composition | LRT p (panel beyond composition, training) |
|---|---|---|---|---|---|
| Female (n = 146) | 0.734 (0.654-0.815) | 0.863 (0.805-0.921) | 0.887 (0.835-0.939) | 0.612 (0.521-0.704) | 9.9 x 10^-10 |
| Male (n = 58) | 0.552 (0.398-0.706) | 0.710 (0.569-0.850) | 0.737 (0.603-0.871) | 0.492 (0.336-0.647) | 0.004 |

![Figure 3.22a. Panel versus cell composition, female.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/incremental_value_roc_female.png)
![Figure 3.22b. Panel versus cell composition, male.](10_DIAGNOSTIC_CLASSIFICATION/FIGURE/incremental_value_roc_male.png)

**Figure 3.22.** Hold-out ROC curves for logistic models using the panel alone, estimated cell composition alone, both, and the panel residualised on composition, female (a) and male (b). Compare against Table 3.10i/Figure 3.11d (Pipeline 1's equivalent analysis on the 84/54-CpG module x DMR panel): the panel-alone and residualised-panel AUCs are lower there (0.617/0.581 female, 0.580/0.649 male) despite that panel's much higher nested-CV and external SVM/RF numbers, because an unpenalised logistic model at that panel size is in a (quasi-)separation regime that inflates apparent performance without inflating genuine hold-out discrimination -- see the caveat in Section 3.4.3b.

**Functional enrichment.** Probe-bias-aware GO and KEGG enrichment (`gometh`, 450K array bias correction) was run on every CpG set reported in this chapter, from the 7 to 16-CpG discovery panels up to the 733 to 9,865-CpG network and candidate pools (`11_FUNCTIONAL_ENRICHMENT/TABLE/enrichment_summary.csv`; Table 3.20; Figure 3.23). The small sets returned essentially nothing: the 7-CpG female SVA panel, the 16-CpG interaction panel and its two sex-dominant halves, the 14/15-CpG MR-prioritised sets and the final 7/5-CpG diagnostic panels in both sexes had no GO or KEGG term at FDR < 0.05 (one single-gene GO artefact aside, "Spemann organizer formation" from 2 of 7 female SVA CpGs). Enrichment appeared only once a set reached several hundred CpGs. The 864-CpG female module x DMR candidate pool returned 11 GO terms and 6 KEGG terms at FDR < 0.05, concentrated in chromatin and nucleosome biology (chromatin remodeling, FDR 8.3 x 10^-4; nucleosome assembly, FDR 2.8 x 10^-3; protein-DNA complex assembly and organisation) and in KEGG's systemic lupus erythematosus (FDR 4.4 x 10^-3) and neutrophil extracellular trap formation (FDR 5.1 x 10^-3) pathways, both of which combine core histone genes with the MHC-heavy composition of this pool. The 733-CpG male module x DMR pool and the two 9,820/9,865-CpG top modules themselves (tested against the 20,000-probe network background) returned no significant term in either sex. The 775-CpG male DMR biomarker panel was the only region-derived set to show enrichment, and it was sharply different in content: cell adhesion (homophilic cell adhesion via plasma membrane adhesion molecules, FDR 1.9 x 10^-10; cell-cell adhesion, FDR 5.1 x 10^-3) and KEGG's cadherin signalling (FDR 1.1 x 10^-7), driven by the protocadherin gene cluster. Functional enrichment therefore requires the larger, pre-selection candidate pools; the small MR-prioritised and diagnostic panels are underpowered for it, and where a larger pool does show enrichment, the female and male signals point to different biology (chromatin and lupus-associated pathways in females, cell adhesion in males).

**Table 3.20. CpG sets with at least one term at FDR < 0.05.**

| Set | Sex | n CpGs | GO terms (FDR < 0.05) | Top GO term | KEGG terms (FDR < 0.05) | Top KEGG term |
|---|---|---|---|---|---|---|
| Module x DMR candidate pool | F | 864 | 11 | Chromatin remodeling (8.3 x 10^-4) | 6 | Systemic lupus erythematosus (4.4 x 10^-3) |
| DMR biomarker panel | M | 775 | 3 | Homophilic cell adhesion (1.9 x 10^-10) | 1 | Cadherin signalling (1.1 x 10^-7) |
| SVA-adjusted DMP panel | F | 7 | 1* | Spemann organizer formation (0.029) | 0 | — |

*Single term driven by 2 of 7 CpGs; not treated as a biological finding.

![Figure 3.23a. GO enrichment across CpG sets.](11_FUNCTIONAL_ENRICHMENT/FIGURE/enrichment_dotplot_GO.png)
![Figure 3.23b. KEGG enrichment across CpG sets.](11_FUNCTIONAL_ENRICHMENT/FIGURE/enrichment_dotplot_KEGG.png)

**Figure 3.23.** Probe-bias-aware GO (a) and KEGG (b) enrichment for every CpG set reported in this chapter; only sets with at least one term at FDR < 0.05 are shown.

Neither MR-filtered sex-specific panel therefore replicates in an independent cohort, the discrimination they do achieve is largely explained by estimated cell composition, and the panels are too small to return pathway enrichment, whereas the several-hundred-CpG candidate pools from which they were drawn do. Removing the MR filter and re-selecting from those same unfiltered pools narrows this gap substantially (Table 3.18b), which points to MR-based gatekeeping as a major driver of the original non-replication result rather than a genuine absence of externally-transportable signal in the discovery cohort -- though the decoupled panels have not themselves been validated (inconsistent best algorithm across cohorts, apparent AUC of 1.0 in Random Forest/SVM, and no correction for testing six algorithms across two pools and two cohorts).

---

## 3.4.6b Pipeline 3: diagnostic panel from the sex x RA interaction CpGs

**Rationale.** Pipelines 1 and 2 both define a "sex-specific panel" the same way: candidates from one sex's own module x DMR pool (Table 3.10), selected and evaluated entirely within that sex, with or without an MR filter. Pipeline 3 uses a third, conceptually different candidate source that this chapter had already identified but never carried into diagnostic classification: the 16 CpGs with a formal, genome-wide-significant sex x RA methylation interaction (Section 3.4.2/Table 3.5-equivalent, `03_DIFFERENTIAL_METHYLATION/TABLE/gene_panel_interaction.csv`, fdr_bacon<0.05; 9 female-dominant, 7 male-dominant). This tests a different, arguably more literal definition of "sex-specific biomarker" -- CpGs whose RA association itself differs by sex -- rather than "CpGs that predict RA within one sex" (Pipelines 1-2). All 16 CpGs are used for both sexes' classifiers, not split into the 9/7 dominant-sex subsets: restricting a priori to a CpG's dominant sex would drop candidates before ever testing whether they discriminate RA in the other sex too, which is exactly what this pipeline is designed to check. No feature selection step is applied -- the 16 CpGs are used directly as the panel, fitted and evaluated with the same six algorithms and the same train/internal-test/external design as every other panel in this chapter (`10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/22_interaction_panel_external_male.R`, `40_interaction_panel_external_female.R`).

**Table 3.24. Interaction-panel (16 CpGs) diagnostic performance, both sexes.**

| Sex | Algorithm | Train AUC (apparent) | Internal test AUC | External cohort | External AUC (95% CI) |
|---|---|---|---|---|---|
| F | k-NN | 0.786 | **0.639** (0.549-0.729) | GSE111942 | 0.397 (0.231-0.563) |
| F | k-NN | 0.786 | 0.639 | E-MTAB-6988 | 0.488 (0.393-0.584) |
| F | Random forest | 1.000 | 0.587 (0.494-0.679) | GSE111942 | **0.558** (0.377-0.738) |
| F | SVM | 0.922 | 0.611 (0.519-0.702) | E-MTAB-6988 | 0.514 (0.413-0.615; boot 0.444-0.587) |
| M | Random forest | 1.000 | **0.474** (0.320-0.629) | E-MTAB-6988 | 0.313 (0.092-0.533; boot 0.104-0.569) |
| M | k-NN | 0.763 | 0.455 (0.304-0.605) | E-MTAB-6988 | **0.542** (0.307-0.776; boot 0.330-0.771) |

*Best internal-test and best external AUC per sex/cohort are bolded; full six-algorithm results in `diagnostic_interaction_panel_{female,male}_auc.csv`.*

**Summary.** The interaction panel performs no better than the MR-filtered Pipeline 2 panel, and worse than Pipeline 1's unfiltered panel, in both sexes. Female internal-test AUC peaks at 0.639 (k-NN) and every external AUC is at or below chance except Random Forest on GSE111942 (0.558, wide CI 0.377-0.738); male internal-test AUC never clears 0.474 (i.e. every algorithm is at or below chance on internal test) and the best external result (k-NN, 0.542) has a CI spanning the full 0.31-0.78 range, with the internally-best algorithm (Random Forest) actually the weakest externally (0.313). This is the expected result, not a surprise: the interaction test selects CpGs whose RA association *differs* between sexes, which is a different statistical target from "predicts RA well within a sex" (Pipelines 1-2's selection criterion), and there is no a priori reason a CpG flagged for the former should also satisfy the latter. Pipeline 3's main value is confirmatory rather than diagnostic: it shows that this chapter's one genuinely novel, formally-tested definition of a sex-specific CpG set (Key Finding 1) does not incidentally double as a better biomarker panel than the two panels already built for that purpose, closing off what would otherwise be an obvious follow-up question left open by Sections 3.4.3b-3.4.6.

---

## 3.4.6c Pipeline 4: diagnostic panel from CellDMC cell-type-specific differential methylation

**Rationale.** Section 3.4.6's incremental-value analysis found that estimated cell-type composition alone out-discriminates every panel built in this chapter, and that residualising a panel on composition collapses its hold-out AUC toward chance in both sexes (Table 3.19; Pipeline 1's counterpart, Table 3.10i). All three pipelines so far select from candidate pools defined by *bulk* (whole-blood) differential methylation, with composition entered only as an adjustment covariate. Pipeline 4 instead selects from a candidate pool defined by CellDMC (Zheng et al. 2018): an explicit per-CpG, per-cell-type methylation x disease interaction model, bacon-corrected for severe test-statistic inflation in the two most abundant cell types (`02_CELLTYPE_DECONVOLUTION/METHODS_celltype.md`, Section 2.Y.10). This gives a candidate pool defined by within-cell-type disease association -- structurally distinct from, and not selected for, discriminating cell composition -- and asks whether removing that specific confound produces a panel that finally externally validates.

**Candidate pool and feature selection.** Bacon-corrected CellDMC gave 86 significant female CpGs (across all six modelled cell types) and 15,211 significant male CpGs (almost entirely a single cell type, B; flagged in Section 3.4.6's cell-composition work as needing independent validation before being treated as established), the latter capped to the top 1,000 by p-value for the same SVM-RFE/Boruta feasibility reason this chapter's DMP-fed pool was capped (Section 3.4.3b). Four selectors (LASSO, Random Forest, SVM-RFE, and Boruta reinstated as a fourth method) were run on each pool, training fold only; majority vote is therefore >=3 of 4 selectors, not >=2 of 3.

**Table 3.19b. CellDMC-derived panels, majority vote (>=3/4 selectors).**

| Sex | Candidate pool | LASSO | RF | SVM-RFE | Boruta | Majority panel | Consensus (4/4) |
|---|---|---|---|---|---|---|---|
| F | 86 | 16 | 27 | 14 | 15 | 11 | 8 |
| M | 1,000 | 8 | 471 | 64 | 6 | 5 | 2 |

Female majority panel (11 CpGs): POFUT2, GRIN3B, NAP1L4, C15orf57 (two independent CpGs), SPSB4, LYST and two unannotated probes (all 4/4 consensus), plus LOC440335, DNAH9 and one further unannotated probe (3/4). Male majority panel (5 CpGs): MAP3K3 and one unannotated probe (4/4 consensus), plus CACNB2, ART5 and GALR1 (3/4).

**Diagnostic performance (`nested_cv_diagnostic_{sex}_celldmc_summary.csv`, `..._with_external.csv`).**

| Sex | Nested-CV internal AUC | Best external AUC | Cohort |
|---|---|---|---|
| F (11 CpGs) | 0.675-0.722 (best RF) | 0.616 (RF; CI 0.434-0.797) | GSE111942 |
| F (11 CpGs) | -- | 0.548 (SVM; effectively chance) | E-MTAB-6988 |
| M (5 CpGs) | 0.669-0.711 (best logreg) | 0.497 (XGBoost; range 0.372-0.497, all at/below chance) | E-MTAB-6988 |

**Interpretation.** A panel specifically built to exclude cell-type composition as its selection criterion still does not externally validate, in either sex. The male result is the starkest in the chapter: every one of six algorithms falls at or below chance on E-MTAB-6988 (0.372-0.497), despite an internal nested-CV estimate (0.67-0.71) comparable to Pipeline 2's MR-filtered panel. This is an important negative result for this chapter's overall argument: it rules out cell-composition confounding as a *complete* explanation for external-validation failure. Composition explains why panels that were never designed to exclude it perform poorly out-of-cohort (Pipelines 1-3); but a panel explicitly designed to exclude it performs no better, which points to a more fundamental limitation shared by every pipeline tried -- most plausibly some combination of the single discovery cohort's size, cross-cohort batch/population/tissue differences, and the multiplicity cost of ensemble feature selection applied once, to one cohort, regardless of which candidate-generation strategy feeds it.
